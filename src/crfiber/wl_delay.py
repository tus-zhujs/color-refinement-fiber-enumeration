"""Streaming whole-layer orbit selection and exact connected-completion search."""

from dataclasses import replace
from itertools import permutations

from . import wl_fiber as wf
from . import wl_intra as wi
from . import wl_matrix as wm
from .wl_delay_local import LOCAL_COUNTERS, bounded_feasible, stream_local_tables


METHODS = ('streaming-orbit', 'tke-delay')
_SEARCH_COUNTERS = (
    'candidates_examined', 'orbit_tests', 'ambient_permutations',
    'stabilizer_permutations', 'nonminimal_rejections', 'prefixes_retained',
    'full_collections', 'disconnected_collections', 'accepted_orbits',
    'expansions', 'outputs',
)
_COMPLETION_COUNTERS = (
    'completion_calls', 'completion_feasibility_calls', 'already_connected_acceptances',
    'potential_disconnection_rejections', 'tree_selections', 'nonextendable_rejections',
)


class DelayStats:
    """Live aggregate counters. Only normal exhaustion sets status to complete."""

    def __init__(self):
        self.reset()

    def reset(self):
        self.status = 'incomplete'
        self.layer_order = None
        for name in (*LOCAL_COUNTERS, *_SEARCH_COUNTERS, *_COMPLETION_COUNTERS):
            setattr(self, name, 0)

    def diagnostics(self, method):
        """Return supported scalar counters, including the two feasibility subtotals."""
        if method not in METHODS:
            raise ValueError(f'Unknown streaming method {method!r}')
        result = {name: getattr(self, name) for name in (*LOCAL_COUNTERS, *_SEARCH_COUNTERS)}
        result['generation_feasibility_calls'] = self.feasibility_calls - self.completion_feasibility_calls
        if method == 'tke-delay':
            result.update((name, getattr(self, name)) for name in _COMPLETION_COUNTERS)
        return result


def _branch_permutations(colors):
    """Stream simultaneous old-to-new branch maps in deterministic class order."""
    classes = {}
    for vertex, color in enumerate(colors):
        classes.setdefault(color, []).append(vertex)
    cells = [cell for cell in classes.values() if len(cell) > 1]
    # _lazy_product restarts inner factories and keeps one image per active
    # class. An itertools.product of permutations would pool factorially many.
    factories = [lambda cell=cell: permutations(cell) for cell in cells]
    for images in wf._lazy_product(factories):
        permutation = list(range(len(colors)))
        for cell, image in zip(cells, images):
            for old, new in zip(cell, image):
                permutation[old] = new
        yield permutation


def _coordinate_action(path_type, permutation):
    action = wi.coordinate_action(path_type, permutation)
    if action is None:
        raise ValueError('A branch-color permutation failed to preserve the inventory')
    return action


def is_orbit_minimal(inv, prefix, candidate, *, stats=None):
    """Test a feasible layer under the actual stabilizer of the given prefix."""
    stats = DelayStats() if stats is None else stats
    stats.orbit_tests += 1
    depth = len(prefix)
    if depth >= len(inv.types) or len(candidate) != len(inv.types[depth].coordinates):
        raise ValueError('Expected a candidate in the next inventory layer')
    candidate = tuple(candidate)
    for permutation in _branch_permutations(inv.colors):
        stats.ambient_permutations += 1
        if all(old == new for old, new in enumerate(permutation)):
            stats.stabilizer_permutations += 1
            continue
        # wm.inventory establishes invariance of full-word margins and decorations
        # within each branch color. Only matrices of this prefix can reduce its group.
        if not all(wi.fixes(layer, _coordinate_action(t, permutation))
                   for t, layer in zip(inv.types, prefix)):
            continue
        stats.stabilizer_permutations += 1
        image = [0] * len(candidate)
        for old, new in enumerate(_coordinate_action(inv.types[depth], permutation)):
            image[new] = candidate[old]
        if tuple(image) < candidate:
            stats.nonminimal_rejections += 1
            return False
    return True


def _root(parent, vertex):
    # No path compression: removing one successful union must undo it exactly.
    while parent[vertex] != vertex:
        vertex = parent[vertex]
    return vertex


def _join(parent, left, right):
    """Join two roots, returning the changed root for rollback or None for a cycle."""
    a, b = _root(parent, left), _root(parent, right)
    if a == b:
        return None
    parent[b] = a
    return b


def _component_trees(edges, roots, needed):
    """Enumerate increasing acyclic coordinate selections of size components - 1."""
    parent = list(roots)
    chosen = []
    next_edge = 0
    while True:
        missing = needed - len(chosen)
        if missing == 0:
            yield tuple(edges[index][:2] for index, _ in chosen)
        elif len(edges) - next_edge >= missing:
            index = next_edge
            next_edge += 1
            _, _, left, right = edges[index]
            changed = _join(parent, left, right)
            if changed is not None:
                chosen.append((index, changed))
            continue
        if not chosen:
            return
        index, changed = chosen.pop()
        parent[changed] = changed
        next_edge = index + 1


def has_connected_completion(inv, prefix, *, stats=None):
    """Test feasible completed layers of a genuine inventory for extendability.

    Contract their undirected support. A tree on the resulting components is
    realizable exactly when each participating layer can simultaneously realize
    its selected coordinates. The input graph witnesses unconstrained layers.
    """
    stats = DelayStats() if stats is None else stats
    stats.completion_calls += 1
    if len(prefix) > len(inv.types):
        raise ValueError('Prefix exceeds inventory depth')
    b = len(inv.colors)
    parent = list(range(b))
    components = b
    for t, layer in zip(inv.types, prefix):
        if components == 1:
            break
        for (u, v), count in zip(t.coordinates, layer, strict=True):
            if count and u != v and _join(parent, u, v) is not None:
                components -= 1
    if components == 1:
        stats.already_connected_acceptances += 1
        return True
    if len(prefix) == len(inv.types):
        return False

    roots = [_root(parent, u) for u in range(b)]
    edges = []
    possible_components = components
    for depth in range(len(prefix), len(inv.types)):
        t = inv.types[depth]
        for index, ((u, v), cap) in enumerate(zip(t.coordinates, t.capacities)):
            left, right = roots[u], roots[v]
            if cap and left != right:
                # Parallel edges retain their distinct layers and orientations.
                edges.append((depth, index, left, right))
                if _join(parent, left, right) is not None:
                    possible_components -= 1
    if possible_components > 1:
        stats.potential_disconnection_rejections += 1
        return False

    for selection in _component_trees(edges, roots, components - 1):
        stats.tree_selections += 1
        lower = {}
        for depth, index in selection:
            if depth not in lower:
                lower[depth] = [0] * len(inv.types[depth].coordinates)
            lower[depth][index] = 1
        if all(bounded_feasible(inv.types[d], bounds, stats=stats, completion=True)
               for d, bounds in lower.items()):
            return True
    return False


def enumerate_fiber(G, method='tke-delay', *, stats=None, layer_indices=None, expected_layer_order=None):
    """Stream one representative per class in the specified permutation of intrinsic layers.

    Both searches test lexicographic minimality first. full_collections counts
    all candidates reaching full depth before that test. prefixes_retained
    includes accepted complete collections. TKE–Delay counts a disconnected
    minimal complete candidate in disconnected and nonextendable rejections.
    Thus full-depth rejections equal disconnected_collections, and proper-prefix
    rejections equal nonextendable_rejections minus disconnected_collections.
    """
    if method not in METHODS:
        raise ValueError(f'Unknown streaming method {method!r}')
    if stats is None:
        stats = DelayStats()
    else:
        stats.reset()
    return _enumerate(G, method, stats, layer_indices, expected_layer_order)


def _enumerate(G, method, stats, layer_indices, expected_layer_order):
    G = wf.checked(G)
    inv = wm.inventory(G) if G.number_of_edges() - len(G) + 1 > 1 else None
    if layer_indices is not None:
        indices = tuple(layer_indices)
        depth = len(inv.types) if inv is not None else 0
        if (any(type(i) is not int for i in indices)
                or sorted(indices) != list(range(depth))):
            raise ValueError('Layer indices must be a permutation of all intrinsic layer indices')
        if inv is not None:
            inv = replace(inv, types=tuple(inv.types[i] for i in indices))
    stats.layer_order = [list(t.word) for t in inv.types] if inv is not None else []
    if expected_layer_order is not None and expected_layer_order != stats.layer_order:
        raise ValueError('Actual layer order differs from the frozen schedule')
    if inv is None:
        graph = wf._decode(wf.canonical_code(G))
        stats.accepted_orbits = stats.expansions = stats.outputs = 1
        yield graph
        stats.status = 'complete'
        return

    prefix = []
    stack = [stream_local_tables(inv.types[0], stats=stats)]
    while stack:
        try:
            layer = next(stack[-1])
        except StopIteration:
            stack.pop()
            if prefix:
                prefix.pop()
            continue
        stats.candidates_examined += 1
        full = len(prefix) + 1 == len(inv.types)
        if full:
            stats.full_collections += 1
        if not is_orbit_minimal(inv, prefix, layer, stats=stats):
            continue
        prefix.append(layer)
        if method == 'tke-delay':
            keep = has_connected_completion(inv, prefix, stats=stats)
            if not keep:
                stats.nonextendable_rejections += 1
        else:
            keep = not full or wm.connected(inv, prefix)
        if not keep:
            if full:
                stats.disconnected_collections += 1
            prefix.pop()
            continue
        stats.prefixes_retained += 1
        if full:
            stats.accepted_orbits += 1
            graph = wm.expand(inv, (inv.colors, len(prefix), wm.records(inv, prefix)))
            stats.expansions += 1
            stats.outputs += 1
            prefix.pop()
            yield graph
            del graph
        else:
            stack.append(stream_local_tables(inv.types[len(prefix)], stats=stats))
    stats.status = 'complete'
