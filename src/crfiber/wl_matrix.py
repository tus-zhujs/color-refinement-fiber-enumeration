"""Exact typed-kernel enumeration, with nauty canonicalization before expansion.

Implements matrix filtering and whole-layer prefix-stabilizer orbits from the
P2 specification. No connected-completion oracle or polynomial-delay claim.
"""
from collections import Counter, defaultdict
from contextlib import contextmanager, nullcontext
from dataclasses import dataclass
from itertools import combinations_with_replacement, product
from time import perf_counter
import sys

import networkx as nx
import pynauty
from . import wl_fiber as wf


@dataclass(frozen=True)
class PathType:
    word: tuple
    trees: tuple
    palindromic: bool
    length: int
    multiplicity: int
    outgoing: tuple
    incoming: tuple
    coordinates: tuple
    capacities: tuple


@dataclass(frozen=True)
class Inventory:
    colors: tuple
    trees: tuple
    types: tuple
    n: int
    m: int


@dataclass
class MatrixStats:
    method: str = ''
    U: int = 0
    P: int = 0
    local_tables: int = 0
    completed_matrices: int = 0
    connected_matrices: int = 0
    retained_partial_orbits: int = 0
    canonical_calls: int = 0
    canonical_seconds: float = 0.0
    expansions: int = 0
    accepted_orbits: int = 0
    outputs: int = 0
    status: str = 'incomplete'
    diagnostics: dict | None = None


def deep_bytes(value):
    """Charge nested key tuples recursively, including shared objects per occurrence."""
    return sys.getsizeof(value) + (sum(map(deep_bytes, value)) if isinstance(value, tuple) else 0)


class _CacheProfile:
    """Profile the enumerator's own sets, including suspended DFS sibling caches."""
    def __init__(self, diagnostics):
        self.diagnostics = diagnostics
        self.keys = self.bytes = 0

    def _peak(self):
        self.diagnostics['peak_cache_keys'] = max(self.diagnostics['peak_cache_keys'], self.keys)
        self.diagnostics['peak_cache_bytes'] = max(self.diagnostics['peak_cache_bytes'], self.bytes)

    @contextmanager
    def additions(self, seen):
        charged = sys.getsizeof(seen)
        self.bytes += charged
        self._peak()

        def add(key):
            nonlocal charged
            before = sys.getsizeof(seen)
            seen.add(key)
            cost = deep_bytes(key) + sys.getsizeof(seen) - before
            charged += cost
            self.bytes += cost
            self.keys += 1
            self._peak()

        try:
            yield add
        finally:
            self.keys -= len(seen)
            self.bytes -= charged


def inventory(G, profile=None, structure=None):
    """Build genuine full-word layers; assert the structural lemma's invariants."""
    profile = wf.stable_profile(G) if profile is None else profile
    structure = wf.extract_structure(G, profile) if structure is None else structure
    colors = tuple(profile.colors[v] for v in structure.branches)
    trees = tuple(structure.trees[v] for v in structure.branches)
    b = len(colors)
    words = defaultdict(list)
    outgoing = [Counter() for _ in colors]
    templates = {}
    for slot in structure.slots:
        outgoing[slot.branch][slot.word] += 1
        assert templates.setdefault(slot.word, slot.trees) == slot.trees
        words[min(slot.word, slot.word[::-1])].append(slot)
    for a in set(colors):
        cell = [i for i, c in enumerate(colors) if c == a]
        assert all(trees[i] == trees[cell[0]] and outgoing[i] == outgoing[cell[0]] for i in cell)
    types = []
    for word, slots in sorted(words.items()):
        pal = word == word[::-1]
        out = tuple(outgoing[i][word] for i in range(b))
        inc = () if pal else tuple(outgoing[i][word[::-1]] for i in range(b))
        source = [i for i in range(b) if out[i]]
        target = [i for i in range(b) if inc and inc[i]]
        coordinates = tuple(combinations_with_replacement(source, 2) if pal else product(source, target))
        k = len(slots)//2
        length = len(word)-1
        capacities = tuple(0 if u == v and length < 3 else 1 if length == 1 else k
                           for u, v in coordinates)
        types.append(PathType(word, templates[word], pal, length, k, out, inc, coordinates, capacities))
    return Inventory(colors, trees, tuple(types), len(G), G.number_of_edges())


def local_tables(t):
    """Residual-margin DFS over a complete layer; capacities include simplicity.

    An iterative stack avoids an interpreter recursion cutoff. Cheap remaining
    capacity checks are necessary conditions only, not the exact flow/matching
    feasibility oracles used in the stronger delay theorem.
    """
    b = len(t.outgoing)
    residual = t.outgoing if t.palindromic else t.outgoing+t.incoming
    contributions = []
    for u, v in t.coordinates:
        if not t.palindromic:
            contributions.append(((u, 1), (b+v, 1)))
        elif u == v:
            contributions.append(((u, 2),))
        else:
            contributions.append(((u, 1), (v, 1)))
    remaining = [None]*(len(contributions)+1)
    remaining[-1] = (0,)*len(residual)
    for i in reversed(range(len(contributions))):
        left = list(remaining[i+1])
        for j, weight in contributions[i]:
            left[j] += weight*t.capacities[i]
        remaining[i] = tuple(left)

    def children(state):
        i, left, values = state
        cap = min(t.capacities[i], *(left[j]//w for j, w in contributions[i]))
        for value in range(cap+1):
            new = list(left)
            for j, weight in contributions[i]:
                new[j] -= value*weight
            if all(x <= bound for x, bound in zip(new, remaining[i+1])):
                yield i+1, tuple(new), values+(value,)

    stack = [iter([(0, residual, ())])]
    while stack:
        try:
            state = next(stack[-1])
        except StopIteration:
            stack.pop()
            continue
        if state[0] == len(contributions):
            if not any(state[1]):
                yield state[2]
        else:
            stack.append(children(state))


def records(inv, layers):
    return tuple((i, u, v, count) for i, (t, layer) in enumerate(zip(inv.types, layers))
                 for (u, v), count in zip(t.coordinates, layer) if count)


def connected(inv, layers):
    """Connectivity of undirected support, preserving isolated branches."""
    b = len(inv.colors)
    adj = [set() for _ in range(b)]
    direct = set()
    for i, u, v, count in records(inv, layers):
        t = inv.types[i]
        if u == v and t.length < 3:
            raise AssertionError('Invalid short loop escaped local capacities')
        if t.length == 1:
            edge = tuple(sorted((u, v)))
            assert count == 1 and edge not in direct
            direct.add(edge)
        adj[u].add(v); adj[v].add(u)
    seen = {0}; todo = [0]
    for u in todo:
        for v in adj[u]-seen:
            seen.add(v); todo.append(v)
    return len(seen) == b


def gadget(inv, layers):
    """Faithful colored simple graph; separate center and oriented port roles."""
    b = len(inv.colors)
    adjacency = {i: [] for i in range(b)}
    cells = defaultdict(set)
    for i, color in enumerate(inv.colors):
        cells[0, color, 0].add(i)
    for tid, u, v, count in records(inv, layers):
        for _ in range(count):
            center = len(adjacency); tail, head = center+1, center+2
            adjacency[center] = [tail, head]
            adjacency[tail] = [u, center]; adjacency[head] = [v, center]
            adjacency[u].append(tail); adjacency[v].append(head)
            cells[1, tid, 0].add(center)
            cells[2, tid, 0].add(tail)
            cells[2, tid, 0 if inv.types[tid].palindromic else 1].add(head)
    return pynauty.Graph(len(adjacency), adjacency_dict=adjacency,
                         vertex_coloring=[cells[key] for key in sorted(cells)])


def canonical_key(inv, layers, stats=None, *, profile=False):
    """Exact tuple key WITHIN this inventory; no digest or expanded graph.

    canon_label lists old vertices in canonical order. Retain the induced branch
    order, then serialize every typed multiplicity under that same permutation.
    This also supplies a deterministic representative for expansion.
    """
    start = perf_counter() if profile else 0
    if stats is not None:
        stats.canonical_calls += 1
    try:
        order = [v for v in pynauty.canon_label(gadget(inv, layers)) if v < len(inv.colors)]
        position = {v: i for i, v in enumerate(order)}
        result = []
        for tid, u, v, count in records(inv, layers):
            u, v = position[u], position[v]
            if inv.types[tid].palindromic and u > v:
                u, v = v, u
            result.append((tid, u, v, count))
        return tuple(inv.colors[v] for v in order), len(layers), tuple(sorted(result))
    finally:
        if stats is not None and profile:
            stats.canonical_seconds += perf_counter()-start


def expand(inv, key):
    """Expand only a retained canonical compressed object, with fresh copies."""
    tree_by_color = dict(zip(inv.colors, inv.trees))
    paths = []
    for tid, u, v, count in key[2]:
        word = inv.types[tid].trees
        if u > v:
            u, v, word = v, u, word[::-1]
        elif u == v:
            word = min(word, word[::-1])
        paths.extend([(u, v, word)]*count)
    H = wf._decode(('K', tuple(tree_by_color[c] for c in key[0]), tuple(sorted(paths))))
    assert len(H) == inv.n and H.number_of_edges() == inv.m
    return H


def enumerate_fiber(G, method='matrix', *, stats=None, profile=False):
    """Stream one deterministic representative per class; input need not be first.

    matrix keeps exact complete keys; matrix-orbit keeps sibling-prefix keys.
    Both expand only accepted orbits. Exhaustion alone certifies completion.
    local_tables counts complete tables yielded across all iterator restarts.
    completed_matrices counts full collections before the connectivity test.
    retained_partial_orbits includes retained full-depth siblings for matrix-orbit.
    """
    stats = MatrixStats() if stats is None else stats
    stats.__dict__.update(MatrixStats(method=method).__dict__)
    if method not in ('matrix', 'matrix-orbit'):
        raise ValueError('method must be matrix or matrix-orbit')
    diagnostics = None
    if profile:
        start = perf_counter()
        stats.diagnostics = diagnostics = dict(preprocessing_seconds=0., local_generation_seconds=0.,
            connectivity_seconds=0., expansion_seconds=0., disconnected_collections=0,
            peak_cache_keys=0, peak_cache_bytes=0)
        if method == 'matrix':
            diagnostics['duplicate_complete_collections'] = 0
        else:
            diagnostics.update(prefix_extensions_examined=0, duplicate_prefix_extensions=0)
        cache_profile = _CacheProfile(diagnostics)
    G = wf.checked(G)
    p = wf.stable_profile(G)
    structure = wf.extract_structure(G, p)
    stats.U, stats.P = wf.candidate_bounds(structure)
    if G.number_of_edges()-len(G)+1 <= 1:
        if profile:
            diagnostics['preprocessing_seconds'] = perf_counter() - start
            code = wf.canonical_code(G)
            H = wf._timed_call(diagnostics, 'expansion_seconds', wf._decode, code)
        else:
            H = wf._decode(wf.canonical_code(G))
        stats.expansions = stats.accepted_orbits = stats.outputs = 1
        yield H
        stats.status = 'complete'
        return
    inv = inventory(G, p, structure)
    if profile:
        diagnostics['preprocessing_seconds'] = perf_counter() - start

    def tables(t):
        candidates = local_tables(t)
        if profile:
            candidates = wf._timed_generation(candidates, diagnostics)
        for layer in candidates:
            stats.local_tables += 1
            yield layer

    def collection_connected(layers):
        result = wf._timed_call(diagnostics, 'connectivity_seconds', connected, inv, layers)
        if not result:
            diagnostics['disconnected_collections'] += 1
        return result

    def children(prefix):
        # For fixed X, can(X,M)=can(X,N) iff M,N are equivalent under
        # H_X=Aut_Gamma(X). Thus joint-prefix keys implement the ACTUAL prefix
        # stabilizer equivalence without enumerating its group elements. This
        # cache is local to one parent; type layers are never quotiented alone.
        seen = set()
        with (cache_profile.additions(seen) if profile else nullcontext(seen.add)) as retain:
            for layer in tables(inv.types[len(prefix)]):
                if profile:
                    diagnostics['prefix_extensions_examined'] += 1
                child = prefix+(layer,)
                if len(child) == len(inv.types):
                    stats.completed_matrices += 1
                    if not (collection_connected(child) if profile else connected(inv, child)):
                        continue
                    stats.connected_matrices += 1
                key = canonical_key(inv, child, stats, profile=profile)
                if key not in seen:
                    retain(key)
                    stats.retained_partial_orbits += 1
                    yield child, key
                elif profile:
                    diagnostics['duplicate_prefix_extensions'] += 1

    def accepted():
        if method == 'matrix':
            seen = set()
            factories = [lambda t=t: tables(t) for t in inv.types]
            with (cache_profile.additions(seen) if profile else nullcontext(seen.add)) as retain:
                for layers in wf._lazy_product(factories):
                    stats.completed_matrices += 1
                    if not (collection_connected(layers) if profile else connected(inv, layers)):
                        continue
                    stats.connected_matrices += 1
                    key = canonical_key(inv, layers, stats, profile=profile)
                    if key not in seen:
                        retain(key)
                        yield key
                    elif profile:
                        diagnostics['duplicate_complete_collections'] += 1
        else:
            stack = [iter(children(()))]
            while stack:
                try:
                    prefix, key = next(stack[-1])
                except StopIteration:
                    stack.pop()
                    continue
                if len(prefix) == len(inv.types):
                    yield key
                else:
                    stack.append(iter(children(prefix)))

    for key in accepted():
        stats.accepted_orbits += 1
        H = wf._timed_call(diagnostics, 'expansion_seconds', expand, inv, key) if profile else expand(inv, key)
        stats.expansions += 1
        stats.outputs += 1
        yield H
    stats.status = 'complete'


def native_graph6(G):
    """Exact uncolored nauty graph6, independent of typed-kernel construction.

    Used for scalable validation and the pilot's common output serialization.
    All adjacency bits are retained; this is not a WL hash or hash digest.
    """
    G = wf.checked(G)
    native = pynauty.Graph(len(G), adjacency_dict={v: list(G[v]) for v in G})
    order = pynauty.canon_label(native)
    position = {v: i for i, v in enumerate(order)}
    # NetworkX graph6 follows insertion order even with nodes=range(n).
    # Build fresh ordered vertices rather than merely relabeling an old graph.
    H = nx.Graph()
    H.add_nodes_from(range(len(G)))
    H.add_edges_from((position[u], position[v]) for u, v in G.edges)
    return nx.to_graph6_bytes(H, header=False).strip()
