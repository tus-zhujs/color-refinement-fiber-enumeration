"""Exact connected, simple, uncolored 1-WL fibers.

Adapted from the project's 8 October 2026 research reference. Exact structural
codes use its stable-cell-restricted convention; no WL hashes or GI heuristics.
"""
from __future__ import annotations
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import permutations, product
from math import factorial, prod
from time import perf_counter
from typing import Iterator
import networkx as nx


def _validate(G, *, connected=True):
    if not isinstance(G, nx.Graph) or G.is_directed() or G.is_multigraph() or not len(G):
        raise ValueError('Require a nonempty undirected simple NetworkX graph.')
    if nx.number_of_selfloops(G):
        raise ValueError('Self-loops are unsupported.')
    if connected and not nx.is_connected(G):
        raise ValueError('Require a connected graph.')
    if any(data for _, data in G.nodes(data=True)) or any(data for _, _, data in G.edges(data=True)):
        raise ValueError('Require uncolored vertices and edges without attributes.')
    try:
        sorted(G)
    except TypeError as exc:
        raise ValueError('Node identifiers must be mutually sortable; mixed incomparable labels are unsupported.') from exc


def checked(G):
    """Validate before normalizing sorted node identifiers to 0,...,n-1."""
    _validate(G)
    return nx.convert_node_labels_to_integers(G, ordering='sorted')


def _lazy_product(factories):
    """Depth-first product of restartable streams, without pooling their values."""
    if not factories:
        yield ()
        return
    stack = [iter(factories[0]())]
    prefix = []
    while stack:
        try:
            item = next(stack[-1])
        except StopIteration:
            stack.pop()
            if prefix:
                prefix.pop()
            continue
        if len(stack) == len(factories):
            yield (*prefix, item)
        else:
            prefix.append(item)
            stack.append(iter(factories[len(stack)]()))


def _timed_call(diagnostics, field, operation, *args):
    """Accumulate elapsed wall time around an actual profiled operation."""
    start = perf_counter()
    try:
        return operation(*args)
    finally:
        diagnostics[field] += perf_counter() - start


def _timed_generation(values, diagnostics):
    """Time iterator advances, including exhaustion, excluding consumer work."""
    values = iter(values)
    while True:
        try:
            value = _timed_call(diagnostics, 'local_generation_seconds', next, values)
        except StopIteration:
            return
        yield value


def _stable_colors(G: nx.Graph) -> dict[int, int]:
    """Deterministic ranks; only use across graphs after JOINT computation."""
    c = dict.fromkeys(G, 0)
    while True:
        sig = {v: (c[v], tuple(sorted(c[w] for w in G[v]))) for v in G}
        ranks = {s: i for i, s in enumerate(sorted(set(sig.values())))}
        new = {v: ranks[sig[v]] for v in G}
        if len(set(new.values())) == len(set(c.values())):
            return new
        c = new


def wl_equivalent(G: nx.Graph, H: nx.Graph) -> bool:
    """Exact joint uniform-start refinement; disconnected comparison is allowed."""
    _validate(G, connected=False)
    _validate(H, connected=False)
    if len(G) != len(H) or G.number_of_edges() != H.number_of_edges():
        return False
    U = nx.disjoint_union(G, H)
    c = _stable_colors(U)
    n = len(G)
    return Counter(c[v] for v in range(n)) == Counter(c[v] for v in range(n, 2*n))


def _rooted_codes(G: nx.Graph, core: set[int]) -> dict[int, str]:
    """Iterative traversal, including each core root in its hanging tree."""
    roots = sorted(core) if core else [min(G)]
    parent = {v: None for v in roots}
    order = list(roots)
    for v in order:
        for w in sorted(G[v]):
            if v in core and w in core:
                continue
            if w != parent[v] and w not in parent:
                parent[w] = v
                order.append(w)
    children = defaultdict(list)
    for v, p in parent.items():
        if p is not None:
            children[p].append(v)
    codes = {}
    for v in reversed(order):
        codes[v] = '(' + ''.join(sorted(codes[w] for w in children[v])) + ')'
    return codes


def _tree_at_root(G: nx.Graph, root: int) -> str:
    parent = {root: None}; order = [root]
    for v in order:
        for w in G[v]:
            if w != parent[v]:
                parent[w] = v; order.append(w)
    codes = {}
    for v in reversed(order):
        codes[v] = '(' + ''.join(sorted(codes[w] for w in G[v] if w != parent[v])) + ')'
    return codes[root]


def _extract_parts(G: nx.Graph):
    core = set(nx.k_core(G, k=2))
    B = sorted(v for v in core if sum(w in core for w in G[v]) >= 3)
    used = set(); paths = []
    for u in B:
        for v in sorted(w for w in G[u] if w in core):
            if tuple(sorted((u, v))) in used:
                continue
            path = [u, v]; used.add(tuple(sorted((u, v))))
            while path[-1] not in B:
                a, x = path[-2:]
                nxt = [w for w in G[x] if w in core and w != a]
                if len(nxt) != 1:
                    raise AssertionError('Invalid degree-two path.')
                z = nxt[0]; used.add(tuple(sorted((x, z)))); path.append(z)
            paths.append(tuple(path))
    if B:
        assert len(used) == sum(1 for u, v in G.edges if u in core and v in core)
    return core, B, paths, _rooted_codes(G, core)


def canonical_code(G: nx.Graph) -> tuple:
    """Exact uncolored code. Stable ranks only prune isomorphism-invariant orders."""
    G = checked(G)
    r = G.number_of_edges() - len(G) + 1
    if r == 0:
        return ('T', min(_tree_at_root(G, v) for v in G))
    core, B, paths, trees = _extract_parts(G)
    if r == 1:
        start = min(core); nxt = min(w for w in G[start] if w in core)
        cyc = [start, nxt]
        while True:
            z = next(w for w in G[cyc[-1]] if w in core and w != cyc[-2])
            if z == start:
                break
            cyc.append(z)
        W = tuple(trees[v] for v in cyc); L = len(W)
        return ('C', min(V[i:]+V[:i] for V in (W, W[::-1]) for i in range(L)))
    c = _stable_colors(G)
    groups = [[v for v in B if c[v] == a] for a in sorted({c[v] for v in B})]
    best = None
    for orders in _lazy_product([lambda cell=cell: permutations(cell) for cell in groups]):
        order = tuple(v for cell in orders for v in cell)
        pos = {v: i for i, v in enumerate(order)}
        rec = []
        for P in paths:
            a, b = pos[P[0]], pos[P[-1]]
            W = tuple(trees[v] for v in P[1:-1])
            if a > b:
                a, b, W = b, a, W[::-1]
            elif a == b:
                W = min(W, W[::-1])
            rec.append((a, b, W))
        code = ('K', tuple(trees[v] for v in order), tuple(sorted(rec)))
        if best is None or code < best:
            best = code
    assert best is not None
    return best


def _decode(code: tuple) -> nx.Graph:
    """Deterministic labeled representative, not merely a canonical hash."""
    H = nx.Graph()
    def fresh():
        v = len(H); H.add_node(v); return v
    def add_tree(text, root):
        stack = [root]
        for ch in text[1:-1]:
            if ch == '(':
                v = fresh(); H.add_edge(stack[-1], v); stack.append(v)
            else:
                stack.pop()
        assert len(stack) == 1
    if code[0] == 'T':
        add_tree(code[1], fresh())
    elif code[0] == 'C':
        W = code[1]; roots = [fresh() for _ in W]
        for i in range(len(W)):
            H.add_edge(roots[i], roots[(i+1) % len(W)])
        for v, t in zip(roots, W):
            add_tree(t, v)
    else:
        roots = [fresh() for _ in code[1]]
        for v, t in zip(roots, code[1]):
            add_tree(t, v)
        for a, b, W in code[2]:
            prev = roots[a]
            for t in W:
                v = fresh(); H.add_edge(prev, v); add_tree(t, v); prev = v
            H.add_edge(prev, roots[b])
    return H


def graph_from_code(code: tuple) -> nx.Graph:
    """Decode a T/C/K structural code, rejecting malformed/simple-invalid records.

    Canonical codes come from canonical_code; valid nonminimal structural records
    also decode, which is useful for constructing decorated-kernel examples.
    """
    def tree(text):
        if not isinstance(text, str) or len(text) < 2:
            raise ValueError('Invalid rooted-tree code.')
        depth = 0
        for i, ch in enumerate(text):
            if ch not in '()':
                raise ValueError('Invalid rooted-tree character.')
            depth += 1 if ch == '(' else -1
            if depth < 0 or (depth == 0 and i != len(text) - 1):
                raise ValueError('Unbalanced rooted-tree code.')
        if depth:
            raise ValueError('Unbalanced rooted-tree code.')

    try:
        tag = code[0]
        if tag == 'T' and len(code) == 2:
            tree(code[1])
        elif tag == 'C' and len(code) == 2:
            if len(code[1]) < 3:
                raise ValueError('A simple cycle needs at least three vertices.')
            for t in code[1]:
                tree(t)
        elif tag == 'K' and len(code) == 3:
            if not code[1]:
                raise ValueError('Empty branch set.')
            for t in code[1]:
                tree(t)
            direct = set()
            for a, b, word in code[2]:
                if type(a) is not int or type(b) is not int or not (0 <= a < len(code[1]) and 0 <= b < len(code[1])):
                    raise ValueError('Invalid branch index.')
                if a == b and len(word) < 2:
                    raise ValueError('Kernel loops require expanded length at least three.')
                if not word:
                    edge = tuple(sorted((a, b)))
                    if edge in direct:
                        raise ValueError('Repeated length-one path.')
                    direct.add(edge)
                for t in word:
                    tree(t)
        else:
            raise ValueError('Expected a T, C, or K structural code.')
        H = _decode(code)
        _validate(H)
        return H
    except (TypeError, IndexError) as exc:
        raise ValueError('Malformed structural code.') from exc


@dataclass
class StableProfile:
    """Cell IDs, ordered cells, and equitable neighbor-count rows on input labels."""
    colors: dict
    cells: tuple
    degrees: tuple


def stable_profile(G: nx.Graph) -> StableProfile:
    """Return the exact stable equitable profile, retaining caller node labels."""
    _validate(G)
    colors = _stable_colors(G)
    cells = tuple(tuple(v for v in sorted(G) if colors[v] == i)
                  for i in range(len(set(colors.values()))))
    rows = []
    for cell in cells:
        counts = Counter(colors[w] for w in G[cell[0]])
        rows.append(tuple(counts[i] for i in range(len(cells))))
    return StableProfile(colors, cells, tuple(rows))


@dataclass(frozen=True)
class Slot:
    branch: int
    word: tuple
    trees: tuple
    occurrence: int
    orientation: int


@dataclass
class Structure:
    core: frozenset
    branches: tuple
    paths: tuple
    trees: dict
    words: tuple
    slots: tuple[Slot, ...]


def extract_structure(G: nx.Graph, profile: StableProfile) -> Structure:
    """Extract indexed maximal paths and both incidences, preserving input labels.

    profile must be the unmodified result of stable_profile(G).
    """
    _validate(G)
    core, branches, paths, trees = _extract_parts(G)
    colors = profile.colors
    if set(colors) != set(G):
        raise ValueError('Profile vertices do not match graph vertices.')
    positions = {v: i for i, v in enumerate(branches)}
    words = tuple(tuple(colors[v] for v in path) for path in paths)
    slots = tuple(Slot(positions[path[0]], tuple(colors[v] for v in path),
                       tuple(trees[v] for v in path[1:-1]), occurrence, orientation)
                  for occurrence, original in enumerate(paths)
                  for orientation, path in enumerate((original, original[::-1])))
    return Structure(frozenset(core), tuple(branches), tuple(paths), trees, words, slots)


def candidate_bounds(structure: Structure) -> tuple[int, int]:
    """Exact U,P; low-rank singleton shortcuts use the convention U=P=1."""
    if not structure.branches:
        return 1, 1
    counts = Counter(min(word, word[::-1]) for word in structure.words)
    pairing = prod(prod(range(1, 2*k, 2)) if word == word[::-1] else factorial(k)
                   for word, k in counts.items())
    return (2 * len(structure.branches)) ** len(structure.paths), pairing


def decimal_integer(value: int) -> str:
    """Exact decimal output without changing Python's global digit-limit setting."""
    if value < 0:
        return '-' + decimal_integer(-value)
    chunks = []
    while value >= 10**9:
        value, remainder = divmod(value, 10**9)
        chunks.append(f'{remainder:09d}')
    return str(value) + ''.join(reversed(chunks))


def select_method(method: str, U: int, P: int) -> str:
    """Selection affects search order/cost only, not the mathematical fiber."""
    if method not in ('auto', 'endpoint', 'pairing'):
        raise ValueError('method must be auto, endpoint, or pairing.')
    return ('endpoint' if U <= P else 'pairing') if method == 'auto' else method


@dataclass
class RunStats:
    """Counters exclude the initial input from choices and valid_connected.

    A suspended, closed, interrupted, or failed iterator remains incomplete.
    Completion is set only after the consumer requests exhaustion.
    """
    method: str = ''
    U: int = 0
    P: int = 0
    choices: int = 0
    valid_connected: int = 0
    canonical_calls: int = 0
    outputs: int = 0
    status: str = 'incomplete'
    diagnostics: dict | None = None


def _endpoint_candidates(G, profile, structure, stats):
    edges = {tuple(sorted(e)) for e in G.edges}
    colors = profile.colors
    target = {v: Counter(colors[w] for w in G[v]) for v in G}
    # Follow pseudocode order: whole orientation vectors, then target vectors.
    for orientations in product((0, 1), repeat=len(structure.paths)):
        paths = [p[::-1] if reverse else p for p, reverse in zip(structure.paths, orientations)]
        retained = edges - {tuple(sorted(p[-2:])) for p in paths}
        for targets in product(structure.branches, repeat=len(paths)):
            stats.choices += 1
            additions = [tuple(sorted((p[-2], z))) for p, z in zip(paths, targets)]
            if (any(a == b for a, b in additions) or len(set(additions)) != len(additions)
                    or retained.intersection(additions)):
                continue
            intended = retained.union(additions)
            counts = {v: Counter() for v in G}
            for a, b in intended:
                counts[a][colors[b]] += 1
                counts[b][colors[a]] += 1
            if counts != target:
                continue
            H = nx.Graph()
            H.add_nodes_from(range(len(G)))
            H.add_edges_from(sorted(intended))
            if len(H) != len(G) or H.number_of_edges() != G.number_of_edges():
                raise AssertionError('Endpoint order/size invariant violated.')
            if nx.is_connected(H):
                stats.valid_connected += 1
                yield H


def _matchings(slots):
    """Iterative depth-first matching: least unmatched slot, increasing partners."""
    def children(left, records):
        i = left[0]
        for j in left[1:]:
            if slots[j].word == slots[i].word[::-1]:
                yield tuple(k for k in left[1:] if k != j), records + ((i, j),)
    stack = [iter([(tuple(range(len(slots))), ())])]
    while stack:
        try:
            left, records = next(stack[-1])
        except StopIteration:
            stack.pop()
            continue
        if not left:
            yield records
        else:
            stack.append(children(left, records))


def _pairing_candidates(G, structure, stats, *, diagnostics=None):
    slots = structure.slots
    branch_trees = tuple(structure.trees[v] for v in structure.branches)
    matchings = _matchings(slots)
    if diagnostics is not None:
        matchings = _timed_generation(matchings, diagnostics)
    for matching in matchings:
        stats.choices += 1
        records = []
        direct = set()
        kernel = nx.Graph()
        kernel.add_nodes_from(range(len(branch_trees)))
        for i, j in matching:
            a, b, word = slots[i].branch, slots[j].branch, slots[i].trees
            if a == b and len(word) < 2:
                if diagnostics is not None:
                    diagnostics['pairing_simplicity_rejects'] += 1
                break
            if a > b:
                a, b, word = b, a, word[::-1]
            elif a == b:
                word = min(word, word[::-1])
            if not word:
                if (a, b) in direct:
                    if diagnostics is not None:
                        diagnostics['pairing_simplicity_rejects'] += 1
                    break
                direct.add((a, b))
            records.append((a, b, word))
            kernel.add_edge(a, b)
        else:
            connected = (nx.is_connected(kernel) if diagnostics is None else
                         _timed_call(diagnostics, 'connectivity_seconds', nx.is_connected, kernel))
            if not connected:
                if diagnostics is not None:
                    diagnostics['pairing_disconnected_rejects'] += 1
                continue
            # The checked occurrence list guarantees simple fresh expansion.
            code = ('K', branch_trees, tuple(sorted(records)))
            if diagnostics is None:
                H = _decode(code)
            else:
                H = _timed_call(diagnostics, 'expansion_seconds', _decode, code)
                diagnostics['pairing_expansions'] += 1
            if len(H) != len(G) or H.number_of_edges() != G.number_of_edges():
                raise AssertionError('Pairing order/size invariant violated.')
            stats.valid_connected += 1
            yield H


def _unique_stream(G, candidates, stats):
    key = canonical_code(G)
    seen = {key}
    stats.canonical_calls += 1
    stats.outputs += 1
    yield _decode(key)
    for H in candidates:
        stats.canonical_calls += 1
        key = canonical_code(H)
        if key not in seen:
            seen.add(key)
            stats.outputs += 1
            yield _decode(key)
    stats.status = 'complete'


def enumerate_fiber(G: nx.Graph, method='auto', *, stats=None) -> Iterator[nx.Graph]:
    """Stream every connected fiber class once.

    Validation runs when iteration starts. Successful exhaustion certifies a full
    enumeration; stopping consumption does not. No polynomial delay is promised.
    The original methods yield the canonical input first. The additive hybrid
    method uses compressed canonical representatives and native output order.
    """
    if method == 'hybrid':
        from .wl_native import enumerate_fiber as hybrid_fiber
        yield from hybrid_fiber(G, stats=stats)
        return
    stats = RunStats() if stats is None else stats
    stats.__dict__.update(RunStats().__dict__)
    G = checked(G)
    profile = stable_profile(G)
    structure = extract_structure(G, profile)
    stats.U, stats.P = candidate_bounds(structure)
    stats.method = select_method(method, stats.U, stats.P)
    if G.number_of_edges() - len(G) + 1 <= 1:
        candidates = iter(())
    elif stats.method == 'endpoint':
        candidates = _endpoint_candidates(G, profile, structure, stats)
    else:
        candidates = _pairing_candidates(G, structure, stats)
    yield from _unique_stream(G, candidates, stats)
