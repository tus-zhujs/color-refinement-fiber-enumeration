"""Independent labeled equitable-layer realization baseline (not FPT in rank)."""
from itertools import combinations
import networkx as nx
from .wl_fiber import (RunStats, checked, stable_profile, extract_structure,
                      candidate_bounds, _lazy_product, _unique_stream)


def _depth_first(initial, children, complete):
    """Lazy state-stack traversal; depth is independent of Python call depth."""
    stack = [iter([initial])]
    while stack:
        try:
            state = next(stack[-1])
        except StopIteration:
            stack.pop()
            continue
        if complete(state):
            if not any(state[1]):
                yield state[2]
        else:
            stack.append(iter(children(state)))


def regular_layers(vertices, degrees):
    """All labeled simple degree realizations in ordered vertex-elimination order."""
    vertices = tuple(vertices)
    n = len(vertices)

    def children(state):
        i, residual, edges = state
        eligible = [j for j in range(i + 1, n) if residual[j] > 0]
        k = residual[i]
        if k < 0 or k > len(eligible):
            return
        for selected in combinations(eligible, k):
            new = list(residual)
            new[i] = 0
            for j in selected:
                new[j] -= 1
            if sum(new) % 2 == 0 and all(0 <= new[j] <= n-i-2 for j in range(i+1, n)):
                yield i+1, tuple(new), edges + tuple((vertices[i], vertices[j]) for j in selected)

    yield from _depth_first((0, tuple(degrees), ()), children, lambda state: state[0] == n)


def bipartite_layers(A, B, da, db):
    """All labeled bipartite realizations with prescribed row/column degrees."""
    A, B = tuple(A), tuple(B)

    def children(state):
        i, residual, edges = state
        eligible = [j for j in range(len(B)) if residual[j] > 0]
        for selected in combinations(eligible, da[i]):
            new = list(residual)
            for j in selected:
                new[j] -= 1
            if all(0 <= degree <= len(A)-i-1 for degree in new):
                yield i+1, tuple(new), edges + tuple((A[i], B[j]) for j in selected)

    yield from _depth_first((0, tuple(db), ()), children, lambda state: state[0] == len(A))


def _equitable_candidates(G, profile, stats):
    factories = []
    for i, A in enumerate(profile.cells):
        degree = profile.degrees[i][i]
        factories.append(lambda A=A, degree=degree: regular_layers(A, [degree]*len(A)))
        for j in range(i + 1, len(profile.cells)):
            B = profile.cells[j]
            da, db = profile.degrees[i][j], profile.degrees[j][i]
            factories.append(lambda A=A, B=B, da=da, db=db:
                             bipartite_layers(A, B, [da]*len(A), [db]*len(B)))
    for layers in _lazy_product(factories):
        stats.choices += 1
        H = nx.Graph()
        H.add_nodes_from(range(len(G)))
        H.add_edges_from(edge for layer in layers for edge in layer)
        if nx.is_connected(H):
            stats.valid_connected += 1
            yield H


def equitable_realizations(G: nx.Graph, *, stats=None):
    """Stream exact whole-graph classes from all labeled equitable realizations.

    Relative layer placements are retained. Canonical input is yielded first.
    Layer realizations and their product are generated lazily, not materialized.
    """
    stats = RunStats() if stats is None else stats
    stats.__dict__.update(RunStats(method='equitable').__dict__)
    G = checked(G)
    profile = stable_profile(G)
    stats.U, stats.P = candidate_bounds(extract_structure(G, profile))
    yield from _unique_stream(G, _equitable_candidates(G, profile, stats), stats)
