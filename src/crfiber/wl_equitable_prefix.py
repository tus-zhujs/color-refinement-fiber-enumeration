"""Uncompressed equitable-block prefix orbits; bounded classical reference.

Contract: one representative of every connected simple uncolored uniform-start
1-WL class of G, with stats.status='complete' ONLY on normal exhaustion.
No typed-kernel extraction, singleton shortcut, or factorial group enumeration.

Proof: fix an invariant order of unordered stable-cell pairs. At depth k all
first k blocks are COMPLETE. The product of symmetric groups of the original
stable cells preserves each block domain. Deleting the last completed block
is therefore an equivariant parent. For a retained parent X, two extensions
(X,A),(X,B) have the same colored-graph key iff a color-preserving automorphism
of X maps A to B. Enumerating all labeled regular/biregular extensions and
retaining each such key once gives all child orbits, exactly once. Induction
proves completeness and uniqueness at every depth. Full equitable realizations
have the original uniform-start refinement trajectory (induction on rounds),
so their intrinsic stable cells are exactly these cells. Thus uncolored
isomorphisms at the leaves preserve them. Filtering connected leaves gives the
full uncolored connected fiber, with no extra final quotient necessary.

Empty future BLOCKS are safe because their domains are invariant and the depth
is fixed; this is NOT a canonical test on an arbitrary zero-filled coordinate
prefix. Relative placements are always canonicalized jointly.

This reference still visits every labeled extension of a retained parent. Its
sibling caches and nauty work can be expensive. There is no private order/group
cap; the comparison supervisor enforces the common wall/RSS policy. Exceptions
and abandoned iterators do not certify exhaustion. No optimality claim.
"""
from time import perf_counter

import networkx as nx
import pynauty
from .wl_fiber import RunStats, checked, stable_profile, _timed_call, _timed_generation
from .wl_oracle import regular_layers, bipartite_layers


def prefix_key(H, cells):
    """Exact colored adjacency key, with color sequence explicitly retained."""
    color = {v: i for i, cell in enumerate(cells) for v in cell}
    order = pynauty.canon_label(pynauty.Graph(len(H),
        adjacency_dict={v: list(H[v]) for v in H},
        vertex_coloring=[set(cell) for cell in cells]))
    pos = {v: i for i, v in enumerate(order)}
    return (tuple(color[v] for v in order),
            tuple(sorted(tuple(sorted((pos[u], pos[v]))) for u, v in H.edges())))


def equitable_prefix(G, *, stats=None, profile=False):
    """A choice is one labeled block realization appended to its retained parent.

    Retentions and duplicate rejections include the final block. Connectivity
    is tested on retained full graphs. Prefix-key timing starts after the
    temporary graph has been assembled from edges.
    """
    stats = RunStats() if stats is None else stats
    stats.__dict__.update(RunStats(method='equitable-prefix').__dict__)
    start = perf_counter() if profile else None
    diagnostics = None
    if profile:
        stats.diagnostics = diagnostics = dict(preprocessing_seconds=0., local_generation_seconds=0.,
            canonical_seconds=0., connectivity_seconds=0., prefix_extensions_retained=0,
            duplicate_prefix_extensions=0, disconnected_collections=0)
    G = checked(G); p = stable_profile(G)
    factories = []
    # Zero-degree blocks have a single empty realization; omit them invariantly.
    for i, A in enumerate(p.cells):
        for j in range(i, len(p.cells)):
            B = p.cells[j]; da, db = p.degrees[i][j], p.degrees[j][i]
            if not da:
                continue
            if i == j:
                factories.append(lambda A=A, da=da: regular_layers(A, [da]*len(A)))
            else:
                factories.append(lambda A=A, B=B, da=da, db=db:
                    bipartite_layers(A, B, [da]*len(A), [db]*len(B)))
    if profile:
        diagnostics['preprocessing_seconds'] = perf_counter() - start

    def children(edges, depth):
        seen = set()
        layers = factories[depth]()
        if profile:
            layers = _timed_generation(layers, diagnostics)
        for layer in layers:
            stats.choices += 1
            child = edges + layer
            H = nx.empty_graph(len(G)); H.add_edges_from(child)
            stats.canonical_calls += 1
            key = (_timed_call(diagnostics, 'canonical_seconds', prefix_key, H, p.cells)
                   if profile else prefix_key(H, p.cells))
            if key not in seen:
                seen.add(key)
                if profile:
                    diagnostics['prefix_extensions_retained'] += 1
                yield child
            elif profile:
                diagnostics['duplicate_prefix_extensions'] += 1

    if not factories:
        stats.outputs += 1
        yield G.copy()  # The only connected edgeless input has one vertex.
    else:
        stack = [iter(children((), 0))]
        while stack:
            try:
                edges = next(stack[-1])
            except StopIteration:
                stack.pop(); continue
            if len(stack) == len(factories):
                H = nx.empty_graph(len(G)); H.add_edges_from(edges)
                connected = (_timed_call(diagnostics, 'connectivity_seconds', nx.is_connected, H)
                             if profile else nx.is_connected(H))
                if connected:
                    stats.valid_connected += 1
                    stats.outputs += 1
                    yield H
                elif profile:
                    diagnostics['disconnected_collections'] += 1
            else:
                stack.append(iter(children(edges, len(stack))))
    stats.status = 'complete'
