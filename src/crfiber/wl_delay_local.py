"""Appendix A exact bounded integer feasibility and streaming matrix enumeration."""
from collections.abc import Mapping, Set
from dataclasses import dataclass
from operator import index

import networkx as nx


LOCAL_COUNTERS = ('feasibility_calls', 'matching_calls', 'flow_calls',
                  'preliminary_rejections', 'exact_infeasibility_rejections',
                  'coordinate_assignments', 'local_matrices_yielded',
                  'max_gadget_vertices', 'max_gadget_edges')


@dataclass(frozen=True)
class _Layer:
    palindromic: bool
    row_count: int
    margins: tuple
    endpoints: tuple


def _integers(vector, name):
    if isinstance(vector, (str, bytes, Mapping, Set)):
        raise TypeError(f'{name} must be an ordered vector of integers')
    values = []
    for value in vector:
        if isinstance(value, bool):
            raise TypeError(f'{name} must contain integers')
        values.append(index(value))
    return tuple(values)


def _prepare(t, lower, upper):
    """Validate the numeric layer and intersect bounds with inventory capacities."""
    rows = _integers(t.outgoing, 'outgoing margins')
    cols = _integers(t.incoming, 'incoming margins')
    if not isinstance(t.palindromic, bool) or (t.palindromic and cols):
        raise ValueError('Invalid orientation or incoming margins for path type')
    coordinates = tuple(_integers(pair, 'coordinate') for pair in t.coordinates)
    if len(set(coordinates)) != len(coordinates):
        raise ValueError('Duplicate matrix coordinate')
    endpoints = []
    for u, v in coordinates:
        if not 0 <= u < len(rows) or not 0 <= v < (len(rows) if t.palindromic else len(cols)):
            raise ValueError('Matrix coordinate outside margin vectors')
        if t.palindromic and u > v:
            raise ValueError('Palindromic coordinates must be in upper-triangular form')
        # Distinct row/column copies even when the branch labels coincide.
        endpoints.append((u, v if t.palindromic else len(rows) + v))

    caps = _integers(t.capacities, 'intrinsic capacities')
    if len(caps) != len(endpoints) or any(c < 0 for c in caps):
        raise ValueError('Expected one nonnegative intrinsic capacity per coordinate')
    raw_lo = (0,) * len(caps) if lower is None else _integers(lower, 'lower bounds')
    raw_hi = caps if upper is None else _integers(upper, 'upper bounds')
    if len(raw_lo) != len(caps) or len(raw_hi) != len(caps):
        raise ValueError('Expected one bound per coordinate')
    # The inventory capacities already encode the short-path simplicity rules.
    lo = [max(0, x) for x in raw_lo]
    hi = [min(c, x) for c, x in zip(caps, raw_hi)]
    return _Layer(t.palindromic, len(rows), rows + cols, tuple(endpoints)), lo, hi


def _record_size(stats, graph):
    stats.max_gadget_vertices = max(stats.max_gadget_vertices, len(graph))
    stats.max_gadget_edges = max(stats.max_gadget_edges, graph.number_of_edges())


def _matching(residual, endpoints, capacities, stats):
    graph = nx.Graph()
    demand = []
    port = 0
    for degree in residual:
        demand.append(range(port, port + degree))
        port += degree
    graph.add_nodes_from(range(port))
    for (u, v), capacity in zip(endpoints, capacities):
        for _ in range(capacity):
            # An unused pair matches internally. A used pair consumes distinct
            # demand vertices, including when both ports belong to one branch.
            graph.add_edge(port, port + 1)
            graph.add_edges_from((port, d) for d in demand[u])
            graph.add_edges_from((port + 1, d) for d in demand[v])
            port += 2
    if stats is not None:
        _record_size(stats, graph)
        stats.matching_calls += 1
    try:
        matching = nx.max_weight_matching(graph, maxcardinality=True)
        return 2 * len(matching) == len(graph)
    finally:
        graph.clear()  # Release adjacency even if a NetworkX view contains a cycle.


def _flow(residual, layer, capacities, total, stats):
    graph = nx.DiGraph()
    source, sink = -1, -2
    for i, value in enumerate(residual):
        if value:
            if i < layer.row_count:
                graph.add_edge(source, i, capacity=value)
            else:
                graph.add_edge(i, sink, capacity=value)
    for (u, v), capacity in zip(layer.endpoints, capacities):
        if capacity:
            graph.add_edge(u, v, capacity=capacity)
    if stats is not None:
        _record_size(stats, graph)
        stats.flow_calls += 1
    try:
        network = nx.algorithms.flow.edmonds_karp(graph, source, sink)
        value = network.graph['flow_value']
        network.clear()
        return value == total
    finally:
        graph.clear()


def _reject(stats):
    if stats is not None:
        stats.preliminary_rejections += 1
    return False


def _feasible(layer, lo, hi, stats, completion):
    """Count well-formed decisions, including root, fixed-value and completion queries."""
    if stats is not None:
        stats.feasibility_calls += 1
        if completion:
            stats.completion_feasibility_calls += 1
    residual = list(layer.margins)
    for (u, v), lower, upper in zip(layer.endpoints, lo, hi):
        if lower > upper:
            return _reject(stats)
        residual[u] -= lower
        residual[v] -= lower
    if any(x < 0 for x in residual):
        return _reject(stats)
    if layer.palindromic:
        total = sum(residual)
        if total % 2:
            return _reject(stats)
    else:
        total = sum(residual[:layer.row_count])
        if total != sum(residual[layer.row_count:]):
            return _reject(stats)
    if total == 0:
        return True  # The lower vector itself realizes every margin.

    available = [0] * len(residual)
    capacities = []
    for (u, v), lower, upper in zip(layer.endpoints, lo, hi):
        limit = residual[u] // 2 if u == v else min(residual[u], residual[v])
        capacity = min(upper - lower, limit)
        capacities.append(capacity)
        available[u] += capacity
        available[v] += capacity
    if any(needed > offered for needed, offered in zip(residual, available)):
        return _reject(stats)
    feasible = (_matching(residual, layer.endpoints, capacities, stats) if layer.palindromic
                else _flow(residual, layer, capacities, total, stats))
    if not feasible and stats is not None:
        stats.exact_infeasibility_rejections += 1
    return feasible


def bounded_feasible(t, lower=None, upper=None, *, stats=None, completion=False):
    """Decide bounded integer feasibility. Malformed vectors and solver failures raise."""
    layer, lo, hi = _prepare(t, lower, upper)
    return _feasible(layer, lo, hi, stats, completion)


def stream_local_tables(t, lower=None, upper=None, *, stats=None):
    """Yield each feasible coordinate tuple once, in ascending lexicographic order."""
    layer, lo, hi = _prepare(t, lower, upper)
    if not _feasible(layer, lo, hi, stats, False):
        return
    # Bounds that already fix an entry require no further branching decision.
    free = [(i, range(x, y + 1)) for i, (x, y) in enumerate(zip(lo, hi)) if x < y]
    if not free:
        if stats is not None:
            stats.local_matrices_yielded += 1
        yield tuple(lo)
        return
    stack = [iter(free[0][1])]
    while stack:
        i, domain = free[len(stack) - 1]
        try:
            value = next(stack[-1])
        except StopIteration:
            lo[i], hi[i] = domain.start, domain.stop - 1
            stack.pop()
            continue
        lo[i] = hi[i] = value
        if stats is not None:
            stats.coordinate_assignments += 1
        if _feasible(layer, lo, hi, stats, False):
            if len(stack) == len(free):
                if stats is not None:
                    stats.local_matrices_yielded += 1
                yield tuple(lo)
            else:
                stack.append(iter(free[len(stack)][1]))
