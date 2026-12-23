"""Connected typed-kernel orbit counts by Burnside and partition Möbius inversion.

The counter uses the orbit-correspondence theorem and the numerical inventory.
It neither lists full collections nor calls an enumerator or expands a graph.
"""
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from itertools import permutations, product
from math import factorial, prod
from time import monotonic


@dataclass(frozen=True, order=True)
class Layer:
    palindromic: bool
    outgoing: tuple
    incoming: tuple
    entries: tuple  # (branch, branch, capacity) in independent-coordinate order

    @classmethod
    def from_path_type(cls, t):
        triples = tuple((u, v, cap) for (u, v), cap in zip(t.coordinates, t.capacities, strict=True))
        layer = cls(t.palindromic, t.outgoing, t.incoming, tuple(sorted(triples)))
        if t.palindromic:
            return layer
        transpose = cls(False, t.incoming, t.outgoing, tuple(sorted((v,u,c) for u,v,c in triples)))
        return min(layer, transpose)


@dataclass(frozen=True)
class Problem:
    colors: tuple  # equality partition of the indexed branches; labels have no other meaning
    layers: tuple

    @classmethod
    def from_inventory(cls, inv):
        names = {}
        colors = tuple(names.setdefault(c, len(names)) for c in inv.colors)
        # Each layer retains both endpoints in the SAME indexed branch universe.
        # A fixed reorder/transpose gives a support- and action-preserving bijection.
        return cls(colors, tuple(sorted(Layer.from_path_type(t) for t in inv.types)))

    def as_dict(self):
        return dict(colors=self.colors, layers=[vars(layer) for layer in self.layers])

    @classmethod
    def from_dict(cls, data):
        return cls(tuple(data['colors']), tuple(Layer(t['palindromic'], tuple(t['outgoing']),
            tuple(t['incoming']), tuple(map(tuple, t['entries']))) for t in data['layers']))


def integer_partitions(n, minimum=1):
    if n == 0:
        yield ()
        return
    for first in range(minimum, n + 1):
        for tail in integer_partitions(n - first, first):
            yield (first, *tail)


def centralizer_order(parts):
    return prod(j**m * factorial(m) for j, m in Counter(parts).items())


def _cell_actions(cell, aggregate):
    if not aggregate:
        for p in permutations(cell):
            yield p, 1
        return
    for parts in integer_partitions(len(cell)):
        image = []
        offset = 0
        for size in parts:
            cycle = cell[offset:offset + size]
            image.extend((*cycle[1:], cycle[0]))
            offset += size
        yield tuple(image), factorial(len(cell)) // centralizer_order(parts)


def branch_actions(colors, aggregate=True):
    """One representative per product conjugacy class, or each literal permutation."""
    cells = [tuple(i for i, c in enumerate(colors) if c == color) for color in dict.fromkeys(colors)]
    for choices in product(*(_cell_actions(cell, aggregate) for cell in cells)):
        permutation = list(range(len(colors)))
        for cell, (image, _) in zip(cells, choices):
            for i, j in zip(cell, image):
                permutation[i] = j
        yield tuple(permutation), prod(weight for _, weight in choices)


def set_partitions(b):
    """Restricted-growth strings, including partitions moved by the branch action."""
    if b < 1:
        raise ValueError("A kernel partition needs at least one branch")

    def extend(prefix, maximum):
        if len(prefix) == b:
            yield prefix, (-1)**maximum * factorial(maximum)
            return
        for value in range(maximum + 2):
            yield from extend((*prefix, value), max(maximum, value))

    yield from extend((0,), 0)


def coordinate_orbits(layer, permutation):
    """For each orbit return its support endpoints, capacity and unit margin vector."""
    b = len(permutation)
    entries = {(u, v): cap for u, v, cap in layer.entries}
    unseen = set(entries)
    orbits = []
    for u, v in entries:
        if (u, v) not in unseen:
            continue
        endpoints = []
        incidence = [0] * (b if layer.palindromic else 2 * b)
        while (u, v) in unseen:
            unseen.remove((u, v))
            endpoints.append((u, v))
            incidence[u] += 1
            incidence[v if layer.palindromic else b + v] += 1
            u, v = permutation[u], permutation[v]
            if layer.palindromic and u > v:
                u, v = v, u
        if (u, v) != endpoints[0]:
            raise ValueError("Branch action does not permute the layer's independent coordinates")
        capacity = min(entries[pair] for pair in endpoints)
        if capacity:
            orbits.append((tuple(endpoints), capacity, tuple(incidence)))
    return tuple(orbits)


def _within_blocks(orbit, blocks):
    return all(blocks[u] == blocks[v] for u, v in orbit[0])


def _assign(margins, orbits, heartbeat=None):
    # Suffix capacity is only a necessary test. Recurrence enforces each margin.
    remaining = [(0,) * len(margins)]
    for _, cap, contribution in reversed(orbits):
        remaining.append(tuple(left + cap * weight for left, weight in zip(remaining[-1], contribution)))
    remaining.reverse()

    @lru_cache(maxsize=16384)
    def solve(i, residual):
        nonlocal states
        states += 1
        if heartbeat and states % 1024 == 0:
            heartbeat(solve.cache_info().currsize)
        if any(r > bound for r, bound in zip(residual, remaining[i])):
            return 0
        if i == len(orbits):
            return int(not any(residual))
        _, cap, contribution = orbits[i]
        high = min(cap, *(r // a for r, a in zip(residual, contribution) if a))
        # If a margin has little suffix capacity, this orbit must fill the deficit.
        low = max(0, *((r - after + a - 1) // a for r, after, a in
                      zip(residual, remaining[i+1], contribution) if a))
        return sum(solve(i + 1, tuple(r - x*a for r, a in zip(residual, contribution)))
                   for x in range(low, high + 1))

    states = 0
    try:
        return solve(0, margins)
    finally:
        solve.cache_clear()


def _layer_counter(layer, permutation, heartbeat=None):
    orbits = coordinate_orbits(layer, permutation)

    # Cache the exact allowed-orbit mask only within this layer and group element.
    # Different partitions (including non-invariant ones) can have the same mask.
    @lru_cache(maxsize=256)
    def masked(indices):
        return _assign(layer.outgoing + layer.incoming, tuple(orbits[i] for i in indices), heartbeat)

    def count(blocks):
        indices = tuple(i for i, orbit in enumerate(orbits) if _within_blocks(orbit, blocks))
        return masked(indices)

    return count, masked.cache_info


def fixed_count(layer, permutation, blocks):
    """Local N_t(g,pi); one common integer is assigned to each allowed orbit."""
    count, _ = _layer_counter(layer, permutation)
    return count(blocks)


def connected_count(problem, progress=None, *, aggregate=True):
    """Return an integer only after the signed sum, group check and exact division.

    The entire partition sum is conjugation invariant: simultaneous relabeling
    permutes ALL partitions and preserves the supports and margin constraints.
    Local memoization is bounded. Count state is private and exceptions propagate.
    """
    colors, layers = problem.colors, problem.layers
    if not colors:
        raise ValueError("Use the rank-zero/one singleton theorem for branchless inputs")
    group_order = prod(factorial(size) for size in Counter(colors).values())
    total_classes = prod(sum(1 for _ in integer_partitions(size)) for size in Counter(colors).values())
    stats = dict(b=len(colors), s=len(layers), classes_processed=0,
                 classes_total=total_classes if aggregate else group_order,
                 partitions_processed=0, local_calls=0, mask_cache_entries=0, dp_cache_entries=0)
    next_report = 0.0

    def report(dp_entries=0, force=False):
        nonlocal next_report
        if progress and (force or monotonic() >= next_report):
            stats['dp_cache_entries'] = dp_entries
            progress(dict(stats))
            next_report = monotonic() + 1.0

    report(force=True)
    numerator = weight_sum = 0
    for permutation, weight in branch_actions(colors, aggregate):
        counters = [(*_layer_counter(layer, permutation, report if progress else None), copies)
                    for layer, copies in Counter(layers).items()]
        fixed_connected = 0
        for blocks, mu in set_partitions(len(colors)):
            term = 1
            for count, _, copies in counters:
                stats['local_calls'] += 1
                term *= count(blocks)**copies
                if not term:
                    break
            fixed_connected += mu * term
            stats['partitions_processed'] += 1
            stats['mask_cache_entries'] = sum(info().currsize for _, info, _ in counters)
            report()
        if fixed_connected < 0:
            raise ArithmeticError(f"Negative number of connected fixed collections for {permutation}")
        numerator += weight * fixed_connected
        weight_sum += weight
        stats['classes_processed'] += 1
    if weight_sum != group_order or numerator < 0 or numerator % group_order:
        raise ArithmeticError(f"Inconsistent Burnside numerator {numerator} or group order {group_order}")
    answer = numerator // group_order
    if answer < 1:
        raise ArithmeticError("A genuine connected input must have at least one realization")
    report(force=True)
    return answer


def count_inventory(inv, progress=None):
    if inv.m - inv.n + 1 in (0, 1) and not inv.colors:
        return 1
    return connected_count(Problem.from_inventory(inv), progress)


def connected_covers(max_d):
    """Simultaneous-conjugacy classes of transitive ordered permutation pairs by degree.

    All pairs form multisets of transitive components. Logarithmic differentiation
    of the resulting Euler product and exact divisor subtraction recover C_d.
    Index zero is a placeholder; no connected degree-zero cover is supplied.
    """
    all_pairs = [1]
    log_derivative = [0]
    connected = [0]
    for d in range(1, max_d + 1):
        all_pairs.append(sum(centralizer_order(parts) for parts in integer_partitions(d)))
        b = d * all_pairs[d] - sum(log_derivative[j] * all_pairs[d-j] for j in range(1, d))
        log_derivative.append(b)
        numerator = b - sum(j * connected[j] for j in range(1, d) if d % j == 0)
        if numerator <= 0 or numerator % d:
            raise ArithmeticError(f"Inconsistent cover generating function at degree {d}")
        connected.append(numerator // d)
    return connected
