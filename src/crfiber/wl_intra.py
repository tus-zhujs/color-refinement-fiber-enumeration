"""Opt-in saturating-star orbit sieve; no production selector is changed.

One exact cache spans a whole fixed-prefix local invocation, including all star
parents. The branch saturation invariant, not construction-history labels,
recovers the future domain. Verified twins use exact transpositions, never
vertex orbits. No automorphism-group calls are made by either star variant.

Counters: attempted_stars are complete pivot assignments actually generated;
twin_rejects counts excluded *bundle choices*, not inferred full assignments.
coordinate_nodes counts scalar-choice attempts inside star construction. Cache
bytes conservatively charge each stored tuple recursively (shared objects may
be charged more than once), plus set storage. Limits include suspended caches.
"""
from contextlib import closing
from dataclasses import dataclass, field, replace
from itertools import combinations, combinations_with_replacement, islice, product
import sys
from time import perf_counter

import networkx as nx
from . import wl_fiber as wf
from . import wl_matrix as wm
from .wl_matrix import deep_bytes


@dataclass(frozen=True)
class AdaptiveConfig:
    small_cutoff: int = 64
    upper_cutoff: int = 1024

    def __post_init__(self):
        if type(self.small_cutoff) is not int or type(self.upper_cutoff) is not int:
            raise ValueError('Adaptive cutoffs must be integers')
        if not 0 <= self.small_cutoff <= self.upper_cutoff:
            raise ValueError('Require 0 <= small_cutoff <= upper_cutoff')

    @property
    def probe_limit(self):
        return self.upper_cutoff + 1


ADAPTIVE_VARIANTS = {
    'default': AdaptiveConfig(),
    'small16': AdaptiveConfig(small_cutoff=16),
    'small256': AdaptiveConfig(small_cutoff=256),
    'upper256': AdaptiveConfig(upper_cutoff=256),
    'upper4096': AdaptiveConfig(upper_cutoff=4096),
}

# Profile-supported fields only. IntraStats inherits several MatrixStats
# fields that this enumerator does not update.
STAR_DIAGNOSTICS = (
    'attempted_stars', 'coordinate_nodes', 'retained_states', 'completed_table_candidates',
    'completed_local_orbits', 'completed_collections', 'duplicate_rejects',
    'partial_duplicate_rejects', 'completed_duplicate_rejects', 'cheap_rejects',
    'star_invocations', 'connectivity_tests', 'connectivity_rejects', 'canonical_calls',
    'expansions', 'outputs',
    'peak_cache_keys', 'peak_cache_mb', 'peak_cache_bytes', 'preprocessing_seconds',
    'local_generation_seconds', 'connectivity_seconds', 'canonical_seconds',
    'gadget_key_seconds', 'expansion_seconds',
)
SWAP_DIAGNOSTICS = (
    'twin_rejects', 'transposition_calls', 'transposition_tests', 'verified_transpositions',
    'prefix_transposition_tests', 'prefix_verified_transpositions', 'active_swap_invocations',
    'partial_transposition_tests', 'partial_verified_transpositions', 'transposition_seconds',
    'swap_use_seconds',
)
ADAPTIVE_DIAGNOSTICS = (
    'table_probes', 'probe_tables', 'probe_tables_materialized', 'complete_probes', 'truncated_probes',
    'probe_cache_hits', 'probe_cache_misses', 'peak_probe_cache_types', 'peak_probe_cache_tables',
    'baseline_invocations', 'baseline_with_swaps', 'baseline_without_swaps',
    'star_with_swaps', 'star_without_swaps', 'probe_seconds', 'selection_seconds',
)


@dataclass
class IntraStats(wm.MatrixStats):
    retained_states: int = 0
    attempted_stars: int = 0
    attempted_augmentations: int = 0
    coordinate_nodes: int = 0
    completed_table_candidates: int = 0
    completed_local_orbits: int = 0
    completed_collections: int = 0
    duplicate_rejects: int = 0
    partial_duplicate_rejects: int = 0
    completed_duplicate_rejects: int = 0
    connectivity_tests: int = 0
    connectivity_rejects: int = 0
    twin_rejects: int = 0
    transposition_calls: int = 0
    transposition_tests: int = 0
    verified_transpositions: int = 0
    prefix_transposition_tests: int = 0
    prefix_verified_transpositions: int = 0
    partial_transposition_tests: int = 0
    partial_verified_transpositions: int = 0
    active_swap_invocations: int = 0
    canonical_parent_rejects: int = 0
    automorphism_calls: int = 0
    numeric_feasibility_calls: int = 0
    numeric_feasibility_rejects: int = 0
    cheap_rejects: int = 0
    lex_tests: int = 0
    lex_permutation_tests: int = 0
    baseline_invocations: int = 0
    star_invocations: int = 0
    table_probes: int = 0
    probe_tables: int = 0
    probe_tables_materialized: int = 0
    complete_probes: int = 0
    truncated_probes: int = 0
    probe_cache_hits: int = 0
    probe_cache_misses: int = 0
    peak_probe_cache_types: int = 0
    peak_probe_cache_tables: int = 0
    baseline_with_swaps: int = 0
    baseline_without_swaps: int = 0
    star_with_swaps: int = 0
    star_without_swaps: int = 0
    adaptive_by_path: dict = field(default_factory=dict)
    probe_seconds: float = 0.0
    selection_seconds: float = 0.0
    preprocessing_seconds: float = 0.0
    connectivity_seconds: float = 0.0
    transposition_seconds: float = 0.0
    swap_use_seconds: float = 0.0
    local_generation_seconds: float = 0.0
    gadget_key_seconds: float = 0.0
    native_seconds: float = 0.0
    expansion_seconds: float = 0.0
    peak_cache_keys: int = 0
    peak_cache_bytes: int = 0
    peak_cache_mb: float = 0.0
    live_cache_keys: int = 0
    live_cache_bytes: int = 0


class CacheLimit(RuntimeError):
    pass


@dataclass
class Limits:
    max_keys: int = 100_000
    max_bytes: int = 128*1024**2
    deadline: float | None = None
    probes: dict = field(default_factory=dict)
    swaps: dict = field(default_factory=dict)

    def check(self):
        if self.deadline is not None and perf_counter() >= self.deadline:
            raise TimeoutError('Intra-type deadline exceeded; incomplete')


class OrbitCache:
    def __init__(self, stats, limits, profile=False):
        self.seen = set(); self.stats = stats; self.limits = limits
        self.profile = profile
        self.size = sys.getsizeof(self.seen)
        stats.live_cache_bytes += self.size
        if profile:
            stats.peak_cache_bytes = max(stats.peak_cache_bytes, stats.live_cache_bytes)

    def add(self, key):
        if key in self.seen:
            self.stats.duplicate_rejects += 1
            return False
        # Charge conservatively before continuing; never evict and continue.
        before = sys.getsizeof(self.seen)
        self.seen.add(key)
        cost = deep_bytes(key)+sys.getsizeof(self.seen)-before
        self.size += cost
        s = self.stats
        s.live_cache_keys += 1; s.live_cache_bytes += cost
        s.peak_cache_keys = max(s.peak_cache_keys, s.live_cache_keys)
        s.peak_cache_mb = max(s.peak_cache_mb, s.live_cache_bytes/1024**2)
        if self.profile:
            s.peak_cache_bytes = max(s.peak_cache_bytes, s.live_cache_bytes)
        if s.live_cache_keys > self.limits.max_keys or s.live_cache_bytes > self.limits.max_bytes:
            raise CacheLimit('Exact orbit cache limit exceeded; incomplete')
        return True

    def close(self):
        self.stats.live_cache_keys -= len(self.seen)
        self.stats.live_cache_bytes -= self.size
        self.seen.clear(); self.size = 0


def residuals(t, z):
    b = len(t.outgoing)
    rho = list(t.outgoing if t.palindromic else t.outgoing+t.incoming)
    for (u, v), value in zip(t.coordinates, z):
        rho[u] -= value
        rho[v if t.palindromic else b+v] -= value
    return tuple(rho)


def remaining(t, rho):
    b = len(t.outgoing)
    return tuple(v for v in range(b) if rho[v] or (not t.palindromic and rho[b+v]))


def cheap_feasible(t, z, rho):
    """Necessary bounds on the exact residual host at a STAR boundary only."""
    if any(x < 0 for x in rho):
        return False
    b = len(t.outgoing)
    if (sum(rho) % 2 if t.palindromic else sum(rho[:b]) != sum(rho[b:])):
        return False
    R = set(remaining(t, rho)); available = [0]*len(rho)
    for (u, v), cap, value in zip(t.coordinates, t.capacities, z):
        if not 0 <= value <= cap:
            return False
        if u not in R or v not in R:
            continue
        assert value == 0, 'Not a saturating-star boundary'
        if t.palindromic and u == v:
            available[u] += 2*min(cap, rho[u]//2)
        else:
            j = v if t.palindromic else b+v
            amount = min(cap, rho[u], rho[j])
            available[u] += amount; available[j] += amount
    return all(x <= y for x, y in zip(rho, available))


def numerical_feasible(t, z, rho):
    """True/False only for recognized complete production hosts; else None."""
    b = len(t.outgoing)
    source = [i for i, d in enumerate(t.outgoing) if d]
    target = [i for i, d in enumerate(t.incoming) if d]
    expected = tuple(combinations_with_replacement(source, 2) if t.palindromic else product(source, target))
    caps = tuple(0 if u == v and t.length < 3 else 1 if t.length == 1 else t.multiplicity for u, v in expected)
    if t.coordinates != expected or t.capacities != caps:
        return None
    if (sum(t.outgoing) != (2*t.multiplicity if t.palindromic else t.multiplicity)
            or (not t.palindromic and sum(t.incoming) != t.multiplicity)):
        return None
    # Same-cell short asymmetric hosts with forbidden diagonal are not complete rectangles.
    if not t.palindromic and set(source)&set(target) and t.length < 3:
        return None
    R = set(remaining(t, rho))
    if any(value for (u, v), value in zip(t.coordinates, z) if u in R and v in R):
        return None
    if any(x < 0 for x in rho):
        return False
    if t.palindromic:
        if sum(rho) % 2:
            return False
        if t.length == 1:
            return nx.is_graphical(rho, method='hh')
        if t.length == 2:
            return 2*max(rho, default=0) <= sum(rho)
        return True
    a, c = sorted(rho[:b], reverse=True), rho[b:]
    if sum(a) != sum(c):
        return False
    if t.length == 1:
        return all(sum(a[:k]) <= sum(min(k, x) for x in c) for k in range(1, b+1))
    return True


def coordinate_action(t, permutation):
    positions = {e: i for i, e in enumerate(t.coordinates)}
    image = []
    for (u, v), cap in zip(t.coordinates, t.capacities):
        e = (permutation[u], permutation[v])
        if t.palindromic:
            e = tuple(sorted(e))
        j = positions.get(e)
        if j is None or t.capacities[j] != cap:
            return None
        image.append(j)
    return tuple(image)


def immutable_action(inv, permutation):
    if any(inv.colors[i] != inv.colors[j] or inv.trees[i] != inv.trees[j] for i, j in enumerate(permutation)):
        return None
    actions = []
    for t in inv.types:
        if any(t.outgoing[i] != t.outgoing[j] or (t.incoming and t.incoming[i] != t.incoming[j])
               for i, j in enumerate(permutation)):
            return None
        action = coordinate_action(t, permutation)
        if action is None:
            return None
        actions.append(action)
    return tuple(actions)


def fixes(layer, action):
    return all(layer[i] == layer[j] for i, j in enumerate(action))


def prefix_twins(inv, prefix, limits, stats=None):
    # Immutable pair actions are built once per inventory. Every invocation
    # still filters those pairs against the actual completed prefix.
    if stats is not None:
        stats.transposition_calls += 1
    if inv not in limits.swaps:
        swaps = {}
        for u, v in combinations(range(len(inv.colors)), 2):
            p = list(range(len(inv.colors))); p[u], p[v] = p[v], p[u]
            if stats is not None:
                stats.transposition_tests += 1
            actions = immutable_action(inv, p)
            if actions is not None:
                swaps[u, v] = actions
                if stats is not None:
                    stats.verified_transpositions += 1
        limits.swaps[inv] = swaps
    candidates = limits.swaps[inv]
    result = {pair: actions[len(prefix)] for pair, actions in candidates.items()
              if all(fixes(layer, action) for layer, action in zip(prefix, actions))}
    if stats is not None:
        stats.prefix_transposition_tests += len(candidates)
        stats.prefix_verified_transpositions += len(result)
    return result


def _active_swaps(swaps):
    return any(any(i != j for i, j in enumerate(action)) for action in swaps.values())


def _observed_probe(tables, stats, layer):
    # A watchdog can stop before the bounded tuple reaches the cache.
    for table in tables:
        stats.probe_tables_materialized += 1
        layer['materialized_tables'] += 1
        yield table


def _adaptive_strategy(t, depth, swaps, config, stats, limits, profile):
    # A probe that fills the entire lookahead buffer has not demonstrated
    # exhaustion, even if the iterator actually has exactly that many tables.
    cache_key = (t, config)
    if profile:
        if depth not in stats.adaptive_by_path:
            stats.adaptive_by_path[depth] = dict(
                probe_cache_hits=0, probe_cache_misses=0, materialized_tables=0, probe_size=None, probe_complete=None,
                baseline_with_swaps=0, baseline_without_swaps=0, star_with_swaps=0,
                star_without_swaps=0, probe_seconds=0.0, selection_seconds=0.0)
        layer = stats.adaptive_by_path[depth]
    if cache_key not in limits.probes:
        if profile:
            stats.probe_cache_misses += 1
            layer['probe_cache_misses'] += 1
            begin = perf_counter()
        with closing(wm.local_tables(t)) as probe:
            bounded = islice(probe, config.probe_limit)
            tables = tuple(_observed_probe(bounded, stats, layer)) if profile else tuple(bounded)
        limits.probes[cache_key] = tables
        stats.table_probes += 1
        stats.probe_tables += len(tables)
        if profile:
            elapsed = perf_counter() - begin
            stats.probe_seconds += elapsed
            layer['probe_seconds'] += elapsed
            if len(tables) < config.probe_limit:
                stats.complete_probes += 1
            else:
                stats.truncated_probes += 1
            stats.peak_probe_cache_types = max(stats.peak_probe_cache_types, len(limits.probes))
            stats.peak_probe_cache_tables = max(stats.peak_probe_cache_tables,
                                                 sum(map(len, limits.probes.values())))
    elif profile:
        stats.probe_cache_hits += 1
        layer['probe_cache_hits'] += 1

    cached = limits.probes[cache_key]
    begin = perf_counter() if profile else 0
    active = _active_swaps(swaps)
    direct = len(cached) <= config.small_cutoff or (len(cached) <= config.upper_cutoff and not active)
    if profile:
        # This timer measures the active-swap test and cutoff decision only.
        elapsed = perf_counter() - begin
        stats.selection_seconds += elapsed
        layer['selection_seconds'] += elapsed
        layer['probe_size'] = len(cached)
        layer['probe_complete'] = len(cached) < config.probe_limit
        stats.active_swap_invocations += int(active)
        choice = ('baseline' if direct else 'star') + ('_with_swaps' if active else '_without_swaps')
        setattr(stats, choice, getattr(stats, choice) + 1)
        layer[choice] += 1
    return ('baseline', cached) if direct else ('star-twin', None)


def twin_blocks(neighbors, z, swaps, stats=None):
    partial_fixes = fixes
    if stats is not None:
        def partial_fixes(layer, action):
            stats.partial_transposition_tests += 1
            fixed = fixes(layer, action)
            stats.partial_verified_transpositions += int(fixed)
            return fixed
    blocks = []
    for v in neighbors:
        for block in blocks:
            if all((action := swaps.get(tuple(sorted((u, v))))) is not None
                   and partial_fixes(z, action) for u in block):
                block.append(v); break
        else:
            blocks.append([v])
    return blocks


def star_children(t, z, rho, swaps, stats, limits, profile=False):
    """Directly enumerate sorted scalar/pair bundles, undoing residual updates."""
    b = len(t.outgoing); R = remaining(t, rho); pivot = min(R)
    coords = {e: i for i, e in enumerate(t.coordinates)}
    def position(u, v):
        return coords.get(tuple(sorted((u, v))) if t.palindromic else (u, v))
    neighbors = [u for u in R if u != pivot]
    if profile and swaps:
        # Restriction-use time covers grouping the current pivot's neighbors.
        begin = perf_counter()
        blocks = twin_blocks(neighbors, z, swaps, stats)
        stats.swap_use_seconds += perf_counter() - begin
    else:
        blocks = twin_blocks(neighbors, z, swaps)
    bundles = [(w, j, position(pivot, w), None if t.palindromic else position(w, pivot))
               for j, block in enumerate(blocks) for w in block]
    values = list(z); left = list(rho)
    loop = position(pivot, pivot)
    cap = (t.capacities[loop] if loop is not None else 0)
    bound = min(cap, left[pivot]//2 if t.palindromic else min(left[pivot], left[b+pivot]))

    def assign(i, previous=None, block_id=None):
        limits.check()
        if i == len(bundles):
            if left[pivot] == 0 and (t.palindromic or left[b+pivot] == 0):
                stats.attempted_stars += 1
                yield tuple(values), tuple(left)
            return
        # The pivot must still fit in its remaining incident coordinates.
        out_cap = in_cap = 0
        for w, _, a, c in bundles[i:]:
            out_cap += min(t.capacities[a], left[w if t.palindromic else b+w]) if a is not None else 0
            if not t.palindromic:
                in_cap += min(t.capacities[c], left[w]) if c is not None else 0
        if left[pivot] > out_cap or (not t.palindromic and left[b+pivot] > in_cap):
            return
        w, block, a, c = bundles[i]
        low = previous if block == block_id else (0 if t.palindromic else (0, 0))
        high = min(t.capacities[a], left[pivot], left[w if t.palindromic else b+w]) if a is not None else 0
        if t.palindromic:
            stats.twin_rejects += min(high+1, low)
            choices = ((x, 0) for x in range(low, high+1))
        else:
            high_in = min(t.capacities[c], left[b+pivot], left[w]) if c is not None else 0
            # Count omitted local bundle choices, not hypothetical whole stars.
            stats.twin_rejects += min(high+1, low[0])*(high_in+1)
            if low[0] <= high:
                stats.twin_rejects += min(high_in+1, low[1])
            choices = ((x, y) for x in range(low[0], high+1)
                       for y in range(low[1] if x == low[0] else 0, high_in+1))
        for x, y in choices:
            stats.coordinate_nodes += 1 if t.palindromic else 2
            if a is not None:
                values[a] += x; left[pivot] -= x; left[w if t.palindromic else b+w] -= x
            if c is not None:
                values[c] += y; left[w] -= y; left[b+pivot] -= y
            yield from assign(i+1, x if t.palindromic else (x, y), block)
            if a is not None:
                values[a] -= x; left[pivot] += x; left[w if t.palindromic else b+w] += x
            if c is not None:
                values[c] -= y; left[w] += y; left[b+pivot] += y

    for amount in range(bound+1):
        stats.coordinate_nodes += 1
        if loop is not None:
            values[loop] += amount
        left[pivot] -= amount*(2 if t.palindromic else 1)
        if not t.palindromic:
            left[b+pivot] -= amount
        yield from assign(0)
        if loop is not None:
            values[loop] -= amount
        left[pivot] += amount*(2 if t.palindromic else 1)
        if not t.palindromic:
            left[b+pivot] += amount


def key_for(inv, layers, stats, profile):
    begin = perf_counter() if profile else 0
    try:
        return wm.canonical_key(inv, layers, stats=stats, profile=profile)
    finally:
        if profile:
            stats.gadget_key_seconds += perf_counter()-begin


def iter_layers(inv, prefix, *, strategy='star-twin', stats=None, limits=None,
                profile=False, connected_only=False, adaptive_config=ADAPTIVE_VARIANTS['default']):
    """Yield (raw layer, joint key), keeping raw labels coherent with prefix.

    Local calls include disconnected orbits by default. Full-fiber callers use
    connected_only on the final type. No earlier support connectivity is tested.
    """
    stats = IntraStats() if stats is None else stats
    limits = Limits() if limits is None else limits
    if strategy not in ('baseline', 'star', 'star-twin', 'star-twin-exact', 'selective'):
        raise ValueError('Unknown intra-type strategy')
    prefix = tuple(prefix); t = inv.types[len(prefix)]
    limits.check()
    swaps = {}
    if strategy not in ('star', 'baseline'):
        begin = perf_counter() if profile else 0
        swaps = prefix_twins(inv, prefix, limits, stats if profile else None)
        if profile:
            stats.transposition_seconds += perf_counter() - begin
            if strategy != 'selective':
                stats.active_swap_invocations += int(_active_swaps(swaps))
    cached = None
    if strategy == 'selective':
        strategy, cached = _adaptive_strategy(t, len(prefix), swaps, adaptive_config,
                                              stats, limits, profile)
    connected = wm.connected
    if profile and connected_only:
        def connected(inv, layers):
            stats.connectivity_tests += 1
            begin = perf_counter()
            result = wm.connected(inv, layers)
            stats.connectivity_seconds += perf_counter() - begin
            stats.connectivity_rejects += int(not result)
            return result
    cache = OrbitCache(stats, limits, profile)
    try:
        if strategy == 'baseline':
            stats.baseline_invocations += 1
            iterator = iter(cached) if cached is not None else wm.local_tables(t)
            while True:
                limits.check(); begin = perf_counter() if profile else 0
                try:
                    z = next(iterator)
                except StopIteration:
                    break
                finally:
                    if profile: stats.local_generation_seconds += perf_counter()-begin
                stats.completed_table_candidates += 1
                if connected_only and not connected(inv, prefix+(z,)):
                    continue
                key = key_for(inv, prefix+(z,), stats, profile)
                if cache.add(key):
                    stats.retained_states += 1; stats.completed_local_orbits += 1
                    yield z, key
                elif profile:
                    stats.completed_duplicate_rejects += 1
            return
        stats.star_invocations += 1
        def visit(z, rho, key=None):
            limits.check(); stats.retained_states += 1
            if not any(rho):
                stats.completed_local_orbits += 1
                if connected_only and not connected(inv, prefix+(z,)):
                    return
                yield z, key if key is not None else key_for(inv, prefix+(z,), stats, profile)
                return
            children = star_children(t, z, rho, swaps, stats, limits, profile)
            with closing(children):
                while True:
                    begin = perf_counter() if profile else 0
                    try:
                        y, sigma = next(children)
                        feasible = cheap_feasible(t, y, sigma)
                        if feasible and strategy == 'star-twin-exact':
                            stats.numeric_feasibility_calls += 1
                            if numerical_feasible(t, y, sigma) is False:
                                stats.numeric_feasibility_rejects += 1; feasible = False
                    except StopIteration:
                        break
                    finally:
                        if profile: stats.local_generation_seconds += perf_counter()-begin
                    if not feasible:
                        stats.cheap_rejects += 1; continue
                    complete = not any(sigma)
                    if complete:
                        stats.completed_table_candidates += 1
                    child_key = key_for(inv, prefix+(y,), stats, profile)
                    if cache.add(child_key):
                        yield from visit(y, sigma, child_key)
                    elif profile:
                        if complete:
                            stats.completed_duplicate_rejects += 1
                        else:
                            stats.partial_duplicate_rejects += 1
        zero = (0,)*len(t.coordinates)
        yield from visit(zero, residuals(t, zero))
    finally:
        cache.close()


def enumerate_fiber(G, *, strategy='star-twin', stats=None, limits=None, profile=False,
                    adaptive_config=ADAPTIVE_VARIANTS['default']):
    """Experimental full-fiber adapter; existing production methods untouched."""
    stats = IntraStats() if stats is None else stats
    stats.__dict__.update(IntraStats(method=strategy).__dict__)
    # Callers may reuse their limit policy across runs. Probe and action
    # caches belong to this enumeration, including while its stream is paused.
    limits = Limits() if limits is None else replace(limits, probes={}, swaps={})
    begin = perf_counter() if profile else 0
    G = wf.checked(G)
    if G.number_of_edges()-len(G)+1 <= 1:
        if profile:
            stats.preprocessing_seconds += perf_counter() - begin
        code = wf.canonical_code(G)
        if profile:
            begin = perf_counter()
        graph = wf._decode(code)
        if profile:
            stats.expansion_seconds += perf_counter() - begin
        stats.outputs = stats.expansions = 1
        yield graph
        stats.status = 'complete'; return
    inv = wm.inventory(G)
    if profile:
        stats.preprocessing_seconds += perf_counter() - begin
    def visit(prefix):
        terminal = len(prefix)+1 == len(inv.types)
        with closing(iter_layers(inv, prefix, strategy=strategy, stats=stats, limits=limits,
                                 profile=profile, connected_only=terminal,
                                 adaptive_config=adaptive_config)) as children:
            for z, key in children:
                if terminal:
                    stats.completed_collections += 1
                    begin = perf_counter() if profile else 0
                    H = wm.expand(inv, key)
                    if profile: stats.expansion_seconds += perf_counter()-begin
                    stats.expansions += 1; stats.outputs += 1
                    yield H
                else:
                    yield from visit(prefix+(z,))
    yield from visit(())
    stats.status = 'complete'
