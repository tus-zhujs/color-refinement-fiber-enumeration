"""Opt-in experimental native regular / existing selective exact enumerator.

Native records retain generator vertex order. This is valid ONLY after the
regular_kernel recognizer: a single simple direct-edge type, one branch color,
and identical rooted decorations. Removing those fixed trees recovers the
kernel, so expansion preserves the native isomorphism-class bijection.
"""
from contextlib import closing
from dataclasses import dataclass
from time import perf_counter
from . import wl_fiber as wf
from . import wl_matrix as wm
from . import wl_native as wn
from . import wl_intra as wi


@dataclass
class IntegratedStats(wi.IntraStats):
    selected_backend: str = ''
    fallback_reason: str = ''
    native_max_n: int = 0


def choose_native(regular, resolve):
    """Resolve the recognized kernel using the dispatcher's actual backend priority."""
    info = None
    reasons = []
    if regular is not None:
        n, degree = regular
        for backend in (('genreg', 'geng') if degree == 3 else ('geng',)):
            candidate = resolve(backend)
            if candidate is None:
                reasons.append(f'{backend}: executable unavailable or capability probe failed')
            elif not candidate.supports(n, degree):
                reasons.append(f'{backend}: unsupported n={n}, degree={degree}, max_n={candidate.max_n}')
            else:
                info = candidate
                break
    else:
        reasons.append('Inventory is not the proved simple regular direct-edge subcase')
    return info, '; '.join(reasons)


def enumerate_fiber(G, method='integrated', *, stats=None, profile=False, limits=None):
    stats = IntegratedStats() if stats is None else stats
    stats.__dict__.update(IntegratedStats(method=method).__dict__)
    if method != 'integrated':
        raise ValueError('method must be integrated')
    G = wf.checked(G)
    if G.number_of_edges()-len(G)+1 <= 1:
        stats.selected_backend = 'singleton'
        stats.outputs = stats.expansions = stats.accepted_orbits = 1
        yield wf._decode(wf.canonical_code(G))
        stats.status = 'complete'
        return
    inv = wm.inventory(G)
    regular = wn.regular_kernel(inv)
    info, stats.fallback_reason = choose_native(regular, wn.native_info)
    if info is None:
        stats.selected_backend = 'selective'
        # Existing counters aggregate strategy choices at completed-prefix calls.
        # No change to the 64 / 1024-table selector or its orbit tests.
        try:
            yield from wi.enumerate_fiber(G, strategy='selective', stats=stats,
                                          profile=profile, limits=limits)
        finally:
            stats.method = 'integrated'
        return
    stats.selected_backend = info.backend
    stats.native_max_n = info.max_n
    # Never catch a native error and restart: even partial output is irrevocable.
    n, degree = regular
    with closing(wn.regular_graphs(info, n, degree)) as kernels:
        while True:
            start = perf_counter()
            try:
                H = next(kernels)
            except StopIteration:
                stats.native_seconds += perf_counter()-start
                break
            stats.native_seconds += perf_counter()-start
            raw_key = (tuple(inv.colors), 1,
                       tuple(sorted((0, min(u, v), max(u, v), 1) for u, v in H.edges())))
            start = perf_counter()
            expanded = wm.expand(inv, raw_key)
            stats.expansion_seconds += perf_counter()-start
            stats.outputs += 1
            stats.expansions += 1
            stats.accepted_orbits += 1
            yield expanded
    stats.status = 'complete'
