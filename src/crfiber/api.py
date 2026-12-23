"""Public graph-based interface to the enumeration and counting algorithms."""
from . import wl_fiber as wf, wl_matrix as wm, wl_intra as wi
from . import wl_delay, wl_integrated, wl_oracle, wl_equitable_prefix, wl_count

METHODS = (
    "endpoint-pairing", "equitable-blocks", "equitable-prefix",
    "tke-matrix", "tke-orbit", "tke-star", "tke-swap", "tke-adaptive",
    "streaming-orbit", "tke-delay", "tke-native",
)

def _pairing(G, stats):
    # Same native full-graph deduplication as the measured Endpoint Pairing.
    G = wf.checked(G)
    stable = wf.stable_profile(G)
    structure = wf.extract_structure(G, stable)
    stats.U, stats.P = wf.candidate_bounds(structure)
    stats.method = "pairing-native"
    seen = {wm.native_graph6(G)}
    stats.canonical_calls += 1
    stats.outputs += 1
    yield G
    if G.number_of_edges() - len(G) + 1 > 1:
        for H in wf._pairing_candidates(G, structure, stats):
            key = wm.native_graph6(H)
            stats.canonical_calls += 1
            if key not in seen:
                seen.add(key)
                stats.outputs += 1
                yield H
    stats.status = "complete"

def graph_stream(G, method="tke-adaptive"):
    """Return (iterator, statistics); statistics are updated during iteration."""
    limits = wi.Limits(max_keys=float("inf"), max_bytes=float("inf"))
    if method == "endpoint-pairing":
        stats = wf.RunStats()
        return _pairing(G, stats), stats
    if method in ("equitable-blocks", "equitable-prefix"):
        stats = wf.RunStats()
        fn = (wl_oracle.equitable_realizations if method == "equitable-blocks"
              else wl_equitable_prefix.equitable_prefix)
        return fn(G, stats=stats), stats
    if method in ("tke-matrix", "tke-orbit"):
        stats = wm.MatrixStats()
        return wm.enumerate_fiber(G, {"tke-matrix":"matrix", "tke-orbit":"matrix-orbit"}[method],
                                  stats=stats), stats
    if method in ("tke-star", "tke-swap", "tke-adaptive"):
        stats = wi.IntraStats()
        strategy = {"tke-star":"star", "tke-swap":"star-twin", "tke-adaptive":"selective"}[method]
        return wi.enumerate_fiber(G, strategy=strategy, stats=stats, limits=limits), stats
    if method in ("streaming-orbit", "tke-delay"):
        stats = wl_delay.DelayStats()
        return wl_delay.enumerate_fiber(G, method=method, stats=stats), stats
    if method == "tke-native":
        stats = wl_integrated.IntegratedStats()
        return wl_integrated.enumerate_fiber(G, stats=stats, limits=limits), stats
    raise ValueError(f"Unknown method: {method}")

def enumerate_fiber(G, method="tke-adaptive"):
    """Yield one graph from each isomorphism class in the connected fiber."""
    return graph_stream(G, method)[0]

def count_fiber(G):
    """Count the fiber without enumeration, by Burnside and Möbius inversion."""
    return wl_count.count_inventory(wm.inventory(wf.checked(G)))

wl_equivalent = wf.wl_equivalent
