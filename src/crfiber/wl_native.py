"""Structure-aware native regular kernels; all other inventories use matrix-orbit.

GENREG short code is shared with the frozen benchmark adapter. Native output is
isomorph-free; normalization uses the existing compressed key and expansion.
Only normal iterator exhaustion certifies completion. Close abandoned iterators.
"""
from contextlib import closing
from dataclasses import dataclass
from itertools import combinations_with_replacement
from pathlib import Path
import os
import re
import shutil
import subprocess
import tempfile
from time import perf_counter

import networkx as nx
from . import wl_fiber as wf
from . import wl_matrix as wm

ROOT = Path(__file__).resolve().parents[2]


@dataclass
class HybridStats(wm.MatrixStats):
    selected_backend: str = ''
    fallback_reason: str = ''
    native_max_n: int = 0
    native_seconds: float = 0.0
    expansion_seconds: float = 0.0


@dataclass(frozen=True)
class NativeInfo:
    backend: str
    executable: str
    max_n: int

    def supports(self, n, degree):
        return (4 <= n <= self.max_n and 3 <= degree < n and n*degree % 2 == 0
                and (self.backend != 'genreg' or (degree == 3 and n <= 255)))


def regular_kernel(inv):
    """Recognize the *entire* direct-edge, one-cell, simple regular inventory."""
    b = len(inv.colors)
    if b < 4 or len(set(inv.colors)) != 1 or len(inv.types) != 1:
        return None
    if len(inv.trees) != b or len(set(inv.trees)) != 1:
        return None
    t = inv.types[0]
    if (not t.palindromic or t.length != 1 or t.incoming or t.trees
            or t.word != (inv.colors[0], inv.colors[0]) or len(t.outgoing) != b):
        return None
    if len(set(t.outgoing)) != 1:
        return None
    d = t.outgoing[0]
    if not 3 <= d < b or b*d % 2 or t.multiplicity != b*d//2:
        return None
    expected = tuple(combinations_with_replacement(range(b), 2))
    if t.coordinates != expected or t.capacities != tuple(int(u != v) for u, v in expected):
        return None
    return b, d


def native_info(backend):
    """Resolve an executable and query its actual compiled limit before output.

    WL_FIBER_GENREG / WL_FIBER_GENG override discovery; empty disables that
    backend. Unknown capability responses are treated as unavailable, never
    guessed. The GENREG decoder supports byte orders (installed build: 99).
    """
    if backend not in ('genreg', 'geng'):
        raise ValueError('Unknown native backend')
    env = 'WL_FIBER_'+backend.upper()
    defaults = ([ROOT/'.tools/genreg/GenReg', 'GenReg', 'genreg'] if backend == 'genreg'
                else [ROOT/'.tools/nauty2_9_3/gengL', 'geng', 'gengL', 'nauty-geng'])
    candidates = [os.environ[env]] if env in os.environ else defaults
    for candidate in candidates:
        executable = shutil.which(str(candidate)) if candidate else None
        if executable is None:
            continue
        command = ([executable, '1000', '3', '-s', 'stdout'] if backend == 'genreg'
                   else [executable, '-q', '1000', '0:0'])
        try:
            probe = subprocess.run(command, capture_output=True, timeout=5)
            message = (probe.stdout+probe.stderr).decode('utf8', errors='replace')
            pattern = r'maximal (\d+) Knoten' if backend == 'genreg' else r'n must be in the range 1\.\.(\d+)'
            match = re.search(pattern, message)
            if probe.returncode and match:
                return NativeInfo(backend, str(Path(executable).resolve()), int(match[1]))
        except (OSError, subprocess.TimeoutExpired):
            continue
    return None


def shortcode(stream, n, degree=3):
    """GENREG common-prefix byte + remaining upper-edge bytes (not graph6).

    Shared decoder from scripts/p2_methods.py, with explicit byte-order guards.
    Truncated or malformed records fail rather than certifying exhaustion.
    """
    if not 1 <= n <= 255 or not 0 < degree < n or n*degree % 2:
        raise ValueError('Unsupported GENREG short-code dimensions')
    width = n*degree//2
    previous = bytes(width); first = True
    while prefix := stream.read(1):
        same = prefix[0]
        if same > width or (first and same):
            raise ValueError('Invalid GENREG prefix')
        tail = stream.read(width-same)
        if len(tail) != width-same:
            raise ValueError('Truncated GENREG short code')
        code = previous[:same]+tail; previous = code; first = False
        G = nx.Graph(); G.add_nodes_from(range(n)); at = 0
        for u in range(n):
            need = degree-G.degree(u)
            if need < 0:
                raise ValueError('Invalid GENREG degree')
            for v in code[at:at+need]:
                v -= 1
                if not u < v < n or G.has_edge(u, v):
                    raise ValueError('Invalid GENREG edge')
                G.add_edge(u, v)
            at += need
        if at != width or any(d != degree for _, d in G.degree()) or not nx.is_connected(G):
            raise ValueError('Invalid GENREG graph')
        yield G


def regular_graphs(info, n, degree):
    """Stream validated connected kernels; check exit status and reap on close.

    Stderr goes to a temporary file to avoid pipe deadlocks. A failure at any
    point is propagated; callers must never restart after partial output.
    """
    if not info.supports(n, degree):
        raise ValueError(f'{info.backend} does not support n={n}, d={degree}')
    command = ([info.executable, str(n), '3', '-s', 'stdout'] if info.backend == 'genreg'
               else [info.executable, '-c', '-q', f'-d{degree}', f'-D{degree}',
                     str(n), f'{n*degree//2}:{n*degree//2}'])
    with tempfile.TemporaryFile() as error:
        process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=error)
        count = 0
        try:
            def graph6():
                for line in process.stdout:
                    if not line.endswith(b'\n'):
                        raise ValueError('Truncated geng graph6 record')
                    H = nx.from_graph6_bytes(line.rstrip(b'\n'))
                    if (len(H) != n or any(d != degree for _, d in H.degree())
                            or nx.number_of_selfloops(H) or not nx.is_connected(H)):
                        raise ValueError('Invalid geng regular graph')
                    yield H
            graphs = shortcode(process.stdout, n, degree) if info.backend == 'genreg' else graph6()
            for H in graphs:
                count += 1
                yield H
            status = process.wait()
            error.seek(0)
            message = error.read().decode('utf8', errors='replace')
            if status:
                raise RuntimeError(f'{info.backend} exited {status}: {message[-500:]}')
            if not count:
                raise RuntimeError(f'{info.backend} produced no kernels for a nonempty regular class')
            if info.backend == 'genreg':
                summary = re.search(r'(\d+) Graphen erzeugt', message)
                if summary is None or int(summary[1]) != count:
                    raise RuntimeError('GENREG completion count missing or inconsistent')
        finally:
            if process.poll() is None:
                process.terminate()
                try:
                    process.wait(timeout=1)
                except subprocess.TimeoutExpired:
                    process.kill(); process.wait()
            process.stdout.close()


def enumerate_fiber(G, method='hybrid', *, stats=None, profile=False):
    """Native specialization with exact general fallback; auto is unchanged."""
    stats = HybridStats() if stats is None else stats
    stats.__dict__.update(HybridStats(method=method).__dict__)
    if method != 'hybrid':
        raise ValueError('method must be hybrid')
    G = wf.checked(G)
    p = wf.stable_profile(G)
    structure = wf.extract_structure(G, p)
    stats.U, stats.P = wf.candidate_bounds(structure)
    if G.number_of_edges()-len(G)+1 <= 1:
        stats.selected_backend = 'singleton'
        stats.expansions = stats.accepted_orbits = stats.outputs = 1
        yield wf._decode(wf.canonical_code(G))
        stats.status = 'complete'
        return
    inv = wm.inventory(G, p, structure)
    regular = regular_kernel(inv)
    info = None
    if regular:
        n, d = regular
        for backend in (('genreg', 'geng') if d == 3 else ('geng',)):
            candidate = native_info(backend)
            if candidate is not None and candidate.supports(n, d):
                info = candidate
                break
    if info is None:
        stats.selected_backend = 'matrix-orbit'
        stats.fallback_reason = ('No available native executable supports this order/degree'
                                 if regular else 'Unsupported typed-kernel inventory')
        try:
            yield from wm.enumerate_fiber(G, 'matrix-orbit', stats=stats, profile=profile)
        finally:
            stats.method = 'hybrid'
        return
    stats.selected_backend = info.backend
    stats.native_max_n = info.max_n
    # Native guarantees uniqueness; do not retain all outputs in memory.
    with closing(regular_graphs(info, n, d)) as kernels:
        while True:
            start = perf_counter()
            try:
                H = next(kernels)
            except StopIteration:
                stats.native_seconds += perf_counter()-start
                break
            stats.native_seconds += perf_counter()-start
            layer = tuple(int(H.has_edge(u, v)) for u, v in inv.types[0].coordinates)
            key = wm.canonical_key(inv, (layer,), stats, profile=profile)
            start = perf_counter()
            expanded = wm.expand(inv, key)
            stats.expansion_seconds += perf_counter()-start
            stats.expansions += 1
            stats.accepted_orbits += 1
            stats.outputs += 1
            yield expanded
    stats.status = 'complete'
