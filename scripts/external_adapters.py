"""Benchmark-only adapters; production algorithms are unchanged."""
from contextlib import redirect_stdout
from pathlib import Path
from time import perf_counter
import importlib.util
import subprocess
import networkx as nx
from crfiber import wl_fiber as wf
from crfiber import wl_matrix as wm
from crfiber.wl_native import shortcode
from cover_centralizer import cover_oracle


def native_program(G, method, executable, directory, counters):
    degrees = sorted(d for _,d in G.degree())
    command = ([executable,str(len(G)),'3','-s','stdout'] if method=='genreg' else
        [executable,'-c','-q',f'-d{degrees[0]}',f'-D{degrees[-1]}',
         str(len(G)),f'{G.number_of_edges()}:{G.number_of_edges()}'])
    with (directory/f'{method}.stderr').open('w') as err:
        process = subprocess.Popen(command,stdout=subprocess.PIPE,stderr=err)
        try:
            graphs = (shortcode(process.stdout,len(G)) if method=='genreg' else
                      (nx.from_graph6_bytes(line.strip()) for line in process.stdout))
            for H in graphs:
                counters['generated'] += 1
                # Cubic connected graphs all belong to the regular input fiber.
                if method=='genreg' or (sorted(d for _,d in H.degree())==degrees and wf.wl_equivalent(G,H)):
                    counters['valid_connected'] += 1
                    yield H
            if process.wait():
                raise RuntimeError(f'{method} failed: '+(directory/f'{method}.stderr').read_text()[-500:])
        finally:
            if process.poll() is None:
                process.kill(); process.wait()
            process.stdout.close()


def load_graphcovers(path):
    spec = importlib.util.spec_from_file_location('published_graphcovers', Path(path)/'covers.py')
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def published_covers(module, degree, directory):
    edges = ((0,2),(0,3),(0,4),(1,2),(1,3),(2,3),(3,5))
    edges = [list(e) for u,v in edges for e in ((u,v),(v,u))]
    # Unmodified author's complete, list-returning algorithm. No output until it
    # returns; the measured output delays honestly reflect this interface.
    with (directory/'graphcovers.stdout').open('w') as log, redirect_stdout(log):
        result = module.gen_graphCovers(edges, degree, nb_covers=None,
                                      cycle_edge=[[1,3],[2,3]], use_nx=False)
    for item in result:
        yield item.nxGraph


def centralizer_covers(degree):
    # Our independent permutation-pair normal form, NOT the author's timings.
    yield from cover_oracle(degree)
