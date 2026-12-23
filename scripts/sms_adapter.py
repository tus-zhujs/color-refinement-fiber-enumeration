"""Campaign VII adapter for the pinned upstream SMS/PySMS checkout."""
import ast
import os
from itertools import accumulate
from pathlib import Path
import subprocess
import sys

import networkx as nx

from crfiber.wl_fiber import stable_profile


SOURCE = Path(os.environ.get('CRFIBER_SMS_SOURCE', Path(__file__).resolve().parents[1] / '.tools/sat-modulo-symmetries'))
REVISION = '0f53aae5aa053287bbf15adeee563fc29ce02bd9'
EXECUTABLE = SOURCE / 'build/src/smsg'
FLAGS = ['--connected', '--all-graphs', '--frequency', '30', '--cutoff', '0',
         '--graph-format', '0']


def encode(graph, path):
    sys.path.insert(0, str(SOURCE))
    try:
        from pysms.graph_builder import GraphEncodingBuilder
    finally:
        sys.path.pop(0)
    profile = stable_profile(graph)
    sizes = [len(cell) for cell in profile.cells]
    bounds = list(accumulate(sizes, initial=0))
    cells = [range(a, b) for a, b in zip(bounds, bounds[1:])]
    cnf = GraphEncodingBuilder(len(graph))
    for cell, row in zip(cells, profile.degrees):
        for vertex in cell:
            for targets, degree in zip(cells, row):
                edges = [cnf.var_edge(vertex, v) for v in targets if v != vertex]
                if degree == 0 or degree == len(edges):
                    cnf.extend([[edge if degree else -edge] for edge in edges])
                else:
                    cnf.counterFunction(edges, degree, atMost=degree, atLeast=degree)
    with path.open('w') as stream:
        cnf.print_dimacs(stream)
    return sizes


def sms_graphs(graph, directory, executable):
    cnf = directory / 'profile.cnf'
    sizes = encode(graph, cnf)
    command = ['stdbuf', '-oL', executable, '--vertices', str(len(graph)), *FLAGS,
               '--initial-partition', *map(str, sizes), '--dimacs', str(cnf)]
    # The edge-list protocol also supports orders beyond the native graph6 writer's 62.
    with (directory / 'sms.log').open('w') as log:
        process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log, text=True)
        count = 0
        reported = None
        try:
            for line in process.stdout:
                if line.startswith('['):
                    result = nx.empty_graph(len(graph))
                    result.add_edges_from(ast.literal_eval(line))
                    count += 1
                    yield result
                else:
                    log.write(line)
                    if line.startswith('Number of graphs:'):
                        reported = int(line.split(':')[1])
            code = process.wait()
            if code != 20 or reported != count:
                raise RuntimeError(f'SMS exit {code}, reported {reported}, received {count}')
        finally:
            if process.poll() is None:
                process.kill()
            process.wait()
            process.stdout.close()
