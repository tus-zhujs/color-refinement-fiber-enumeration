"""Command-line interface for a single connected, simple graph6 input."""
import argparse
import json
from pathlib import Path
import sys
import time
from contextlib import nullcontext
from dataclasses import asdict
import networkx as nx
from .api import METHODS, count_fiber, graph_stream
from . import wl_fiber as wf

def read_graph(path):
    with Path(path).open("rb") as stream:
        lines = [line.strip() for line in stream if line.strip()]
    if len(lines) != 1:
        raise ValueError("Input must contain exactly one graph6 record")
    return wf.checked(nx.from_graph6_bytes(lines[0]))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    en = sub.add_parser("enumerate", help="Write one graph6 record per isomorphism class")
    en.add_argument("input")
    en.add_argument("--method", choices=METHODS, default="tke-adaptive")
    en.add_argument("--output", type=Path, help="Output file; default stdout")
    en.add_argument("--stats", type=Path, help="Save statistics after successful exhaustion")
    ct = sub.add_parser("count", help="Independent exact count")
    ct.add_argument("input")
    args = parser.parse_args()
    G = read_graph(args.input)
    if args.command == "count":
        print(count_fiber(G))
        return
    if args.output and args.output.resolve() == Path(args.input).resolve():
        parser.error("Input and output must be different")
    if args.stats and args.stats.resolve() in {Path(args.input).resolve(), *( [args.output.resolve()] if args.output else [])}:
        parser.error("Statistics, input and output must be different files")
    start = time.perf_counter()
    stream, stats = graph_stream(G, args.method)
    count = 0
    with (args.output.open("xb") if args.output else nullcontext(sys.stdout.buffer)) as output:
        for H in stream:
            output.write(nx.to_graph6_bytes(H, header=False))
            count += 1
        output.flush()
    elapsed = time.perf_counter() - start
    if args.stats:
        args.stats.write_text(json.dumps({"method": args.method, "exhausted": True,
            "recorded_outputs": count, "runtime_seconds": elapsed, "statistics": asdict(stats)},
            indent=2, default=str) + "\n")
    print(f"{count} graphs in {elapsed:.6g} s", file=sys.stderr)

if __name__ == "__main__":
    main()
