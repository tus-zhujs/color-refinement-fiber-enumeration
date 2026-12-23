"""Run a separately installed graph generator or the specialist cover centralizer."""
import argparse
from contextlib import closing
from pathlib import Path
import tempfile
import time
import networkx as nx
from crfiber.__main__ import read_graph
from crfiber import wl_fiber as wf, wl_native as wn
from external_adapters import native_program, load_graphcovers, published_covers, centralizer_covers
from cover_centralizer import cover

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=["geng", "sms", "genreg", "graphcovers", "cover-centralizer"])
    parser.add_argument("input")
    parser.add_argument("--executable", help="Path to gengL, GenReg or smsg")
    parser.add_argument("--graphcovers-source", type=Path, help="Directory containing upstream covers.py")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    G = read_graph(args.input)
    if args.output.resolve() == Path(args.input).resolve():
        parser.error("Output and input must differ")
    start = time.perf_counter()
    count = 0
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        if args.method == "geng":
            if not args.executable:
                parser.error("--executable is required")
            stream = native_program(G, "geng", args.executable, directory, {"generated":0,"valid_connected":0})
        elif args.method == "sms":
            if not args.executable:
                parser.error("--executable is required")
            from sms_adapter import sms_graphs
            stream = sms_graphs(G, directory, args.executable)
        elif args.method == "genreg":
            if any(d != 3 for _, d in G.degree()):
                parser.error("GENREG comparison requires a connected cubic input")
            if args.executable:
                import os
                os.environ["WL_FIBER_GENREG"] = args.executable
            info = wn.native_info("genreg")
            if info is None or not info.supports(len(G),3):
                parser.error("GENREG is unavailable or does not support this order")
            stream = wn.regular_graphs(info, len(G), 3)
        else:
            if len(G) % 6 or not wf.wl_equivalent(G, cover(len(G)//6)):
                parser.error("Cover methods require the six-vertex base fiber from the paper")
            if args.method == "graphcovers":
                if not args.graphcovers_source:
                    parser.error("--graphcovers-source is required")
                stream = published_covers(load_graphcovers(args.graphcovers_source), len(G)//6, directory)
            else:
                stream = centralizer_covers(len(G)//6)
        with closing(stream), args.output.open("xb") as output:
            for H in stream:
                output.write(nx.to_graph6_bytes(H, header=False))
                count += 1
                if args.method == "sms":
                    output.flush()
    print(f"{count} graphs in {time.perf_counter()-start:.6g} s")

if __name__ == "__main__":
    main()
