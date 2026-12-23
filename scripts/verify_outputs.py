"""Check fiber membership and pairwise nonisomorphism of a graph6 output file."""
import argparse
from pathlib import Path
import networkx as nx
from crfiber import count_fiber, wl_equivalent
from crfiber.__main__ import read_graph
from crfiber.wl_matrix import native_graph6

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("output", type=Path)
    reference = parser.add_mutually_exclusive_group()
    reference.add_argument("--expected", type=int, help="Known exact fiber cardinality")
    reference.add_argument("--count", action="store_true", help="Compute an independent exact cardinality")
    args = parser.parse_args()
    G = read_graph(args.input)
    seen = set()
    with args.output.open("rb") as f:
        for line in f:
            H = nx.from_graph6_bytes(line.strip())
            if nx.number_of_selfloops(H) or not nx.is_connected(H) or not wl_equivalent(G,H):
                raise ValueError(f"Output {len(seen)+1} is not in the connected fiber")
            key = native_graph6(H)
            if key in seen:
                raise ValueError(f"Isomorphic duplicate at output {len(seen)+1}")
            seen.add(key)
    if not seen:
        raise ValueError("No output graphs")
    expected = count_fiber(G) if args.count else args.expected
    if expected is not None and len(seen) != expected:
        raise ValueError(f"Found {len(seen)} outputs; expected {expected}")
    print(f"Verified {len(seen)} pairwise nonisomorphic fiber members.")
    if expected is None:
        print("Exhaustion was not checked; supply --expected or --count to check cardinality.")

if __name__ == "__main__":
    main()
