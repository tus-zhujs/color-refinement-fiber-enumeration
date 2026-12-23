"""Write the catalog's graph6 inputs to individual files, including optional TU data."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile
import networkx as nx

ROOT = Path(__file__).resolve().parents[1]

def load_dataset(name, source, expected_hash):
    path = source / (name + ".zip")
    if sha256(path.read_bytes()).hexdigest() != expected_hash:
        raise ValueError(f"{path} does not match the archive hash in the catalog")
    with ZipFile(path) as archive:
        prefix = f"{name}/{name}_"
        with archive.open(prefix + "graph_indicator.txt") as stream:
            indicator = [0] + [int(line) for line in stream]
        with archive.open(prefix + "A.txt") as stream:
            arcs = Counter(tuple(map(int, line.split(b","))) for line in stream)
    graphs = defaultdict(nx.Graph)
    for vertex, index in enumerate(indicator[1:], 1):
        graphs[index].add_node(vertex)
    nonsimple = set()
    for (u, v), count in arcs.items():
        index = indicator[u]
        if indicator[v] != index or arcs[v, u] != count:
            raise ValueError(f"{name} has inconsistent undirected adjacency")
        if u == v or count != 1:
            nonsimple.add(index)
        if u < v:
            graphs[index].add_edge(u, v)
    return {i: nx.convert_node_labels_to_integers(g, ordering="sorted")
            for i, g in graphs.items() if i not in nonsimple and nx.is_connected(g)}

def filename(instance_id):
    return instance_id.replace(":", "__") + ".g6"

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "data/graphs")
    parser.add_argument("--archives", type=Path, help="Directory containing NCI1.zip and PROTEINS.zip")
    parser.add_argument("--include-aliases", action="store_true")
    parser.add_argument("--instance", action="append", help="Exact catalog ID; repeat to select several")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    datasets = {}
    skipped, written, found = [], [], set()
    with (ROOT / "data/instances.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            iid = row["instance_id"]
            if args.instance and iid not in args.instance:
                continue
            found.add(iid)
            if row["alias_of"] and not (args.include_aliases or args.instance):
                continue
            if row["graph6"]:
                code = row["graph6"].encode("ascii") + b"\n"
                G = nx.from_graph6_bytes(code.strip())
            elif args.archives:
                p = json.loads(row["parameters"])
                name = p["dataset"]
                if name not in datasets:
                    datasets[name] = load_dataset(name, args.archives, p["archive_sha256"])
                G = datasets[name][p["graph_index"]]
                code = nx.to_graph6_bytes(G, header=False)
            else:
                skipped.append(iid)
                continue
            if (len(G), G.number_of_edges()) != (int(row["n"]), int(row["m"])):
                raise ValueError(f"Wrong size for {iid}")
            if nx.number_of_selfloops(G) or not nx.is_connected(G):
                raise ValueError(f"Invalid connected simple input {iid}")
            out = args.output / filename(iid)
            if out.exists() and out.read_bytes() != code:
                raise FileExistsError(f"Refusing to replace different graph at {out}")
            out.write_bytes(code)
            written.append((iid, out.name))
    if args.instance and set(args.instance) != found:
        parser.error(f"Unknown IDs: {set(args.instance) - found}")
    with (args.output / "index.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["instance_id", "file"])
        writer.writerows(written)
    print(f"Wrote {len(written)} inputs; skipped {len(skipped)} external inputs without archives.")
    if args.instance and skipped:
        raise SystemExit("Provide --archives for the selected external inputs.")

if __name__ == "__main__":
    main()
