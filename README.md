# Color Refinement on Connected Graphs: Structure and Exact Enumeration of Fibers

This repository accompanies the paper **Color Refinement on Connected Graphs:
Structure and Exact Enumeration of Fibers** by Jianshen Zhu.

The color-refinement fiber of a connected simple graph *G* consists of the
isomorphism classes of connected simple graphs indistinguishable from *G*
by color refinement (1-WL). The algorithms enumerate the fiber by separating
the structures fixed by color refinement from the remaining connections,
represented by a typed kernel. The repository includes the implementations
of the enumeration algorithms, an independent exact counter, benchmark
inputs, saved experimental measurements, and scripts for regenerating the
experimental plots.

## Installation

Python 3.12 or newer, NetworkX, and pynauty are required. Building pynauty
from source may require a C compiler.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

To regenerate the plots, install the additional plotting dependency:

```sh
python -m pip install -e '.[figures]'
```

## Quick start

The inputs and outputs use the graph6 format. The bundled example is
K₃,₃. Its connected color-refinement fiber contains two isomorphism
classes, K₃,₃ and the triangular prism.

```sh
crfiber enumerate examples/cubic6.g6 --method tke-adaptive --output fiber.g6
crfiber count examples/cubic6.g6
python scripts/verify_outputs.py examples/cubic6.g6 fiber.g6 --expected 2
```

Each output line encodes one graph representing an isomorphism class (not
necessarily in canonical vertex order). Without `--output`, graph6 records
are written to standard output. An optional `--stats stats.json` records
algorithm statistics after successful termination. A file left by an
interrupted run is only a partial output; remove or rename it before
restarting with the same filename. The counter uses Burnside's lemma and
partition Möbius inversion without listing the fiber.

The Python API accepts an uncolored, connected, simple NetworkX graph without
vertex or edge attributes.

```python
import networkx as nx
from crfiber import enumerate_fiber, count_fiber

G = nx.Graph(nx.complete_bipartite_graph(3, 3).edges())
for H in enumerate_fiber(G, method="tke-adaptive"):
    print(nx.to_graph6_bytes(H, header=False).decode().strip())
print(count_fiber(G))
```

## Enumeration methods

| Method in the paper | CLI option | Code in `src/crfiber/` |
|---|---|---|
| Endpoint Pairing | `endpoint-pairing` | `wl_fiber.py`, `api.py` |
| Equitable Blocks | `equitable-blocks` | `wl_oracle.py` |
| Equitable Prefix | `equitable-prefix` | `wl_equitable_prefix.py` |
| TKE–Matrix | `tke-matrix` | `wl_matrix.py` |
| TKE–Orbit | `tke-orbit` | `wl_matrix.py` |
| TKE–Star | `tke-star` | `wl_intra.py` |
| TKE–Swap | `tke-swap` | `wl_intra.py` |
| TKE–Adaptive | `tke-adaptive` (default) | `wl_intra.py` |
| Streaming Orbit | `streaming-orbit` | `wl_delay.py` |
| TKE–Delay | `tke-delay` | `wl_delay.py`, `wl_delay_local.py` |
| TKE+Native | `tke-native` | `wl_integrated.py`, `wl_native.py` |

TKE–Adaptive uses the 64/1,024-table cutoffs described in the paper.
TKE+Native uses an available specialized generator for the recognized
regular-kernel case and otherwise falls back to TKE–Adaptive. Set
`WL_FIBER_GENREG` and/or `WL_FIBER_GENG` to the executable paths to enable
those generators explicitly. Set either variable to an empty string to
disable that backend. None of the other internal enumeration methods
requires the standalone external generators.

Enumeration can be expensive even for small graphs. The command-line
interface does not impose a time or memory limit.

## Computational evaluation

The catalog contains 438 instances organized into Groups A–L (424 distinct
fibers). The overall comparison uses 426 inputs, omitting 12 aliases. See
[data/README.md](data/README.md) for the catalog, including instructions for
obtaining the 20 external TUDataset inputs, and
[results/README.md](results/README.md) for the saved measurements.

The completion counts and paired median running-time ratios can be
recomputed directly from the recorded results:

```sh
python scripts/summarize_results.py
```

To reproduce the four experimental figures from the saved measurements:

```sh
python scripts/plot_completion.py
python scripts/plot_expansion.py
python scripts/plot_cardinality_output.py
```

The script outputs are placed in `figures/`, which already contains the
experimental figures used in the manuscript.

To run selected inputs again:

```sh
python scripts/materialize_inputs.py
python scripts/run_benchmark.py --group A --method tke-adaptive --output runs/adaptive-A
```

The portable rerun script uses the public CLI and wall-time limits; it is
not the original Linux experiment supervisor (it does not enforce the
sampled 16 GiB process-group memory threshold or CPU affinity). Exact
reproduction of the reported running times requires a comparable
environment. The recorded measurements use one logical core of an Intel
Core i7-14700 Linux server, a 600-second limit (1,800 seconds for Groups C
and H), a 16 GiB sampled memory threshold, and a separate verification
phase. The saved results are provided rather than requiring users to repeat
the full campaign.

See [External generators](#external-generators) for separate installations
of the external methods.

## External generators

Third-party source code and binaries are not distributed here.

- **geng**: use the `gengL` executable from nauty 2.9.3 (64-vertex limit in
  the experiment). The adapter filters connected graphs of the specified
  order, edge count and degree bounds by their stable color-refinement fiber.
- **SMS**: use the source checkout of [SAT Modulo Symmetries](https://github.com/markirch/sat-modulo-symmetries) at revision
  `0f53aae5aa053287bbf15adeee563fc29ce02bd9`, with its Python encoding
  builder and compiled `smsg` executable. Set `CRFIBER_SMS_SOURCE` to the
  checkout directory. The adapter uses the stable-profile constraints,
  initial partition, and line-buffered subprocess output (`stdbuf`, as on
  Linux).
- **GENREG**: use the standalone executable for connected cubic graphs.
- **GraphCovers**: use the upstream Python source containing `covers.py`
  and its required dependencies. The adapter is for the specific
  six-vertex base used in the paper.
- **Cover Centralizer**: the permutation-pair specialist is included in
  `scripts/cover_centralizer.py` for the same base.

The separate adapters can be invoked after installing the respective
external software. For example:

```sh
python scripts/enumerate_external.py geng examples/cubic6.g6 \
  --executable /path/to/gengL --output geng-fiber.g6
python scripts/enumerate_external.py sms examples/cubic6.g6 \
  --executable /path/to/smsg --output sms-fiber.g6
```

For GraphCovers, pass `--graphcovers-source /path/to/source`; for GENREG,
pass `--executable /path/to/GenReg`. The SMS and standalone generators are
optional; the public package can be used without them.

## Tests

```sh
python -m unittest discover -s tests -v
```

The tests cover singleton and nonsingleton fibers, exact counting,
color-refinement equivalence, and pairwise nonisomorphism. They do not
require external binaries.

## License and citation

The original code is released under the MIT License (see [LICENSE](LICENSE)).
Third-party software and benchmark source datasets retain their own terms.
Please cite the accompanying manuscript when using the code or results; see
[CITATION.cff](CITATION.cff).
