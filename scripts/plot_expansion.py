"""Regenerate the Group E expansion figure from ordinary performance measurements."""
import csv
import json
import os
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "p2-figure2-mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "results/measurements.csv"
FAMILIES = [
    ("fixed_kernel", "Subdivisions of $K_4$", 5, 10),
    ("two-pal", "Two palindromic path types", 22, 6),
    ("k4-permutation", "$K_4$ with additional nonpalindromic paths", 5, 6),
]
METHODS = {
    "pairing-native": ("Endpoint Pairing", "#777777", "v"),
    "equitable-prefix": ("Equitable Prefix", "#cc6677", "s"),
    "matrix": ("TKE–Matrix", "#4477aa", "o"),
    "star": ("TKE–Star", "#ee7733", "^"),
}
TIMEOUT = {"pairing-native": "+", "equitable-prefix": "x"}
LIMIT = 600


def read_series():
    series = defaultdict(list)
    inputs = defaultdict(set)
    csv.field_size_limit(100_000_000)
    with DATA.open(newline="") as stream:
        for row in csv.DictReader(stream):
            method = row["method"]
            if (row["group"] != "E" or "performance" not in row["panels"].split("|")
                    or row["profile"].lower() != "false" or method not in METHODS):
                continue
            family = row["family"]
            assert (row["instance_id"], method) not in inputs[family]
            inputs[family].add((row["instance_id"], method))
            assert float(row["time_limit_seconds"]) == LIMIT
            status = row["status"]
            assert status in ("complete", "timeout")
            assert (status == "complete") == (row["exhausted"].lower() == "true")
            leaves = json.loads(row["construction_parameters"])["interior_leaves"]
            assert leaves in (0, 1)
            size = int(row["exact_fiber_cardinality"])
            t = float(row["runtime_seconds"]) if status == "complete" else None
            if t is not None:
                assert 0 < t <= LIMIT and int(row["recorded_outputs"]) == size
            series[family, method, leaves].append((int(row["n"]), t, size))
    assert set(inputs) == {family for family, *_ in FAMILIES}
    for family, _, size, n_inputs in FAMILIES:
        ids = {i for i, _ in inputs[family]}
        assert len(ids) == n_inputs and inputs[family] == {(i, m) for i in ids for m in METHODS}
        for m in METHODS:
            for leaves in (0, 1):
                points = series[family, m, leaves]
                assert len(points) == n_inputs // 2 and all(p[2] == size for p in points)
    return series


# Left and right panels of each family use the same order range.
ORDER_AXES = {
    "fixed_kernel": ((13, 1500), [20, 50, 100, 300, 1000]),
    "two-pal": ((35, 900), [50, 100, 200, 500]),
    "k4-permutation": ((19, 450), [25, 50, 100, 200, 400]),
}


def build_figure(series):
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif",
                         "font.size": 9, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(3, 2, figsize=(160 / 25.4, 7.15), sharex="row", sharey=True)
    fig.subplots_adjust(left=.115, right=.98, bottom=.144, top=.866,
                        hspace=.47, wspace=.16)
    for col, heading in enumerate(["Without additional leaves",
                                   "With one additional leaf per internal vertex"]):
        fig.text(axes[0, col].get_position().x0 + axes[0, col].get_position().width / 2,
                 .973, heading.replace(" per internal", "\nper internal"),
                 ha="center", va="center", fontsize=10)

    for row, (family, name, size, _) in enumerate(FAMILIES):
        fig.text(.547, axes[row, 0].get_position().y1 + .017,
                 name + rf"   ($|\mathcal{{F}}(G)|={size}$)",
                 ha="center", va="bottom", fontsize=10)
        limits, ticks = ORDER_AXES[family]
        for leaves, ax in enumerate(axes[row]):
            ax.set(xscale="log", yscale="log", xlim=limits, ylim=(.002, 1500))
            ax.set_xticks(ticks, labels=[f"{n:,}" for n in ticks])
            ax.xaxis.set_minor_formatter(NullFormatter())
            ax.set_yticks([.01, .1, 1, 10, 100, 1000])
            ax.set_axisbelow(True)
            ax.grid(axis="y", which="major", color=".89", lw=.55)
            ax.axhline(LIMIT, color=".33", ls=":", lw=.85)
            ax.text(.98, .035, f"({'abcdef'[2 * row + leaves]})",
                    ha="right", va="bottom", transform=ax.transAxes, fontsize=10)
            for m, (_, color, marker) in METHODS.items():
                points = sorted(series[family, m, leaves])
                orders = [n for n, _, _ in points]
                # A NaN breaks the solid curve wherever the search timed out.
                times = [float("nan") if t is None else t for _, t, _ in points]
                ax.plot(orders, times, color=color, marker=marker, ls="-", lw=1.15,
                        ms=6 if m == "matrix" else 3.7, mew=.9,
                        mfc="none" if m == "matrix" else color, gid=m)
                stopped = [n for n, t, _ in points if t is None]
                if stopped:
                    ax.plot(stopped, [LIMIT] * len(stopped), ls="none",
                            color=color, marker=TIMEOUT[m], gid=m + "-timeout",
                            ms=7.5 if m == "pairing-native" else 5.8, mew=1.1)
    fig.supylabel("Running time (s)", x=.015, y=.51, fontsize=10)
    fig.supxlabel("Graph order $n$", x=.547, y=.088, fontsize=10)
    handles = [Line2D([], [], color=color, marker=mk, ms=5, lw=1.15,
                      mfc="none" if m == "matrix" else color, label=name)
               for m, (name, color, mk) in METHODS.items()]
    fig.legend(handles=handles, ncol=4, loc="center", bbox_to_anchor=(.5,.062),
               fontsize=9, frameon=False, handlelength=1.6, columnspacing=1.25)
    fig.text(.5, .022, "Dotted line: 600-second limit     +  Endpoint Pairing timeout"
             "     ×  Equitable Prefix timeout", ha="center", fontsize=8.6)
    return fig, axes


if __name__ == "__main__":
    measurements = read_series()
    figure, _ = build_figure(measurements)
    figure.savefig(HERE.parent / "figures" / "structure_expansion.pdf", metadata={"CreationDate": None})
    plt.close(figure)
