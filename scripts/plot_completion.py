"""Generate Figure 2 from the committed performance measurements using matplotlib."""
import csv
import os
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "p2-figure2-mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "results/measurements.csv"
# Order and colors follow the manuscript. Distinct widths, dashes, and
# event markers allow the three nearly coincident starwise curves to be read.
METHODS = [
    ("pairing-native", "Endpoint Pairing", "#777777", "-", "v", 1.1),
    ("equitable", "Equitable Blocks", "#aa4499", "--", "P", 1.2),
    ("equitable-prefix", "Equitable Prefix", "#cc6677", ":", "s", 1.45),
    ("matrix", "TKE–Matrix", "#4477aa", "-", "o", 1.3),
    ("matrix-orbit", "TKE–Orbit", "#228833", "-.", "D", 1.25),
    ("star", "TKE–Star", "#ee7733", "-", "^", 2.4),
    ("star-twin", "TKE–Swap", "#66ccee", (0, (5, 2.5)), "X", 1.7),
    ("selective", "TKE–Adaptive", "#000000", (0, (1, 2.5)), "*", 1.05),
]
# Independent reference values from Table 1, split by each group's limit.
EXPECTED = {600: (389, [143, 74, 164, 262, 278, 295, 295, 295]),
            1800: (37, [8, 4, 16, 26, 26, 27, 27, 27])}


def read_measurements():
    runs = defaultdict(dict)
    csv.field_size_limit(100_000_000)
    with DATA.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if "performance" not in row["panels"].split("|") or row["status"] == "alias":
                continue
            limit = int(float(row["time_limit_seconds"]))
            measurements = runs[limit, row["method"]]
            key = row["instance_id"]
            assert key not in measurements
            assert row["status"] in {"timeout", "complete"}
            assert (row["status"] == "complete") == (row["exhausted"].lower() == "true")
            measurements[key] = float(row["runtime_seconds"]) if row["status"] == "complete" else None
    assert set(runs) == {(limit, method[0]) for limit in EXPECTED for method in METHODS}
    return runs


def main():
    runs = read_measurements()
    plt.rcParams.update({"font.family": "serif", "font.size": 9,
                         "axes.titlesize": 9, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(6.30, 3.45), sharey=True)
    fig.subplots_adjust(left=.118, right=.985, top=.91, bottom=.32, wspace=.20)
    for panel, (limit, (expected_n, counts)) in enumerate(EXPECTED.items()):
        ax = axes[panel]
        inputs = set(runs[limit, METHODS[0][0]])
        n = len(inputs)
        assert n == expected_n
        for index, (method, name, color, style, marker, width) in enumerate(METHODS):
            measurements = runs[limit, method]
            assert set(measurements) == inputs
            events = Counter(t for t in measurements.values() if t is not None)
            times = sorted(events)
            assert times and .001 <= times[0] and times[-1] <= limit
            completed = 0
            percentages = []
            for t in times:
                completed += events[t]
                percentages.append(100 * completed / n)
            assert completed == counts[index]
            ax.step([.001, *times, limit], [0, *percentages, percentages[-1]],
                    where="post", color=color, ls=style, lw=width, solid_capstyle="butt")
            # Select up to four actual events at method-specific positions.
            positions = sorted({min(len(times)-1, int((k + (index+1)/10) * len(times)/4))
                                for k in range(4)})
            ax.plot([times[i] for i in positions], [percentages[i] for i in positions],
                    ls="none", marker=marker, ms=3.8, mec=color, mfc="white", mew=.85, zorder=4)
        ax.set_xscale("log")
        ax.set_xlim(.001, limit)
        ax.set_xticks([.001, .01, .1, 1, 10, 100] + ([1000] if limit == 1800 else []))
        ax.set_ylim(0, 100)
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=".87", lw=.55)
        ax.tick_params(labelsize=8.5)
        ax.set_xlabel("Running time (s)")
        ax.set_title(f"({'ab'[panel]}) {limit:,}-second limit ({n} input graphs)", pad=7)
        print(f"{limit:,} s: {n} inputs, completed counts {counts}")
    axes[0].set_ylabel("Percentage of completed\nenumerations (%)")
    handles = [Line2D([], [], label=name, color=color, ls=style, lw=width, marker=marker,
                      ms=3.8, mfc="white", mew=.85)
               for _, name, color, style, marker, width in METHODS]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.50,.012),
               ncol=4, frameon=False, fontsize=8.7, handlelength=2.3,
               columnspacing=1.25, handletextpad=.45)
    fig.savefig(HERE.parent / "figures" / "general_completion.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
