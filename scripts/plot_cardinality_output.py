"""Build manuscript Figures 4 and 5 from the committed Group H and C measurements."""
import argparse
import csv
import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "p2-figure2-mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
CSV = HERE.parent / "results/measurements.csv"
WIDTH = 160 / 25.4
LIMIT = 1800
# The smaller Matrix circle sits inside the triangle at coincident observations.
STYLE = {
    "pairing-native": ("Endpoint Pairing", "#777777", "v", "-", 7.0),
    "equitable-prefix": ("Equitable Prefix", "#cc6677", "s", ":", 5.6),
    "star": ("TKE–Star", "#ee7733", "^", "-", 4.9),
    "matrix": ("TKE–Matrix", "#4477aa", "o", "-", 2.9),
}
F5_METHODS = ["equitable-prefix", "matrix", "star"]


def completed(row):
    assert row["status"] in ("complete", "timeout")
    result = row["status"] == "complete"
    assert result == (row["exhausted"].lower() == "true")
    return result


def cardinality_figure(rows):
    selected = [r for r in rows if r["group"] == "H" and r["a"] == "2"
                and r["method"] in STYLE and "performance" in r["panels"].split("|")
                and r["profile"] == "False" and r["run_role"] != "dynamics_remeasurement"]
    assert len(selected) == 52 and len({r["instance_id"] for r in selected}) == 13
    fig, (time_ax, count_ax) = plt.subplots(1, 2, figsize=(WIDTH, 3.48), sharex=True)
    fig.subplots_adjust(left=.105, right=.982, top=.894, bottom=.26, wspace=.38)
    for ax in (time_ax, count_ax):
        ax.set(xscale="log", yscale="log", xlim=(1.3, 1.8e6), xlabel="Fiber cardinality")
        ax.set_xticks([10, 1000, 100000])
        ax.grid(axis="y", which="major", color=".89", lw=.5)
        ax.set_axisbelow(True)
    time_ax.set(title="(a) Running time", ylabel="Running time (s)", ylim=(.001, 8500))
    time_ax.axhline(LIMIT, color=".45", ls=":", lw=.85)
    time_ax.text(1.8, 3400, "1,800-s limit", fontsize=8.7)
    count_ax.set(title="(b) Number of output graphs", ylabel="Number of output graphs",
                 ylim=(1.3, 2e6))
    count_ax.plot([1.3, 1.8e6], [1.3, 1.8e6], color=".55", ls="--", lw=.9, zorder=1)
    count_ax.text(5.2e4, 6.4e5, "$y=x$", color=".4", fontsize=9)

    for order, (method, (name, color, marker, linestyle, ms)) in enumerate(STYLE.items()):
        records = sorted((r for r in selected if r["method"] == method), key=lambda r: int(r["nu"]))
        assert [int(r["nu"]) for r in records] == list(range(13))
        sizes = [int(r["exact_fiber_cardinality"]) for r in records]
        outputs = [int(r["recorded_outputs"]) for r in records]
        assert sizes == [2 * 3**nu for nu in range(13)]
        done = [completed(r) for r in records]
        assert all(0 < k <= size and (not ok or k == size)
                   for k, size, ok in zip(outputs, sizes, done))
        assert all(float(r["time_limit_seconds"]) == LIMIT for r in records)
        seconds = [float(r["runtime_seconds"]) if ok else float("nan") for r, ok in zip(records, done)]
        if method in ("pairing-native", "equitable-prefix"):
            nu = 3 if method == "pairing-native" else 8
            assert not done[nu] and outputs[nu] == sizes[nu]
        for ax, values in ((time_ax, seconds), (count_ax, outputs)):
            ax.plot(sizes, values, color=color, ls=linestyle, lw=1.05, gid=method)
            for ok in (True, False):
                indices = [i for i in range(13) if done[i] == ok]
                ax.plot([sizes[i] for i in indices],
                        [LIMIT if ax is time_ax and not ok else values[i] for i in indices],
                        ls="none", marker=marker, ms=ms, mec=color, mew=.9,
                        mfc=color if ok else "none", zorder=(5 if ok else 10) + .1*order,
                        gid=method + ("-complete" if ok else "-timeout"))
    handles = []
    for method in ["pairing-native", "equitable-prefix", "matrix", "star"]:
        name, color, marker, ls, _ = STYLE[method]
        handles.append(Line2D([], [], label=name, color=color, marker=marker, ms=4.8, ls=ls, lw=1.1))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.51,.014), ncol=4,
               fontsize=8.8, frameon=False, columnspacing=1.15, handlelength=1.7)
    return fig


def production_figure(rows):
    panels = [
        ("S4:062", 1458, r"(a) Group H, $a=2$, $\nu=6$, $|\mathcal{F}(G)|=1{,}458$"),
        ("S4:063", 13122, r"(b) Group H, $a=2$, $\nu=8$, $|\mathcal{F}(G)|=13{,}122$"),
        ("final:singleton_overhead:231", 1,
         "(c) Group C, $K_{12}$ minus a perfect matching,\n"
         r"      one leaf per vertex, $|\mathcal{F}(G)|=1$"),
    ]
    fig, axes = plt.subplots(3, 1, figsize=(WIDTH, 4.9), sharex=True)
    fig.subplots_adjust(left=.205, right=.974, bottom=.183, top=.93, hspace=.87)
    for i, (ax, (iid, size, title)) in enumerate(zip(axes, panels)):
        for y, method in enumerate(F5_METHODS):
            if method == "star":
                campaign, role, panel = "I", "benchmark_completion", "performance"
            elif i < 2:
                campaign, role, panel = "II", "dynamics_remeasurement", "dynamics"
            else:
                campaign, role, panel = "historical", "original", "performance"
            r, = (row for row in rows if row["instance_id"] == iid and row["method"] == method
                  and row["profile"] == "False" and row["campaign"] == campaign
                  and row["run_role"] == role and panel in row["panels"].split("|"))
            color = STYLE[method][1]
            assert int(r["exact_fiber_cardinality"]) == int(r["recorded_outputs"]) == size
            assert float(r["time_limit_seconds"]) == LIMIT
            ok = completed(r)
            last = float(r["last_output_seconds"])
            end = float(r["runtime_seconds"] if ok else r["observation_elapsed_seconds"])
            assert 0 < last <= end and ok == (i == 0 or y != 0)
            ax.plot([last, end], [y, y], color=color, ls="-" if ok else "--",
                    lw=1.5, gid=method)
            ax.plot(last, y, ls="none", marker="o", color=color, ms=3.8, gid=method+"-last")
            ax.plot(end, y, ls="none", marker="s" if ok else "x", mfc="none",
                    color=color, ms=6.8, mew=1.15, gid=method+"-end")
        ax.set(xscale="log", xlim=(.001, 2400), ylim=(2.52,-.52))
        ax.set_xticks([10.**k for k in range(-3,4)])
        ax.minorticks_off()
        ax.set_yticks(range(3), [STYLE[method][0] for method in F5_METHODS])
        ax.tick_params(axis="y", length=0, pad=5)
        ax.grid(axis="x", color=".89", lw=.5)
        ax.set_axisbelow(True)
        ax.set_title(title, loc="left", fontsize=9.6, pad=6)
    axes[-1].set_xlabel("Enumeration time (s)")
    handles = [Line2D([], [], label=label, linestyle="none", marker=marker,
                      ms=ms, color=".15", mfc=fill) for label, marker, ms, fill in
               [("Last output","o",4,".15"), ("Normal termination","s",6.8,"none"),
                ("Timeout","x",6.8,"none")]]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.52,.012),
               ncol=3, fontsize=9, frameon=False, handletextpad=.4)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", choices=["4", "5"], help="Generate only this figure.")
    args = parser.parse_args()
    plt.rcParams.update({"font.family":"serif", "mathtext.fontset":"dejavuserif",
                         "font.size":9, "axes.titlesize":10, "pdf.fonttype":42,
                         "axes.spines.top":False, "axes.spines.right":False})
    csv.field_size_limit(100_000_000)
    with CSV.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    for number, builder, name in [("4", cardinality_figure, "cardinality_performance"),
                                  ("5", production_figure, "output_production")]:
        if args.figure and args.figure != number:
            continue
        fig = builder(rows)
        fig.savefig(HERE.parent / "figures" / (name + ".pdf"), metadata={"CreationDate":None})
        plt.close(fig)


if __name__ == "__main__":
    main()
