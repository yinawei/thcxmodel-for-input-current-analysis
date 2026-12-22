#!/usr/bin/env python3
"""Plot percentage AMPA weight change from each synapse's initial value."""

from __future__ import annotations

import csv
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "performance_time_mpl"))

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent

SIMULATION_ROOT = HERE.parents[1] / "Simulations_Code" / "Simulations_Data"
OUTPUT_STEM = HERE /"figures"/"task_related_weight_time"
OUTPUT_CSV = HERE /"figures"/"task_related_weight_time.csv"


#SIMULATION_ROOT = HERE.parents[1] / "Simulations_Code" / "Simulations_Data_STDPOFF"
#OUTPUT_STEM = HERE /"figures"/"task_related_weight_time_STDPOFF"
#OUTPUT_CSV = HERE /"figures"/"task_related_weight_time_STDPOFF.csv"


SEEDS = (2, 3, 4, 5, 6,7,8,9)
TASK_GROUPS = {
    "A→B": (range(49, 54), range(54, 59)),
    "B→C": (range(54, 59), range(59, 64)),
    "C→D": (range(59, 64), range(64, 69)),
    "D→E": (range(64, 69), range(69, 74)),
}


STAGES = (
    (10, 20, "Baseline recall", "#DCEAF3"),
    (20, 30, "Encoding", "#F4E1B9"),
    (30, 40, "Post-encoding recall", "#DCEAF3"),
    (40, 45, "Consolidation", "#E6D5E5"),
    (45, 55, "Post-consolidation recall", "#DCEAF3"),
)
STAGE_LABELS = ("Recall", "Encoding", "Recall", "Consolidation", "Recall")
X_AXIS_SHIFT_S = 1

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 13,
    "axes.labelsize": 13,
    "axes.titlesize": 13,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 12,
    "figure.titlesize": 14,
    "axes.edgecolor": "black",
    "axes.linewidth": 1.2,
    "xtick.color": "black",
    "ytick.color": "black",
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.width": 1.2,
    "ytick.major.width": 1.2,
    "xtick.major.size": 4.0,
    "ytick.major.size": 4.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
})


def load_weight_matrix(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return sample times, postsynaptic indices and weight slots by sample."""
    raw = np.atleast_2d(np.loadtxt(path))
    if raw.shape[1] % 2:
        raise ValueError(f"Expected index/weight column pairs in {path}; got {raw.shape}")
    indices = raw[:, 0::2]
    weights = raw[:, 1::2]
    if not np.all(indices == indices[0][None, :]):
        raise ValueError(f"Postsynaptic index order changes over time in {path}")
    post_index = indices[0].astype(int)
    time_s = np.arange(raw.shape[0], dtype=float)  # output every 50,000 steps = 1 s
    return time_s, post_index, weights


def load_cx_ampa_edges(path: Path) -> list[tuple[int, int]]:
    """Read presynaptic/post synaptic identities in saved weight-column order."""
    edges: list[tuple[int, int]] = []
    post = None
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == "In:":
            post = tuple(map(int, fields[1:4]))
            continue
        if (post and post[0] == 4 and len(fields) >= 8
                and fields[0] == "4" and fields[3] == "AMPA_D3"):
            edges.append((int(fields[1]), post[1]))
    return edges


def collect() -> list[dict[str, float | int | str]]:
    by_seed: dict[int, dict[str, np.ndarray]] = {}
    common_time = None
    for seed in SEEDS:
        run = SIMULATION_ROOT / f"rand{seed}" / "rand_hard1"
        path = run / "out" / "time_G_AMPA0_CX_CX"
        times, post_index, weights = load_weight_matrix(path)
        edges = load_cx_ampa_edges(run / "connection_info2")
        if len(edges) != weights.shape[1]:
            raise ValueError(f"Connection count does not match weight slots for rand{seed}")
        edge_post = np.asarray([post for _, post in edges], dtype=int)
        if not np.array_equal(edge_post, post_index):
            raise ValueError(f"Connectivity order does not match weight slots for rand{seed}")
        if common_time is None:
            common_time = times
        elif not np.array_equal(times, common_time):
            raise ValueError("Seed files have different sampling times")
        pre_index = np.asarray([pre for pre, _ in edges], dtype=int)
        task_edge_mask = np.zeros(weights.shape[1], dtype=bool)
        for transition, (pre_group, post_group) in TASK_GROUPS.items():
            mask = np.isin(pre_index, tuple(pre_group)) & np.isin(post_index, tuple(post_group))
            if int(mask.sum()) != 15:
                raise ValueError(f"Expected 15 trained {transition} edges in rand{seed}; found {mask.sum()}")
            task_edge_mask |= mask
        if int(task_edge_mask.sum()) != 60:
            raise ValueError(f"Expected 60 task-related edges in rand{seed}; found {task_edge_mask.sum()}")
        other_edge_mask = ~task_edge_mask
        by_seed[seed] = {
            "task": ((weights[:, task_edge_mask] / weights[0, task_edge_mask] - 1.0) * 100.0).mean(axis=1),
            "other": ((weights[:, other_edge_mask] / weights[0, other_edge_mask] - 1.0) * 100.0).mean(axis=1),
        }

    assert common_time is not None
    rows = []
    for i, time_s in enumerate(common_time):
        row: dict[str, float | int | str] = {
            "time_s": float(time_s), "task_edges_per_seed": 60,
            "other_edges_per_seed": int(weights.shape[1] - 60), "n_seeds": len(SEEDS),
        }
        for group in ("task", "other"):
            values = np.asarray([by_seed[seed][group][i] for seed in SEEDS])
            row[f"mean_{group}_change_percent"] = float(np.mean(values))
            row[f"sem_{group}_change_percent"] = float(np.std(values, ddof=1) / np.sqrt(len(values)))
            row.update({f"rand{seed}_{group}_change_percent": float(by_seed[seed][group][i])
                        for seed in SEEDS})
        rows.append(row)
    return rows


def save_csv(rows: list[dict[str, float | int | str]]) -> None:
    with OUTPUT_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def load_representative_cx_spikes() -> tuple[np.ndarray, np.ndarray]:
    """Load cortical spike events from rand2 as a representative raster."""
    path = SIMULATION_ROOT / "rand2" / "rand_hard1" / "out" / "spike_time"
    spikes = np.atleast_2d(np.loadtxt(path))
    cortical = spikes[spikes[:, 1] == 4]
    visible = (cortical[:, 0] >= 10_000) & (cortical[:, 0] <= 55_000)
    # spike_time stores milliseconds; display time relative to the 10-s start.
    return cortical[visible, 0] / 1000.0 - 10.0, cortical[visible, 2]


def add_stage_background(axis: plt.Axes) -> None:
    for start, stop, _, color in STAGES:
        if stop > 10:
            axis.axvspan(max(start, 10) - 10,
                         stop - 10 , color=color,
                         alpha=0.28, linewidth=0, zorder=0)


def plot(rows: list[dict[str, float | int | str]]) -> None:
    fig, (raster_ax, ax) = plt.subplots(
        2, 1, sharex=True,
        figsize=(11.6 * 1.04 * 0.83 * 0.83*1.05*1.11, 4.25*0.7),
        gridspec_kw={"height_ratios": [1.0, 1.0], "hspace": 0.3},
    )
    for axis in (raster_ax, ax):
        add_stage_background(axis)

    spike_times, spike_cells = load_representative_cx_spikes()
    #raster_ax.scatter(spike_times, spike_cells, s=0.7, color="#20252B",
    #                  marker=".", linewidths=0, rasterized=True, zorder=2)

    raster_ax.scatter(spike_times, spike_cells,
                          s=0.45, marker="|", linewidths=0.35,
                          color="#20252B", alpha=1.0)
    raster_ax.set_ylim(200, 0)
    raster_ax.set_yticks([0, 50, 100, 150, 200])
    raster_ax.set_ylabel("Neuron #", labelpad=3)
    #raster_ax.text(0.99, 0.93, "Representative raster: rand2",
    #               transform=raster_ax.transAxes, ha="right", va="top",
    #               color="#30343B")
    raster_ax.tick_params(axis="x", labelbottom=False)

    # Plot per-edge mean weight change for task-related and remaining edges.
    times = np.asarray([row["time_s"] for row in rows], dtype=float) - 10 + X_AXIS_SHIFT_S
    visible = times >= 0
    times = times[visible]
    series = (("task", "Task-related", "#DB1F1F"), ("other", "Other", "#287A8A"))
    #series = (("task", "Task-related", "#C87846"),)
    for key, label, color in series:
        means = np.asarray([row[f"mean_{key}_change_percent"] for row in rows], dtype=float)[visible]
        sems = np.asarray([row[f"sem_{key}_change_percent"] for row in rows], dtype=float)[visible]
        ax.fill_between(times, means - sems, means + sems, color=color,
                        alpha=0.15, linewidth=0, zorder=2)
        ax.plot(times, means, color=color, linewidth=1.8,
                markersize=3.2, markerfacecolor=color,
                markeredgecolor="white", markeredgewidth=0.45,
                solid_capstyle="round", solid_joinstyle="round", zorder=3)
        ax.text(times[22], means[22]+10, label, color=color, va="center")

    ax.set_xlim(0, 45.1)
    ax.set_ylim(-5, 70)
    ax.set_xticks(np.arange(0, 46, 5))
    #ax.axhline(0, color="#555555", linewidth=0.8, zorder=1)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Change of \n AMPA (%)")
    transform = mpl.transforms.blended_transform_factory(raster_ax.transData, raster_ax.transAxes)
    for (start, stop, _, _), label in zip(STAGES, STAGE_LABELS):
        if stop > 10:
            visible_start = max(start, 10) - 10 + X_AXIS_SHIFT_S
            visible_stop = stop - 10 + X_AXIS_SHIFT_S
            raster_ax.text((visible_start + visible_stop) / 2, 1.035, label, transform=transform,
                ha="center", va="bottom")
    fig.subplots_adjust(left=0.24, right=0.98, bottom=0.13, top=0.89)
    for ext, kwargs in (("png", {"dpi": 300}), ("svg", {}), ("pdf", {}),
                        ("tiff", {"dpi": 600})):
        fig.savefig(f"{OUTPUT_STEM}.{ext}", bbox_inches="tight", **kwargs)
    plt.close(fig)


def main() -> None:
    rows = collect()
    save_csv(rows)
    plot(rows)
    print(f"Seeds: {', '.join(f'rand{seed}' for seed in SEEDS)}")
    print(f"Samples per seed: {len(rows)}; output interval: 1 s")
    print("Plotted mean per-synapse AMPA weight change from each synapse initial value (%), for task-related and other connections")
    print(f"CSV: {OUTPUT_CSV}")
    print(f"Figures: {OUTPUT_STEM}.[png|svg|pdf|tiff]")


if __name__ == "__main__":
    main()
