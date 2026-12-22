#!/usr/bin/env python3
"""Plot AMPA weight changes after encoding and consolidation relative to baseline (0 s).

Uses the saved CX→CX AMPA weights and connectivity order from
plot_task_weight_time.py. The heatmap is the per-synapse percentage change from W(0 s), averaged over
rand2–rand9. Columns are postsynaptic neurons; rows are presynaptic positions relative to each postsynaptic neuron's ordered input list (negative = preceding, positive = following).
"""
from __future__ import annotations

import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "performance_time_mpl"))

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from plot_task_weight_time import (
    load_weight_matrix, load_cx_ampa_edges,
)
HERE = Path(__file__).resolve().parent


SIMULATION_ROOT = HERE.parents[1] / "Simulations_Code" / "Simulations_Data"
OUTPUT_STEM = HERE / "figures" / "all_synaptic_weight_change_encoding_vs_consolidation_relative_index"

BASELINE_TIME_S = 0
ENCODING_END_TIME_S = 30
CONSOLIDATION_END_TIME_S = 45
SEEDS = (2, 3, 4, 5, 6,7,8,9)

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

def get_change(simulation_root: Path, seed: int, comparison_time_s: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    run = simulation_root / f"rand{seed}" / "rand_hard1"
    times, post_ids, weights = load_weight_matrix(run / "out" / "time_G_AMPA0_CX_CX")
    edges = load_cx_ampa_edges(run / "connection_info2")
    if len(edges) != weights.shape[1]:
        raise ValueError(f"Connectivity/weight count mismatch for rand{seed}")
    pre_ids = np.asarray([pre for pre, _ in edges], dtype=int)
    if not np.array_equal(np.asarray([post for _, post in edges]), post_ids):
        raise ValueError(f"Connectivity order mismatch for rand{seed}")
    baseline_idx = np.flatnonzero(times == BASELINE_TIME_S)
    if len(baseline_idx) != 1:
        raise ValueError(f"Could not find exact baseline sample at {BASELINE_TIME_S} s")
    baseline = weights[baseline_idx[0]]
    if np.any(baseline == 0):
        raise ValueError(f"Zero baseline weight found for rand{seed}; percent change is undefined")
    comparison_idx = np.flatnonzero(times == comparison_time_s)
    if len(comparison_idx) != 1:
        raise ValueError(
            f"Could not find exact comparison sample at {comparison_time_s} s"
        )
    percent_change = (weights - baseline) / baseline * 100.0
    return pre_ids, post_ids, percent_change[comparison_idx[0]]


def collect_mean_change(simulation_root: Path, comparison_time_s: int) -> tuple[np.ndarray, np.ndarray]:
    changes = []
    reference_edges = None
    for seed in SEEDS:
        pre, post, delta = get_change(simulation_root, seed, comparison_time_s)
        edges = np.column_stack((pre, post))
        if reference_edges is None:
            reference_edges = edges
        elif not np.array_equal(edges, reference_edges):
            raise ValueError(f"Connectivity differs between random seeds in {simulation_root}")
        changes.append(delta)
    assert reference_edges is not None
    return reference_edges, np.mean(changes, axis=0)


def make_matrix(reference_edges: np.ndarray, mean_delta: np.ndarray) -> np.ndarray:
    # Each postsynaptic cell has up to 10 ordered incoming connections.
    # Map these ranks directly onto the reference's relative-index bins -5…+5.
    # The central bin (0) is the postsynaptic cell itself, so it is left blank.
    max_relative = 5
    relative_rows = np.empty(len(reference_edges), dtype=int)
    for post_id in np.unique(reference_edges[:, 1]):
        edge_idx = np.flatnonzero(reference_edges[:, 1] == post_id)
        order = np.argsort(reference_edges[edge_idx, 0], kind="stable")
        rank = np.arange(len(edge_idx))
        relative_rows[edge_idx[order]] = rank - 5
        if len(edge_idx) > 10:
            raise ValueError(f"Postsynaptic cell {post_id} has >10 incoming AMPA_D3 connections")
    matrix = np.full((2 * max_relative + 1, int(reference_edges[:, 1].max()) + 1), np.nan)
    matrix[relative_rows + max_relative, reference_edges[:, 1]] = mean_delta
    return matrix


def main() -> None:
    matrices = []
    comparison_points = (
        ("After encoding", ENCODING_END_TIME_S),
        ("After consolidation", CONSOLIDATION_END_TIME_S),
    )
    reference_edges = None
    for _, comparison_time_s in comparison_points:
        edges, mean_delta = collect_mean_change(SIMULATION_ROOT, comparison_time_s)
        if reference_edges is None:
            reference_edges = edges
        elif not np.array_equal(edges, reference_edges):
            raise ValueError("Connectivity differs between the plotted time points")
        matrices.append(make_matrix(edges, mean_delta))

    fig, axes = plt.subplots(1, 2, figsize=(5.4, 2.8), sharey=True)
    # Reserve space at the right for a shared vertical colorbar.
    fig.subplots_adjust(left=0.10, right=0.86, bottom=0.25, top=0.82, wspace=0.08)
    bound = 80#max(float(np.nanmax(np.abs(matrix))) for matrix in matrices)
    print(bound)
    for ax, matrix, (title, _) in zip(axes, matrices, comparison_points):
        image = ax.imshow(matrix, origin="upper", aspect="auto", interpolation="none",
                          cmap="RdBu_r", vmin=-bound, vmax=bound)
        ax.set_title(title)
        ax.set_xlabel("Post-synaptic neuron #")
        ax.set_ylim(9, 0)
        ax.set_yticks([0, 1, 2, 3, 4, 5, 6, 7, 8, 9])
        ax.set_yticklabels([-5, -4, -3, -2, -1, 1, 2, 3, 4, 5])
        ax.set_xticks(np.arange(0, 200, 50))
    axes[0].set_ylabel("Pre-synaptic neuron \n relative index")
    colorbar_ax = fig.add_axes([0.87, 0.25, 0.01, 0.55])
    cb = fig.colorbar(image, cax=colorbar_ax, orientation="vertical")
    cb.set_ticks([-bound, 0, bound])
    cb.set_ticklabels([f"{-bound:g}", "0", f"{bound:g}"])
    #cb.ax.tick_params(axis="y", labelsize=12, pad=2, labelrotation=0)
    cb.set_label("AMPA change (%)")
    for ext, kwargs in (("png", {"dpi": 300}), ("svg", {}), ("pdf", {}), ("tiff", {"dpi": 600})):
        fig.savefig(f"{OUTPUT_STEM}.{ext}", bbox_inches="tight", **kwargs)
    plt.close(fig)
    print(f"Computed percentage change from baseline W({BASELINE_TIME_S} s) at encoding end ({ENCODING_END_TIME_S} s) and consolidation end ({CONSOLIDATION_END_TIME_S} s), averaged across rand{SEEDS[0]}–rand{SEEDS[-1]}.")
    print(f"Edges per panel: {np.isfinite(matrices[0]).sum()}; output: {OUTPUT_STEM}.[png|svg|pdf|tiff]")


if __name__ == "__main__":
    main()
