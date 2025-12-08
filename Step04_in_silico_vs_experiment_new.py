#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Compare in silico vs experimental H3K27ac LFC at CEBPB motifs.

Pipeline:
- For each data group (DMSO / DEX):
    * Load Multi-U in silico LFC summary (AlphaGenome predictions).
    * Compute experimental RPMI H3K27ac LFC (WT vs KO) at each motif
      for each window size U.
    * Save a long-format TSV table.
- Plot heatmap(s) for a single window size (1152 bp):
    * Rows: motifs (motif1 ... motifN)
    * Columns: in silico / experimental
    * Values: H3K27ac LFC (log2), negative = blue, positive = red
    * Motifs with overlap_pattern == "both" use diverging colormap.
    * Motifs without RPMI enhancer overlap are drawn in a fixed gray color.
    * If both DMSO and DEX are requested, they are shown side-by-side
      sharing a single colorbar.
"""

import os
import math
import argparse
import numpy as np
import pandas as pd
import pyBigWig
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from matplotlib.colors import ListedColormap

# ---------- Matplotlib global style ----------
from utils_plot import set_paper_style, beautify_ax, format_bp_ticks, enforce_endpoint_ticks
set_paper_style()

# ----- Color definitions (keep names consistent with other scripts) -----
color_repressive = "#01847E"   
color_neutral    = "#DEE3E9"   
color_activating = "#D34947"  
color_no_overlap = "#C1C1C1"   # new color for motifs that are not "both". 

# Original 3-color list is still available if needed elsewhere
colors = [color_repressive, color_neutral, color_activating]

# ========= User configuration =========
DATA_DIR = "./inputs/bw_data"

# RPMI H3K27ac CUT&RUN bigWig files (WT and KO, DEX / DMSO groups)
# WT + Dex
WT_DEX_BWS = [os.path.join(DATA_DIR, f) for f in [
    "GD2561.bw",
    "GD2562.bw",
    "GD2563.bw",
]]

# WT + DMSO
WT_DMSO_BWS = [os.path.join(DATA_DIR, f) for f in [
    "GD2564.bw",
    "GD2565.bw",
    "GD2566.bw",
]]

# KO + Dex
KO_DEX_BWS = [os.path.join(DATA_DIR, f) for f in [
    "GD2567.bw",
    "GD2568.bw",
    "GD2569.bw",
]]

# KO + DMSO
KO_DMSO_BWS = [os.path.join(DATA_DIR, f) for f in [
    "GD2570.bw",
    "GD2571.bw",
    "GD2572.bw",
]]

# Multi-U in silico LFC summary (all U in one file)
K = 3000  # using AlphaGenome predictions with K=3000
LFC_SUMMARY_MULTIU = (
    f"./outputs/All_Marks-Prediction-MM.1S-[CHIP_HISTONE]-MultiU-K{K}/LFC_summary.tsv"
)

# Window sizes (bp) corresponding to U=2..6.
U_VALUES = [2, 3, 4, 5, 6]
U_TO_WINDOW_BP = {
    2: 640,   # 5 bins
    3: 894,   # 7 bins
    4: 1152,  # 9 bins
    5: 1408,  # 11 bins
    6: 1664,  # 13 bins
}

TARGET_WINDOW_BP = 1152  # only plot this window size

EFFECT_THR_EXP = 0.10  # experimental LFC threshold for effect calling， 2^0.10 = 7%

# Output directory
OUT_DIR = "./outputs"
os.makedirs(OUT_DIR, exist_ok=True)

# Pseudocount for experimental log2FC stability
PSEUDOCOUNT = 1e-6

# ========= CLI argument parsing =========
def parse_args(argv=None):
    """
    Parse command-line arguments.

    Parameters
    ----------
    argv : list or None
        Optional argument list (for testing). If None, uses sys.argv.

    Returns
    -------
    argparse.Namespace
        Parsed arguments with field 'data_group'.
    """
    parser = argparse.ArgumentParser(
        description="Compare in silico vs experimental H3K27ac LFC at CEBPB motifs.",
        add_help=True,
    )

    parser.add_argument(
        "--data-group",
        default="DMSO",
        help=(
            "Which RPMI H3K27ac bigWig group to use: "
            "'DMSO', 'DEX', or 'BOTH' (DMSO+DEX side-by-side). "
            "This also selects the corresponding motif_enhancer_overlap_{group}.tsv."
        ),
    )

    args, unknown = parser.parse_known_args(argv)
    if unknown:
        print("[warning] Ignoring unknown args:", " ".join(unknown))

    # Normalize to upper-case
    args.data_group = args.data_group.upper()
    if args.data_group not in {"DMSO", "DEX", "BOTH"}:
        raise ValueError(
            f"Unsupported data-group '{args.data_group}'. "
            "Expected 'DMSO', 'DEX', or 'BOTH'."
        )
    return args

# ========= Helper functions =========

def open_bigwig_list(paths):
    """Open a list of bigWig files and return pyBigWig objects."""
    bws = []
    for p in paths:
        if not os.path.exists(p):
            raise FileNotFoundError(f"bigWig not found: {p}")
        bws.append(pyBigWig.open(p))
    return bws


def mean_signal_over_window(bw_obj, chrom, start, end):
    """
    Compute the mean signal of a bigWig file over [start, end).
    Returns 0.0 if the region has no coverage (None/NaN).
    """
    val = bw_obj.stats(chrom, start, end, type="mean")[0]
    if val is None or math.isnan(val):
        return 0.0
    return float(val)


def mean_signal_across_replicates(bw_list, chrom, start, end):
    """
    Compute the mean signal across multiple replicates for a given window.
    """
    vals = [mean_signal_over_window(bw, chrom, start, end) for bw in bw_list]
    return float(np.mean(vals))


def detect_chrom_col(df):
    """
    Detect whether the LFC summary uses 'chromosome' or 'Chromosome'
    and return the column name.
    """
    if "chromosome" in df.columns:
        return "chromosome"
    elif "Chromosome" in df.columns:
        return "Chromosome"
    else:
        raise KeyError("Cannot find 'chromosome' or 'Chromosome' column in LFC_summary.tsv")


# ========= Heatmap plotting =========

def plot_insilico_vs_experimental_heatmap(summary_dict, out_path):
    """
    Draw categorical heatmap of in silico vs experimental H3K27ac LFC.

    Parameters
    ----------
    summary_dict : dict[str, pd.DataFrame]
        Mapping from data_group ("DMSO", "DEX", ...) to summary_df
        (the long-format table created by process_one_group()).
    out_path : str
        Output PDF path.

    Behavior
    --------
    - Only use window size TARGET_WINDOW_BP (e.g. 1152 bp).
    - Rows: motifs (union of all motif_ids across groups, sorted by index).
    - Columns (one panel): ["in silico", DMSO, DEX, ...].
    - Cell color encodes effect category, not continuous LFC:
        * Activating
        * Repressive
        * Neutral
        * Not overlapping enhancer / not evaluated (NO, only in experimental cols)
    - Numeric LFC values (two decimals) are printed inside non-NA cells.
    """

    # 1) Filter each group's dataframe to the target window size
    dfs_u = {}
    for group, df in summary_dict.items():
        df_u = df[df["window_bp"] == TARGET_WINDOW_BP].copy()
        if df_u.empty:
            raise RuntimeError(
                f"No rows found for window_bp == {TARGET_WINDOW_BP} bp in group {group}."
            )
        dfs_u[group] = df_u

    # 2) Build union of motif_ids across all groups, keep numeric ordering
    motif_ids_set = set()
    for df_u in dfs_u.values():
        motif_ids_set.update(df_u["motif_id"].astype(str).tolist())

    motif_ids_sorted = sorted(
        motif_ids_set,
        key=lambda m: int(m.replace("motif", ""))
    )
    n_motifs = len(motif_ids_sorted)
    motif_indices = [int(m.replace("motif", "")) for m in motif_ids_sorted]

    # 3) Prepare global matrices
    groups = list(dfs_u.keys())          # e.g. ["DMSO", "DEX"]
    n_groups = len(groups)
    n_cols = 1 + n_groups                # col0 = in silico, others = experimental groups

    # LFC matrix: (motifs, columns)
    lfc_mat = np.full((n_motifs, n_cols), np.nan, dtype=float)
    # Effect code matrix: 0=NO, 1=repressive, 2=neutral, 3=activating
    eff_mat = np.zeros((n_motifs, n_cols), dtype=int)

    effect_map = {
        "repressive": 1,
        "neutral":    2,
        "activating": 3,
    }

    # ---------- 3a) Fill in col 0: in silico ----------
    # In silico effect does not depend on RPMI enhancer overlap; use effect_insilico only.
    # Build one combined table for in silico (concatenate all groups, drop duplicates).
    insilico_frames = []
    for df_u in dfs_u.values():
        insilico_frames.append(
            df_u[["motif_id", "LFC_insilico", "effect_insilico"]].copy()
        )
    df_ins_all = pd.concat(insilico_frames, axis=0).drop_duplicates(
        subset="motif_id", keep="first"
    )
    df_ins_all = df_ins_all.set_index("motif_id")

    for i, motif_id in enumerate(motif_ids_sorted):
        if motif_id not in df_ins_all.index:
            continue
        row = df_ins_all.loc[motif_id]
        if isinstance(row, pd.DataFrame):
            row = row.iloc[0]

        lfc_ins = float(row["LFC_insilico"])
        eff_str_ins = str(row.get("effect_insilico", "neutral")).lower()

        lfc_mat[i, 0] = lfc_ins
        # Always categorize by in silico effect; NO is never used for col 0.
        eff_mat[i, 0] = effect_map.get(eff_str_ins, 2)

    # ---------- 3b) Fill in experimental columns ----------
    for g_idx, group in enumerate(groups, start=1):
        df_u = dfs_u[group]
        df_u_by_motif = df_u.set_index("motif_id")

        for i, motif_id in enumerate(motif_ids_sorted):
            if motif_id not in df_u_by_motif.index:
                # This motif is not evaluated in this group -> NO
                eff_mat[i, g_idx] = 0
                continue

            row = df_u_by_motif.loc[motif_id]
            if isinstance(row, pd.DataFrame):
                row = row.iloc[0]

            lfc_exp = float(row["LFC_experimental"])
            overlap_pattern = str(row.get("overlap_pattern", ""))

            lfc_mat[i, g_idx] = lfc_exp

            # Only motifs with overlap_pattern == "both" are categorized by effect;
            # all others are treated as "NO".
            if overlap_pattern != "both":
                eff_mat[i, g_idx] = 0
                continue

            # Experimental effect inferred from LFC_experimental using a neutral band
            if lfc_exp >= EFFECT_THR_EXP:
                eff_str_exp = "repressive"
            elif lfc_exp <= -EFFECT_THR_EXP:
                eff_str_exp = "activating"
            else:
                eff_str_exp = "neutral"

            eff_mat[i, g_idx] = effect_map.get(eff_str_exp, 2)

    # ---------- 4) Create figure with fixed column width ----------
    # We want per-column width to be constant; total figure width = columns + legend.
    col_width_in = 0.65       # width per column in inches (adjust as you like)
    legend_width_in = 1.6    # space reserved on the right for the legend
    left_margin_in = 0.6     # left margin in inches
    fig_height = 3.0

    axes_width_in = col_width_in * n_cols
    fig_width = left_margin_in + axes_width_in + legend_width_in

    fig = plt.figure(figsize=(fig_width, fig_height), constrained_layout=True)

    # Axes rectangle in *inches*
    axes_left_in = left_margin_in
    axes_bottom_in = 0.4
    axes_top_in = fig_height - 0.2
    axes_height_in = axes_top_in - axes_bottom_in

    # Convert to figure fraction
    axes_left = axes_left_in / fig_width
    axes_bottom = axes_bottom_in / fig_height
    axes_width = axes_width_in / fig_width
    axes_height = axes_height_in / fig_height

    ax = fig.add_axes([axes_left, axes_bottom, axes_width, axes_height])

    # ---------- 5) Draw categorical heatmap ----------
    categorical_colors = [
        color_no_overlap,   # 0 = NO
        color_repressive,   # 1
        color_neutral,      # 2
        color_activating,   # 3
    ]
    cmap = ListedColormap(categorical_colors)

    im = ax.imshow(
        eff_mat,
        cmap=cmap,
        aspect="auto",
        origin="upper",
        vmin=0,
        vmax=3,
        # zorder=1,
    )

    # Cell borders as minor grid
    ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_motifs, 1), minor=True)
    ax.grid(which="minor", color="lightgray", linestyle="-", linewidth=0.5)
    ax.tick_params(which="minor", bottom=False, left=False)

    # Add numeric LFC labels and white borders
    n_rows, _ = lfc_mat.shape
    for i in range(n_rows):
        for j in range(n_cols):
            code = eff_mat[i, j]
            val = lfc_mat[i, j]

            # crisp cell border
            # ax.add_patch(
            #     plt.Rectangle(
            #         (j - 0.5, i - 0.5),
            #         1.0,
            #         1.0,
            #         facecolor="none",
            #         edgecolor="white",
            #         linewidth=0.2,
            #         zorder=10,
            #     )
            # )

            if np.isnan(val):
                continue
            # For NO cells (code==0) don't show text
            if code == 0:
                continue

            if code in (1, 3):  # darker colors
                txt_color = "white"
            else:
                txt_color = "black"

            ax.text(
                j,
                i,
                f"{val:.2f}",
                ha="center",
                va="center",
                fontsize=6.5,
                color=txt_color,
            )

    # X-axis labels: in silico + group names
    groups = [f"CEBPB KO\n({s})" for s in groups]
    xticklabels = ["In silico\n motif ablation"] + groups
    ax.set_xticks(np.arange(n_cols))
    ax.set_xticklabels(xticklabels, rotation=0)

    # Y-axis: motif indices 1..N
    ax.set_yticks(np.arange(n_motifs))
    ax.set_yticklabels(motif_indices)
    ax.set_ylabel("Motif ID")

    # Thinner gray spines and ticks
    for spine in ax.spines.values():
        spine.set_linewidth(0.5)
        spine.set_color("gray")
    ax.tick_params(axis="both", which="both", length=3, width=0.5, color="gray")

    # ---------- 6) Legend on the right ----------
    legend_handles = [
        Patch(facecolor=color_activating, edgecolor="none", label="Activating"),
        Patch(facecolor=color_neutral,    edgecolor="none", label="Neutral"),
        Patch(facecolor=color_repressive, edgecolor="none", label="Repressive"),
        Patch(facecolor=color_no_overlap, edgecolor="none", label="No overlap"),
    ]
    ax.legend(
        handles=legend_handles,
        loc="upper left",
        bbox_to_anchor=(1.0, 1.0),
        frameon=False,
    )

    fig.tight_layout(rect=[0.02, 0.02, 0.98, 0.98])
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[INFO] Categorical heatmap figure written to: {out_path}")

# ========= Per-group processing =========

def process_one_group(data_group):
    """
    Run the full pipeline for a single data_group ("DMSO" or "DEX"):

    - Load motif–enhancer overlap table.
    - Open corresponding WT/KO bigWigs.
    - Load Multi-U in silico LFC summary (H3K27ac only).
    - Compute experimental LFC for each motif and window size.
    - Save a summary TSV.
    - Return summary_df for further plotting.
    """

    # Motif–enhancer overlap (depends on data_group)
    motif_overlap_tsv = f"./outputs/enhancers_RPMI/motif_enhancer_overlap_{data_group}.tsv"

    # Output TSV
    out_tsv = os.path.join(
        OUT_DIR,
        f"Fig_insilico_vs_experimental_{data_group}.tsv",
    )

    # ----- Load motif–enhancer overlap -----
    overlap_df = pd.read_csv(motif_overlap_tsv, sep="\t")

    required_cols = [
        "chrom", "start", "end", "motif_id",
        "in_MM1S_enhancer", "in_RPMI_enhancer", "overlap_pattern",
    ]
    for col in required_cols:
        if col not in overlap_df.columns:
            raise KeyError(f"Column '{col}' not found in {motif_overlap_tsv}")

    overlap_df["motif_key"] = (
        overlap_df["chrom"].astype(str)
        + ":"
        + overlap_df["start"].astype(str)
        + "-"
        + overlap_df["end"].astype(str)
    )

    # ----- Open bigWigs for chosen data_group -----
    if data_group == "DMSO":
        wt_bws = open_bigwig_list(WT_DMSO_BWS)
        ko_bws = open_bigwig_list(KO_DMSO_BWS)
    else:  # "DEX"
        wt_bws = open_bigwig_list(WT_DEX_BWS)
        ko_bws = open_bigwig_list(KO_DEX_BWS)

    # ----- Load in silico Multi-U LFC summary and keep only H3K27ac -----
    if not os.path.exists(LFC_SUMMARY_MULTIU):
        raise FileNotFoundError(f"Multi-U LFC summary not found: {LFC_SUMMARY_MULTIU}")

    lfc_df = pd.read_csv(LFC_SUMMARY_MULTIU, sep="\t")
    chrom_col = detect_chrom_col(lfc_df)

    if "histone_mark" not in lfc_df.columns:
        raise KeyError("Column 'histone_mark' not found in LFC_summary.tsv")
    if "LFC_bins" not in lfc_df.columns:
        raise KeyError("Column 'LFC_bins' not found in LFC_summary.tsv")
    if "U" not in lfc_df.columns:
        raise KeyError("Column 'U' not found in LFC_summary.tsv for Multi-U analysis")

    lfc_h3k27ac = lfc_df[lfc_df["histone_mark"] == "H3K27ac"].copy()
    if lfc_h3k27ac.empty:
        raise RuntimeError(f"No H3K27ac rows found in {LFC_SUMMARY_MULTIU}")

    lfc_h3k27ac["motif_key"] = (
        lfc_h3k27ac[chrom_col].astype(str)
        + ":"
        + lfc_h3k27ac["motif_start"].astype(str)
        + "-"
        + lfc_h3k27ac["motif_end"].astype(str)
    )

    # Merge with overlap info (this adds motif_id, in_MM1S_enhancer, etc.)
    overlap_cols = [
        "motif_key",
        "motif_id",
        "chrom",
        "start",
        "end",
        "in_MM1S_enhancer",
        "in_RPMI_enhancer",
        "overlap_pattern",
    ]
    merged = pd.merge(
        lfc_h3k27ac,
        overlap_df[overlap_cols],
        on="motif_key",
        how="inner",
    )

    if merged.empty:
        raise RuntimeError(
            f"No motifs matched between overlap table and {LFC_SUMMARY_MULTIU}"
        )

    records = []

    # ----- Compute experimental LFC for each motif and each U -----
    for _, row in merged.iterrows():
        chrom = row["chrom"]
        m_start = int(row["start"])
        m_end = int(row["end"])
        motif_id = row["motif_id"]
        motif_key = row["motif_key"]
        overlap_pattern = row["overlap_pattern"]
        u_val = int(row["U"])

        if u_val not in U_TO_WINDOW_BP:
            # Skip U values that are outside our predefined mapping
            continue

        window_bp = U_TO_WINDOW_BP[u_val]
        half_win = window_bp // 2

        lfc_ins = float(row["LFC_bins"])
        effect_insilico = row.get("effect", "neutral")

        center = (m_start + m_end) // 2
        win_start = max(0, center - half_win)
        win_end = center + half_win

        wt_mean = mean_signal_across_replicates(wt_bws, chrom, win_start, win_end)
        ko_mean = mean_signal_across_replicates(ko_bws, chrom, win_start, win_end)

        lfc_exp = math.log2((ko_mean + PSEUDOCOUNT) / (wt_mean + PSEUDOCOUNT))

        records.append({
            "data_group": data_group,
            "U": u_val,
            "window_bp": window_bp,
            "motif_id": motif_id,
            "motif_key": motif_key,
            "chrom": chrom,
            "start": m_start,
            "end": m_end,
            "in_MM1S_enhancer": bool(row["in_MM1S_enhancer"]),
            "in_RPMI_enhancer": bool(row["in_RPMI_enhancer"]),
            "overlap_pattern": overlap_pattern,
            "LFC_insilico": lfc_ins,
            "WT_mean_signal": wt_mean,
            "KO_mean_signal": ko_mean,
            "LFC_experimental": lfc_exp,
            "effect_insilico": effect_insilico,
        })

    # Close bigWigs
    for bw in wt_bws + ko_bws:
        bw.close()

    summary_df = pd.DataFrame(records)

    # Sort motifs by numeric index and U
    summary_df["motif_index"] = (
        summary_df["motif_id"].astype(str).str.extract(r"(\d+)")[0].astype(int)
    )
    summary_df = (
        summary_df.sort_values(["motif_index", "U"])
                  .reset_index(drop=True)
                  .drop(columns=["motif_index"])
    )

    summary_df.to_csv(out_tsv, sep="\t", index=False)
    print(f"[INFO] Multi-window summary table written to: {out_tsv}")

    return summary_df


# ========= Main workflow =========

def main(argv=None):
    args = parse_args(argv)

    # Decide which data groups to process
    if args.data_group == "BOTH":
        groups = ["DMSO", "DEX"]
    else:
        groups = [args.data_group]

    # Run pipeline for each group and collect summary tables
    summary_dict = {}
    for g in groups:
        print(f"\n[INFO] Processing group: {g}")
        summary_dict[g] = process_one_group(g)

    # Draw heatmap(s)
    groups_suffix = "_".join(groups)
    out_fig = os.path.join(
        OUT_DIR,
        f"Fig_insilico_vs_experimental_{groups_suffix}.pdf",
    )
    plot_insilico_vs_experimental_heatmap(summary_dict, out_fig)


if __name__ == "__main__":
    # Usage examples:
    #   Only DMSO:
    #       python Step04_in_silico_vs_experiment_new.py --data-group DMSO
    #   Only DEX:
    #       python Step04_in_silico_vs_experiment_new.py --data-group DEX
    #   DMSO + DEX side-by-side:
    #       python Step04_in_silico_vs_experiment_new.py --data-group BOTH
    main()