#!/usr/bin/env python3
"""
Sensitivity analysis for RPMI enhancer threshold parameters.

This script runs `rpmi_enhancer_and_motif_overlap.py` multiple times
with different parameter settings, collects motif–enhancer overlap
results, and evaluates how stable the overlap patterns are across
settings.

Usage
-----
    python enhancer_sensitivity_analysis.py

You can edit the PARAM_GRIDS section to change which parameters and
values are explored.
"""

import os
import itertools
import subprocess
import argparse
import pandas as pd


# ------------- User-configurable section ------------- #

# Path to the main script (this file assumes both are in the same folder)
MAIN_SCRIPT = "Step03_rpmi_enhancer_and_motif_overlap.py"

# Base output directory for sensitivity runs
SENS_BASE_DIR = "./outputs/enhancers_RPMI/sensitivity"

# Parameter grids
PERCENTILES = [70.0, 75.0, 80.0]
MIN_ENH_LENS = [300, 500, 700]
SAMPLE_RATES = [0.005, 0.01]

# Fixed settings you usually use
FIXED_ARGS = {
    "mm1s_dir": "./inputs/fimo",
    "chunk_size": 10000,
    "max_samples": 5_000_000,
    "enh_chroms": "chrX",
}

# ------------- Helper functions ------------- #

def make_run_name(percentile, min_len, sample_rate):
    """Create a short name encoding the parameter combination."""
    return f"p{int(percentile)}_L{min_len}_sr{str(sample_rate).replace('.', 'p')}"


def run_one_config(percentile, min_len, sample_rate, data_group):
    """
    Run the main script once with a specific parameter combination.
    Returns the output directory and the path to motif_enhancer_overlap.tsv.
    """
    run_name = make_run_name(percentile, min_len, sample_rate)
    out_dir = os.path.join(SENS_BASE_DIR, data_group, run_name)
    os.makedirs(out_dir, exist_ok=True)

    cmd = [
        "python",
        MAIN_SCRIPT,
        "--data-group", data_group,
        "--mm1s-dir", FIXED_ARGS["mm1s_dir"],
        "--out-dir", out_dir,
        "--percentile", str(percentile),
        "--min-enh-len", str(min_len),
        "--sample-rate", str(sample_rate),
        "--chunk-size", str(FIXED_ARGS["chunk_size"]),
        "--max-samples", str(FIXED_ARGS["max_samples"]),
        "--enh-chroms", FIXED_ARGS["enh_chroms"],
    ]

    print(f"\n=== Running config {run_name} ===")
    print("Command:", " ".join(cmd))
    subprocess.run(cmd, check=True)

    overlap_path = os.path.join(out_dir, f"motif_enhancer_overlap_{data_group}.tsv")
    if not os.path.exists(overlap_path):
        raise FileNotFoundError(f"Overlap file not found: {overlap_path}")

    return run_name, overlap_path


# ---------------- Argument parsing ---------------- #

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Sensitivity analysis for RPMI H3K27ac enhancers.",
        # 可选：禁止因为 unknown args 直接退出
        add_help=True,
    )

    # basic paths
    parser.add_argument(
        "--data-group",
        default="DMSO",
        help="Group of RPMI H3K27ac bigWig files to use (DMSO, DEX)."
    )

    args, unknown = parser.parse_known_args(argv)
    if unknown:
        print("[warning] Ignoring unknown args:", " ".join(unknown))

    return args


# ------------- Main analysis ------------- #

def main():
    args = parse_args()
    data_group = args.data_group
    os.makedirs(SENS_BASE_DIR, exist_ok=True)

    # 1) Run main script for all parameter combinations
    configs = []
    all_results = []  # list of (run_name, df)

    for p, L, sr in itertools.product(PERCENTILES, MIN_ENH_LENS, SAMPLE_RATES):
        run_name, overlap_path = run_one_config(p, L, sr, data_group)
        df = pd.read_csv(overlap_path, sep="\t")
        df["run_name"] = run_name
        all_results.append(df)
        configs.append({"run_name": run_name, "percentile": p,
                        "min_len": L, "sample_rate": sr})

    configs_df = pd.DataFrame(configs)

    # 2) Concatenate all motif overlap tables
    merged = pd.concat(all_results, ignore_index=True)

    # Keep basic columns
    base_cols = ["motif_id", "chrom", "start", "end",
                 "in_MM1S_enhancer", "in_RPMI_enhancer", "overlap_pattern",
                 "run_name"]

    merged = merged[base_cols]

    # 3) For each motif, compute robustness statistics
    # a) fraction of runs where in_RPMI_enhancer is True
    frac_in_rpmi = (
        merged.groupby("motif_id")["in_RPMI_enhancer"]
        .mean()
        .rename("frac_in_RPMI_enhancer")
    )

    # b) distribution of overlap_pattern for each motif
    pattern_counts = (
        merged.groupby(["motif_id", "overlap_pattern"])["run_name"]
        .nunique()
        .unstack(fill_value=0)
    )

    # most common pattern as consensus
    consensus_pattern = pattern_counts.idxmax(axis=1).rename("consensus_pattern")

    motif_stats = pd.concat([frac_in_rpmi, pattern_counts, consensus_pattern], axis=1)
    motif_stats.reset_index(inplace=True)

    # 4) For each run, compute how many motifs match the consensus pattern
    # merge merged with consensus_pattern
    merged_with_consensus = merged.merge(
        consensus_pattern, on="motif_id", how="left"
    )
    merged_with_consensus["match_consensus"] = (
        merged_with_consensus["overlap_pattern"]
        == merged_with_consensus["consensus_pattern"]
    )

    run_match = (
        merged_with_consensus.groupby("run_name")["match_consensus"]
        .sum()
        .rename("n_motifs_match_consensus")
    )

    run_total = (
        merged_with_consensus.groupby("run_name")["motif_id"]
        .nunique()
        .rename("n_motifs")
    )

    run_score = pd.concat([run_match, run_total], axis=1)
    run_score["frac_match_consensus"] = (
        run_score["n_motifs_match_consensus"] / run_score["n_motifs"]
    )

    # attach parameter settings
    run_summary = configs_df.merge(run_score, on="run_name", how="left")

    # 5) pick the most robust configuration (highest frac_match_consensus)
    best_idx = run_summary["frac_match_consensus"].idxmax()
    best_row = run_summary.loc[best_idx]

    print("\n===== Robustness summary =====")
    print(run_summary.sort_values("frac_match_consensus", ascending=False))

    print("\n>>> Best configuration (by fraction of motifs matching consensus):")
    print(best_row)

    # 6) write outputs
    motif_stats_path = os.path.join(SENS_BASE_DIR, f"motif_robustness_stats_{data_group}.tsv")
    run_summary_path = os.path.join(SENS_BASE_DIR, f"run_robustness_summary_{data_group}.tsv")

    motif_stats.to_csv(motif_stats_path, sep="\t", index=False)
    run_summary.to_csv(run_summary_path, sep="\t", index=False)

    print(f"\nMotif robustness stats written to: {motif_stats_path}")
    print(f"Run robustness summary written to: {run_summary_path}")


if __name__ == "__main__":
    # Example usage:
    # （1） Default DMSO: python Step03_rpmi_enhancer_sensitivity_analysis.py 
    # （2） DEX: python Step03_rpmi_enhancer_sensitivity_analysis.py --data-group DEX 

    main()