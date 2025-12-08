#!/usr/bin/env python3
"""
Call H3K27ac enhancers in RPMI (DMSO or Dex) using a genome-wide percentile
threshold, and compare motif-enhancer overlap between MM.1S and RPMI.

This version exposes key parameters as command-line arguments so that
sensitivity analysis can be performed from another script.

Inputs
------
- --data-group: "DEX"
   ./inputs/bw_data/GD2561.bw, GD2562.bw, GD2563.bw  (RPMI H3K27ac, WT+DEX replicates)
- --data-group: "DMSO" (default)
   ./inputs/bw_data/GD2564.bw, GD2565.bw, GD2566.bw  (RPMI H3K27ac, WT+DMSO replicates)
- ./inputs/fimo/H3K27ac_MM1S_peaks.bed   (MM.1S H3K27ac peaks)
- ./inputs/fimo/motifs.bed               (7 CEBPB motifs)

Outputs (in --out-dir)
-------
- H3K27ac_RPMI_{data_group}_enhancers.bed
- motif_enhancer_overlap_{data_group}.tsv
"""

import os
import argparse
import numpy as np
import pandas as pd

from genomewide_percentile_estimation import estimate_genomewide_percentile, call_enhancers, open_bigwigs, get_specific_chroms

DATA_DIR = "./inputs/bw_data"

# RPMI H3K27ac CUT&RUN bigWig files (WT_DMSO and KO_DMSO replicates)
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


# ---------------- Argument parsing ---------------- #

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Call RPMI H3K27ac enhancers and compute motif overlap.",
        # 可选：禁止因为 unknown args 直接退出
        add_help=True,
    )

    # basic paths
    parser.add_argument(
        "--data-group",
        default="DMSO",
        help="Group of RPMI H3K27ac bigWig files to use (DMSO, DEX)."
    )
    parser.add_argument(
        "--mm1s-dir",
        default="./inputs/fimo",
        help="Directory containing MM1S H3K27ac peaks and motifs."
    )
    parser.add_argument(
        "--out-dir",
        default="./outputs/enhancers_RPMI",
        help="Output directory."
    )

    # key analytic parameters
    parser.add_argument(
        "--percentile",
        type=float,
        default=75.0,
        help="Genome-wide percentile used as enhancer threshold."
    )
    parser.add_argument(
        "--min-enh-len",
        type=int,
        default=500,
        help="Minimum enhancer length in bp."
    )
    parser.add_argument(
        "--chunk-size",
        type=int,
        default=10000,
        help="Chunk size (bp) for streaming through bigWig."
    )
    parser.add_argument(
        "--sample-rate",
        type=float,
        default=0.01,
        help="Fraction of positions sampled per chunk for percentile estimation."
    )
    parser.add_argument(
        "--max-samples",
        type=int,
        default=5_000_000,
        help="Maximum number of sampled positions kept in reservoir."
    )

    # which chromosomes to call enhancers on (threshold still genome-wide)
    parser.add_argument(
        "--enh-chroms",
        default="chrX",
        help=(
            "Comma-separated list of chromosomes on which to CALL enhancers. "
            "Percentile is always computed genome-wide on standard chromosomes."
        ),
    )

    args, unknown = parser.parse_known_args(argv)
    if unknown:
        print("[warning] Ignoring unknown args:", " ".join(unknown))

    return args


# ---------------- Utility functions ---------------- #

def load_bed_with_coords(path, col_names):
    """
    Load a BED-like file and keep only the given columns.

    `col_names` should be a list matching the first N columns of the BED.
    """
    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        comment="#",
        usecols=range(len(col_names)),
        names=col_names,
    )
    return df


def intersect_interval_sets(motifs_df, regions_df,
                            motif_chr_col="chrom",
                            motif_start_col="start",
                            motif_end_col="end",
                            region_chr_col="chrom",
                            region_start_col="start",
                            region_end_col="end"):
    """
    For each motif interval, test whether it overlaps at least one region.

    Returns a boolean numpy array with length equal to motifs_df.
    """
    results = []
    # Build index by chromosome for faster lookup
    reg_by_chr = {}
    for chrom, sub in regions_df.groupby(region_chr_col):
        reg_by_chr[chrom] = sub[[region_start_col, region_end_col]].to_numpy()

    for _, row in motifs_df.iterrows():
        chrom = row[motif_chr_col]
        m_start = int(row[motif_start_col])
        m_end = int(row[motif_end_col])

        overlap_flag = False
        if chrom in reg_by_chr:
            regs = reg_by_chr[chrom]
            # Simple O(N) scan is fine for small numbers of regions
            for r_start, r_end in regs:
                if (m_end > r_start) and (m_start < r_end):
                    overlap_flag = True
                    break
        results.append(overlap_flag)

    return np.array(results, dtype=bool)


# ---------------- Main ---------------- #

def main():
    args = parse_args()

    data_group = args.data_group
    mm1s_dir = args.mm1s_dir
    out_dir = args.out_dir
    os.makedirs(out_dir, exist_ok=True)

    # paths that depend on dirs
    if data_group == "DMSO":
        rpmi_bws = WT_DMSO_BWS
    elif data_group == "DEX":
        rpmi_bws = WT_DEX_BWS
    else:
        raise ValueError(f"Invalid data group: {data_group}")
    
    mm1s_peaks_bed = os.path.join(mm1s_dir, "H3K27ac_MM1S_peaks.bed")
    motif_bed      = os.path.join(mm1s_dir, "motifs.bed")

    rpmi_enhancer_bed = os.path.join(
        out_dir, f"H3K27ac_RPMI_{data_group}_enhancers.bed"
    )
    overlap_tsv = os.path.join(
        out_dir, f"motif_enhancer_overlap_{data_group}.tsv"
    )

    # ---- Step 1: open RPMI bigWigs ----
    print("Opening RPMI bigWig files...")
    rpmi_bws = open_bigwigs(rpmi_bws)

    # ---- Step 2: estimate genome-wide percentile threshold ----
    thr = estimate_genomewide_percentile(
        rpmi_bws,
        percentile=args.percentile,
        sample_rate=args.sample_rate,
        max_samples=args.max_samples,
        chunk_size=args.chunk_size,
    )

    # ---- Step 3: call enhancers in RPMI (only on selected chroms) ----
    # parse enh_chroms string "chrX,chrY" -> ["chrX", "chrY"]
    enh_chroms_requested = [c.strip() for c in args.enh_chroms.split(",") if c.strip()]
    enh_chroms = get_specific_chroms(rpmi_bws[0], enh_chroms_requested)
    if not enh_chroms:
        raise ValueError(f"No requested enhancer chromosomes found in bigWig: {args.enh_chroms}")

    call_enhancers(
        rpmi_bws,
        threshold=thr,
        out_bed=rpmi_enhancer_bed,
        chrom_list=enh_chroms,
        chunk_size=args.chunk_size,
        min_len=args.min_enh_len,
    )

    # Close bigWig files
    for bw in rpmi_bws:
        bw.close()

    # ---- Step 4: load MM.1S peaks, RPMI enhancers, and motifs ----
    print("Loading MM.1S peaks, RPMI enhancers, and motifs...")

    motifs = load_bed_with_coords(
        motif_bed,
        col_names=["chrom", "start", "end", "motif_id"],
    )

    mm1s_peaks = load_bed_with_coords(
        mm1s_peaks_bed,
        col_names=["chrom", "start", "end"],
    )

    rpmi_enhancers = load_bed_with_coords(
        rpmi_enhancer_bed,
        col_names=["chrom", "start", "end"],
    )

    # ---- Step 5: compute motif–enhancer overlap flags ----
    print("Computing motif-enhancer overlap...")

    motifs["in_MM1S_enhancer"] = intersect_interval_sets(
        motifs, mm1s_peaks,
        motif_chr_col="chrom",
        motif_start_col="start",
        motif_end_col="end",
        region_chr_col="chrom",
        region_start_col="start",
        region_end_col="end",
    )

    motifs["in_RPMI_enhancer"] = intersect_interval_sets(
        motifs, rpmi_enhancers,
        motif_chr_col="chrom",
        motif_start_col="start",
        motif_end_col="end",
        region_chr_col="chrom",
        region_start_col="start",
        region_end_col="end",
    )

    def classify(row):
        mm = row["in_MM1S_enhancer"]
        rp = row["in_RPMI_enhancer"]
        if mm and rp:
            return "both"
        elif mm and (not rp):
            return "MM1S_only"
        elif (not mm) and rp:
            return "RPMI_only"
        else:
            return "neither"

    motifs["overlap_pattern"] = motifs.apply(classify, axis=1)

    # ---- Step 6: write summary table ----
    motifs.to_csv(overlap_tsv, sep="\t", index=False)
    print(f"Motif–enhancer overlap table written to: {overlap_tsv}")
    
    # ===== Save parameters for record =====
    parameters = {
        "percentile": args.percentile,
        "min_enhancer_length": args.min_enh_len,
        "sample_rate": args.sample_rate,
        "chunk_size": args.chunk_size,
        "max_samples": args.max_samples,
        "threshold": thr,
    }

    parameters_df = pd.DataFrame([parameters])
    param_path = os.path.join(out_dir, f"parameters_{data_group}.tsv")
    parameters_df.to_csv(param_path, sep="\t", index=False)

    print(f"Parameters saved to {param_path}")
    

if __name__ == "__main__":
    # Example usage:
    # （1） Default DMSO: python Step03_rpmi_enhancer_and_motif_overlap.py 
    # （2） DEX: python Step03_rpmi_enhancer_and_motif_overlap.py --data-group DEX 
    main()