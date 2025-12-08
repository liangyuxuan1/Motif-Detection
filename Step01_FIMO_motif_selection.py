# Generate CEBPB motifs using FIMO in a 60 kbp window around TSC22D3

# Command:
# fimo --oc fimo_out_H3K27ac --thresh 1e-3 MA0466.3.meme H3K27ac_MM1S_peaks.fa

# MA0466.3.meme: https://jaspar.elixir.no/matrix/MA0466.3/
# H3K27ac_MM1S.bigwig: http://cistrome.org/db/#/

# Reference genome: hg38, https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz

import os
import pandas as pd
import numpy as np

from genomewide_percentile_estimation import estimate_genomewide_percentile, call_enhancers, open_bigwigs, get_specific_chroms

DATA_DIR = "./inputs/fimo"

PERCENTILE = 75.0
SAMPLE_RATE = 0.01
MAX_SAMPLES = 5_000_000
CHUNK_SIZE = 10000
MIN_LEN = 500
TARGET_CHROMS = ["chrX"]
CHR_REGION = "chrX:107670000-107730000" # 60 kbp window around TSC22D3

def select_motifs_from_fimo(fimo_tsv_path: str) -> pd.DataFrame:
    """
    Build a cleaned motif table (local unique loci) from a FIMO output TSV.

    Parameters
    ----------
    fimo_tsv_path : str
        Path to the FIMO 'fimo.tsv' file.

    Returns
    -------
    motifs.tsv : pd.DataFrame
        A DataFrame with one row per unique motif hit, containing:
        ['Chromosome', 'Start', 'End', 'TF', 'strand', 'p-value', 'q-value'].
        Coordinates are converted to absolute 0-based half-open genomic
        intervals [Start, End).
    motifs.bed : a BED file, containing ['Chromosome', 'Start', 'End', 'Name'].
    """

    # Load raw FIMO table
    fimo = pd.read_csv(fimo_tsv_path, sep="\t")

    # Drop entries without sequence_name and ensure string type
    fimo = fimo.dropna(subset=["sequence_name"]).copy()
    fimo["sequence_name"] = fimo["sequence_name"].astype(str)

    # FIMO start/stop are 1-based positions relative to the sequence.
    # Convert to absolute 0-based half-open genomic coordinates [Start, End).
    fimo["start"] = fimo["start"].astype(int) - 1
    fimo["stop"]  = fimo["stop"].astype(int)

    # Prefer motif_alt_id as TF name when available, otherwise use motif_id
    fimo["TF"] = np.where(
        fimo["motif_alt_id"].notna() & (fimo["motif_alt_id"].astype(str) != ""),
        fimo["motif_alt_id"].astype(str),
        fimo["motif_id"].astype(str),
    )

    # Step 1: Sort for deduplication: same coordinate → keep smallest p-value
    fimo_sorted = fimo.sort_values(
        ["sequence_name", "start", "stop", "p-value"],
        ascending=[True, True, True, True],
        kind="mergesort"
    )

    df_lul = (
        fimo_sorted
        .drop_duplicates(subset=["sequence_name", "start", "stop"], keep="first")
        .loc[:, ["sequence_name", "start", "stop", "TF", "strand",
                "score", "p-value", "q-value", "matched_sequence"]]
        .reset_index(drop=True)
    )

    # Step 2: AFTER dedup, sort final list purely by genomic coordinate
    df_lul = df_lul.sort_values(
        ["sequence_name", "start", "stop"],
        ascending=[True, True, True],
        kind="mergesort"
    ).reset_index(drop=True)

    # Step 3: Assign motif IDs in coordinate order
    df_lul["motif_name"] = [f"motif{i}" for i in range(1, len(df_lul) + 1)]

    # Move Name to first column
    df_lul = df_lul[["motif_name"] + [c for c in df_lul.columns if c != "motif_name"]]

    print(f"[INFO] df_lul built: {len(df_lul)} motifs")

    filename = os.path.join(DATA_DIR, "motifs.tsv")
    df_lul.to_csv(filename, sep="\t", index=False)
    print(f"[INFO] motifs saved to {filename}")

    # Save df_lul as BED
    bed_df = df_lul[["sequence_name", "start", "stop", "motif_name"]].copy()

    bed_path = os.path.join(DATA_DIR, "motifs.bed")
    bed_df.to_csv(bed_path, sep="\t", header=False, index=False)

    print(f"[INFO] BED file saved to {bed_path}")

    return df_lul, bed_df

if __name__ == "__main__":
    # Load H3K27ac bigwig
    h3k27ac_bw = os.path.join(DATA_DIR, "H3K27ac_MM1S.bigwig")
    reference_fasta = "./inputs/reference_genomes/hg38.fa"
    motif_meme  = os.path.join(DATA_DIR, "MA0466.3.meme")

    bws = [h3k27ac_bw]

    # output paths
    fimo_out    = os.path.join(DATA_DIR, "fimo_out")
    peaks_bed   = os.path.join(DATA_DIR, "H3K27ac_MM1S_peaks.bed")
    peaks_fasta = os.path.join(DATA_DIR, "H3K27ac_MM1S_peaks.fa")
    motif_bed   = os.path.join(DATA_DIR, "motifs.bed")

    # Open bigwigs
    bws = open_bigwigs(bws)

    # Estimate genome-wide percentile
    # Threshold = 0.059160 using default parameters

    print("Estimating genome-wide percentile...")
    # thr = estimate_genomewide_percentile(
    #     bws, 
    #     percentile=PERCENTILE,
    #     sample_rate=SAMPLE_RATE,
    #     max_samples=MAX_SAMPLES,
    #     chunk_size=CHUNK_SIZE,
    #     )
    
    thr = 0.059160

    # Call enhancers (only in selected chroms)
    enh_chroms = get_specific_chroms(bws[0], TARGET_CHROMS)
    enhancers = call_enhancers(
        bws, 
        threshold=thr,
        out_bed=peaks_bed,
        chrom_list=enh_chroms,
        chunk_size=CHUNK_SIZE,
        min_len=MIN_LEN,
        )

    # Close bigWig files
    for bw in bws:
        bw.close()

    # Parse region string "chrX:107670000-107730000"
    region_chrom, region_coords = CHR_REGION.split(":")
    region_start, region_end = map(int, region_coords.split("-"))

    # Filter enhancers that overlap this region on the same chromosome
    # (keep any enhancer with at least 1 bp overlap with the region)
    selected_enhancers = []
    for chrom, start, end in enhancers:
        if chrom != region_chrom:
            continue
        # half-open intervals [start, end) vs [region_start, region_end)
        if not (end <= region_start or start >= region_end):
            selected_enhancers.append((chrom, start, end))

    print(f"[INFO] Total enhancers on all chroms: {len(enhancers)}")
    print(f"[INFO] Enhancers overlapping {CHR_REGION}: {len(selected_enhancers)}")

    # Optionally, write a BED file only for this region
    base, ext = os.path.splitext(peaks_bed)
    region_bed = f"{base}_region_{region_start}_{region_end}{ext}"

    with open(region_bed, "w") as f:
        for chrom, start, end in selected_enhancers:
            f.write(f"{chrom}\t{start}\t{end}\n")

    print(f"[INFO] Wrote regional enhancers to {region_bed}")        

    # Generate fasta file for FIMO
    os.system(f"bedtools getfasta -fi {reference_fasta} -bed {region_bed} -s -fo {peaks_fasta}")

    # Generate motifs using FIMO    
    os.system(f"fimo --oc {fimo_out} --thresh 1e-3 {motif_meme} {peaks_fasta}")

    # Parse FIMO output and build a cleaned motif table
    df_lul, bed_df = select_motifs_from_fimo(os.path.join(fimo_out, "fimo.tsv"))