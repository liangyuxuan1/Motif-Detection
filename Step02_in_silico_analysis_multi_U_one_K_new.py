# main_in_silico.py

import argparse
import os, re, time
from datetime import datetime
import numpy as np
from matplotlib.ticker import EngFormatter
import pandas as pd
from typing import Tuple, Dict, Any, List
import matplotlib.pyplot as plt
import argparse

from utils_plot import set_paper_style, beautify_ax, format_bp_ticks
set_paper_style()

from alphagenome.data import genome
from alphagenome.models import dna_client, dna_output
from pyfaidx import Fasta

from config_loader import load_experiment_config

ALPHAGENOME_TIME = 0.0  # global variable to record AlphaGenome API call time

def parse_args():
    parser = argparse.ArgumentParser(
        description="AlphaGenome-based in silico motif ablation"
    )
    parser.add_argument(
        "--config",
        type=str,
        required=True,
        help="Path to YAML experiment config (e.g. configs/mm1s_h3k27ac_tsc22d3.yaml)",
    )

    parser.add_argument(
        "--mode",
        type=str,
        default="offline",
        choices=["offline", "online"],
        help="Online mode: use AlphaGenome API to query tracks; offline mode: use pre-computed tracks",
    )

    return parser.parse_args()


def build_df_lul_from_fimo(fimo_tsv_path: str) -> pd.DataFrame:
    """
    Build a cleaned motif table (local unique loci) from a FIMO output TSV.

    Parameters
    ----------
    fimo_tsv_path : str
        Path to the FIMO 'fimo.tsv' file.

    Returns
    -------
    pd.DataFrame
        A DataFrame with one row per unique motif hit, containing:
        ['Chromosome', 'Start', 'End', 'TF', 'strand', 'p-value', 'q-value'].
        Coordinates are converted to absolute 0-based half-open genomic
        intervals [Start, End).
    """

    # Load raw FIMO table
    fimo = pd.read_csv(fimo_tsv_path, sep="\t")

    # Drop entries without sequence_name and ensure string type
    fimo = fimo.dropna(subset=["sequence_name"]).copy()
    fimo["sequence_name"] = fimo["sequence_name"].astype(str)

    def parse_coords(seq_name: str):
        """
        Parse genomic coordinates from FIMO 'sequence_name', supporting strings
        like 'chr7:155808002-155808021' or '0.06515::chr7:155808002-155808021'.
        """
        chrom_part = seq_name.split("::")[-1]
        chrom, coords = chrom_part.split(":")
        s, e = coords.split("-")
        return chrom, int(s), int(e)

    # Extract chromosome and sequence-level start/end
    coords = fimo["sequence_name"].apply(parse_coords)
    fimo[["Chromosome", "SeqStart", "SeqEnd"]] = pd.DataFrame(
        coords.tolist(), index=fimo.index
    )

    # FIMO start/stop are 1-based positions relative to the sequence.
    # Convert to absolute 0-based half-open genomic coordinates [Start, End).
    fimo["Start"] = fimo["SeqStart"] + fimo["start"].astype(int) - 1
    fimo["End"]   = fimo["SeqStart"] + fimo["stop"].astype(int)

    # Prefer motif_alt_id as TF name when available, otherwise use motif_id
    fimo["TF"] = np.where(
        fimo["motif_alt_id"].notna() & (fimo["motif_alt_id"].astype(str) != ""),
        fimo["motif_alt_id"].astype(str),
        fimo["motif_id"].astype(str),
    )

    # Step 1: Sort for deduplication: same coordinate → keep smallest p-value
    fimo_sorted = fimo.sort_values(
        ["Chromosome", "Start", "End", "p-value"],
        ascending=[True, True, True, True],
        kind="mergesort"
    )

    df_lul = (
        fimo_sorted
        .drop_duplicates(subset=["Chromosome", "Start", "End"], keep="first")
        .loc[:, ["Chromosome", "Start", "End", "TF", "strand",
                "score", "p-value", "q-value", "matched_sequence"]]
        .reset_index(drop=True)
    )

    # Step 2: AFTER dedup, sort final list purely by genomic coordinate
    df_lul = df_lul.sort_values(
        ["Chromosome", "Start", "End"],
        ascending=[True, True, True],
        kind="mergesort"
    ).reset_index(drop=True)

    # Step 3: Assign motif IDs in coordinate order
    df_lul["Name"] = [f"motif{i}" for i in range(1, len(df_lul) + 1)]

    # Move Name to first column
    df_lul = df_lul[["Name"] + [c for c in df_lul.columns if c != "Name"]]

    print(f"[INFO] df_lul built: {len(df_lul)} motifs")

    filename = os.path.join(os.path.dirname(fimo_tsv_path), "motifs.tsv")
    df_lul.to_csv(filename, sep="\t", index=False)
    print(f"[INFO] motifs saved to {filename}")

    # Save df_lul as BED
    bed_df = df_lul[["Chromosome", "Start", "End", "Name"]].copy()

    bed_path = os.path.join(os.path.dirname(fimo_tsv_path), "motifs.bed")
    bed_df.to_csv(bed_path, sep="\t", header=False, index=False)

    print(f"[INFO] BED file saved to {bed_path}")

    return df_lul


def smooth_tracks(y: np.ndarray, win_bp: int) -> np.ndarray:
    """
    Moving-average smoothing for multi-track signals.
    y shape: (n_tracks, n_bp)
    win_bp: smoothing window size in base pairs.

    Returns:
        out: smoothed array of same shape as y.
    """
    if win_bp is None or win_bp <= 1:
        return y

    # y: (T, L)
    T, L = y.shape
    k = np.ones(win_bp, dtype=float) / float(win_bp)

    # NaN-safe: treat NaN as zero for numerator; track valid counts
    valid = np.isfinite(y).astype(float)         # (T, L)
    y0 = np.nan_to_num(y, nan=0.0)               # (T, L)

    # Convolve each track independently but vectorized
    # convolve expects 1D per call → use list comprehension
    num = np.vstack([np.convolve(y0[i], k, mode="same") for i in range(T)])
    den = np.vstack([np.convolve(valid[i], k, mode="same") for i in range(T)])

    out = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
    return out


def smooth_moving_average(y: np.ndarray, win_bp: int) -> np.ndarray:
    """
    Fast moving-average smoothing.

    Supports both:
      - 1D array of shape (L,)
      - 2D array of shape (T, L), where T is number of tracks.

    Uses zero padding at the boundaries and returns an array
    with the same shape as the input.
    """
    y = np.asarray(y, dtype=float)

    if win_bp is None or win_bp <= 1:
        return y

    if y.ndim == 1:
        # Promote to 2D for unified implementation
        y2 = y[None, :]
        squeeze_back = True
    elif y.ndim == 2:
        y2 = y
        squeeze_back = False
    else:
        raise ValueError(f"Expected 1D or 2D array, got shape {y.shape}")

    T, L = y2.shape
    w = int(win_bp)

    # Zero padding on both sides along the length axis
    # If you prefer to extend edge values instead, change "constant"
    # to "edge": mode="edge"
    pad = w // 2
    padded = np.pad(
        y2,
        pad_width=((0, 0), (pad, pad)),
        mode="constant",  # or "edge"
        constant_values=0.0,
    )

    # Cumulative sum along the length axis
    cs = np.cumsum(padded, axis=1, dtype=float)

    # Sliding window sums: sum over each window of size w
    window_sums = cs[:, w:] - cs[:, :-w]   # shape (T, L)

    # Convert to average
    out = window_sums / float(w)

    if squeeze_back:
        return out[0]
    return out


# =========================
# Utility functions
# =========================

def splice_delete(seq_ref: str, chrom: str, win_start: int, win_end: int,
                  motif_rel_start: int, motif_slice_end: int, fasta, seq_len: int) -> str:
    """
    Delete the subsequence [motif_rel_start : motif_slice_end) from the window
    and concatenate the left and right flanks. Then append real genomic sequence
    of equal length starting from win_end to preserve the original window size.
    If insufficient bases exist on the right, pull the remaining bases from the
    left side of the window (before win_start). Finally, pad with 'N' as a
    last-resort fallback. Ensures the resulting sequence length is exactly
    seq_len.
    """
    left  = seq_ref[:motif_rel_start]
    right = seq_ref[motif_slice_end:]
    cut_len = motif_slice_end - motif_rel_start

    # First attempt to fill from the right side of the window
    filler = fasta[chrom][win_end: win_end + cut_len].seq.upper()
    need = cut_len - len(filler)
    if need > 0:
        # If still short, fill the remaining bases from the left side (before win_start)
        left_extra_start = max(0, win_start - need)
        extra = fasta[chrom][left_extra_start: win_start].seq.upper()
        filler += extra[-need:]  # take only the required number of bases
        need = cut_len - len(filler)

    if need > 0:
        # Extreme boundary case: pad with 'N'
        filler += "N" * need

    seq_abl = left + right + filler

    # Ensure exact length == seq_len
    if len(seq_abl) < seq_len:
        seq_abl += "N" * (seq_len - len(seq_abl))
    elif len(seq_abl) > seq_len:
        seq_abl = seq_abl[:seq_len]

    return seq_abl


def expand_step(edges, track):
    """
    Expand each bin into two points for step plotting (step='post'), ensuring
    visually sharp boundaries between bins.
    """
    x = np.empty(2 * len(track))
    y = np.empty(2 * len(track))
    x[0::2] = edges[:-1]
    x[1::2] = edges[1:]
    y[0::2] = track
    y[1::2] = track
    return x, y


def _extract_chip_histone(res):
    """
    Extract the chip_histone tensor and its associated TrackData object.
    Ensures that histone values exist and are non-empty.
    """
    td = getattr(res, "chip_histone", None)
    if td is None or getattr(td, "values", None) is None:
        raise ValueError(
            f"res.chip_histone is empty; available fields: {list(res.__dict__.keys())}"
        )
    
    meta = td.metadata
    arr = np.asarray(td.values)
    if arr.size == 0:
        raise ValueError("res.chip_histone.values is empty (size==0)")

    num_tracks = len(meta)
    track_axis = _channel_axis(arr, num_tracks)
    # Set track axis to 0 for convenience
    arr = np.moveaxis(arr, track_axis, 0)

    return arr, meta


def _channel_axis(arr, nchan):
    """
    Identify the axis that corresponds to histone channels, i.e., the dimension
    whose size equals the number of metadata entries (nchan). If not found,
    default to the last axis.
    """
    for ax, s in enumerate(arr.shape):
        if s == nchan:
            return ax
    return arr.ndim - 1  # fallback strategy


def _collapse_one_channel(arr, chan_axis, idx):
    """
    Extract a single channel (e.g., H3K27ac) from a multi-channel tensor.
    If additional non-positional dimensions remain, compute the mean over
    those dimensions. Assumes axis 0 is the positional axis.
    """
    sub = np.take(arr, idx, axis=chan_axis)  # remove the channel axis
    if sub.ndim == 1:
        return sub
    # Assume axis 0 corresponds to genomic positions; mean over all other axes
    return np.nanmean(sub, axis=tuple(range(1, sub.ndim)))


def build_window_sequences(
    chrom: str,
    start: int,
    end: int,
    cfg
) -> Tuple[str, str, int, int, int, int]:
    """
    Build 1Mb reference sequence window around a motif and construct the ablated sequence.

    Returns:
        seq_ref: reference DNA sequence (length = SEQ_LEN)
        seq_abl: ablated DNA sequence with motif removed and filled
        win_start, win_end: genomic coordinates of the 1Mb window
        motif_rel_start, motif_rel_end: motif coordinates relative to window (0-based, [start, end))
    """
    # Load reference sequence from genome
    fasta = Fasta(cfg.alpha_genome.fasta_path)
    SEQ_LEN = cfg.alpha_genome.sequence_length

    # Center the window on the motif midpoint
    mid       = (start + end) // 2
    win_start = max(0, mid - SEQ_LEN // 2)
    win_end   = win_start + SEQ_LEN

    # Reference sequence from genome
    seq_ref = fasta[chrom][win_start:win_end].seq.upper()
    if len(seq_ref) < SEQ_LEN:
        # Pad with Ns at the right end if we hit the chromosome boundary
        seq_ref += "N" * (SEQ_LEN - len(seq_ref))

    # Motif coordinates relative to window
    motif_rel_start = start - win_start
    motif_rel_end   = end - win_start  # exclusive index for Python slicing

    # Construct ablated sequence
    seq_abl = splice_delete(
        seq_ref,
        chrom,
        win_start,
        win_end,
        motif_rel_start,
        motif_rel_end,
        fasta,
        SEQ_LEN,
    )

    return seq_ref, seq_abl, win_start, win_end, motif_rel_start, motif_rel_end

# | 通道             | 意义                                 |
# | ------------    | ---------------------------------- |
# | **H3K27ac**     | enhancer 活跃标记（我们的重点）               |
# | **H3K4me1**     | enhancer 标记（poised/active）         |
# | **H3K4me3**     | promoter 活跃标记                      |
# | **H3K27me3**    | Polycomb repression（抑制）            |
# | **H3K36me3**    | transcription elongation           |
# | **H3K9me3**     | heterochromatin（强抑制）               |
# | **H3K9ac**      | transcription-associated           |

def predict_chip_histone_tracks(
    seq_ref: str,
    seq_abl: str,
    model: dna_client.DnaClient,
    cfg
) -> Tuple[np.ndarray, np.ndarray, Any, int]:
    """
    Run AlphaGenome on reference and ablated sequences and extract ALL CHIP_HISTONE tracks.

    Returns
    -------
    ref_tracks : np.ndarray
        2D array of shape (n_channels, n_bins) with CHIP_HISTONE signal
        for the reference sequence.
    abl_tracks : np.ndarray
        2D array of shape (n_channels, n_bins) with CHIP_HISTONE signal
        for the ablated sequence.
    ref_td : Any
        Track data object for the reference (used for metadata, etc.).
    bin_size : int
        Number of base pairs per bin.
    """
    global ALPHAGENOME_TIME

    # 1) Predict tracks for reference and ablated sequences
    t0 = time.perf_counter()
    res_ref = model.predict_sequence(
        seq_ref,
        ontology_terms    = cfg.alpha_genome.ontology_terms,
        requested_outputs = cfg.alpha_genome.output_types,   # e.g. [dna_output.OutputType.CHIP_HISTONE]
    )
    res_abl = model.predict_sequence(
        seq_abl,
        ontology_terms    = cfg.alpha_genome.ontology_terms,
        requested_outputs = cfg.alpha_genome.output_types,
    )
    ALPHAGENOME_TIME += (time.perf_counter() - t0)

    # 2) Extract CHIP_HISTONE tensor + track data
    ref_tracks, ref_meta = _extract_chip_histone(res_ref)
    abl_tracks, abl_meta = _extract_chip_histone(res_abl) 

    # Ensure channel counts match
    if ref_tracks.shape != abl_tracks.shape:
        raise ValueError(f"Track shape mismatch: ref {ref_tracks.shape}, abl {abl_tracks.shape}")
    if not ref_meta.equals(abl_meta):
        raise ValueError(f"Track metadata mismatch: ref {ref_meta}, abl {abl_meta}")

    # 3) Infer bin size from track data; fall back to sequence-length-based estimate
    SEQ_LEN = cfg.alpha_genome.sequence_length
    bin_size = SEQ_LEN // ref_tracks.shape[1]

    return ref_tracks, abl_tracks, ref_meta, bin_size


def upsample_and_smooth_tracks(
    ref_tracks: np.ndarray,
    abl_tracks: np.ndarray,
    win_start: int,
    win_end: int,
    bin_size: int,
    cfg
):
    """
    Upsample multi-track (n_tracks × n_bins) to
    (n_tracks × n_bp) and smooth each track.
    """
    SHIFT_BP = cfg.ablation.shift_bp
    SMOOTH_WIN_BP = cfg.ablation.smooth_win_bp

    pos_bp = np.arange(win_start, win_end, dtype=int) + SHIFT_BP
    n_tracks, n_bins = ref_tracks.shape

    # ---- Upsample each track individually ----
    ref_bp = np.repeat(ref_tracks, bin_size, axis=1)
    abl_bp = np.repeat(abl_tracks, bin_size, axis=1)

    # Trim to match bp window length
    ref_bp = ref_bp[:, :len(pos_bp)]
    abl_bp = abl_bp[:, :len(pos_bp)]

    # ---- Smooth all tracks ----
    ref_bp_s = smooth_tracks(ref_bp, SMOOTH_WIN_BP)
    abl_bp_s = smooth_tracks(abl_bp, SMOOTH_WIN_BP)

    return pos_bp, ref_bp_s, abl_bp_s


def compute_local_effects_multiU(
    ref_track: np.ndarray,
    abl_track: np.ndarray,
    motif_start: int,
    win_start: int,
    bin_size: int,
    U_values: List[int],
):
    """
    Compute local log2 fold-change (LFC) and mean-difference Δm for multiple
    symmetric window sizes around a motif, using bin-resolved signal tracks.

    For each U in U_values, the window spans:
        HALF_BINS = U
        Window size = 2*U + 1 bins

    Parameters
    ----------
    ref_track : np.ndarray
        Array of shape (T, B), reference predictions (T tracks, B bins).

    abl_track : np.ndarray
        Array of shape (T, B), ablation predictions aligned to ref_track.

    motif_start : int
        Absolute genomic coordinate (bp) of the motif start position.

    win_start : int
        Absolute genomic start (bp) of the 1 Mb context window.

    bin_size : int
        Number of bp represented by one bin (typically 128 bp in AlphaGenome).

    U_values : list of int
        List of window half-widths to compute.  
        Example: [2, 3, 4, 5, 6] → windows [5,7,9,11,13] bins.

    eps : float
        Numerical stability constant for log2 fold-change.

    Returns
    -------
    LFC_dict : dict
        Mapping U → LFC array of shape (T,), log2( (ref)/(abl) ).

    Delta_m_dict : dict
        Mapping U → Δm array of shape (T,),
        where Δm = mean(abl - ref) within the window.

    lo_bin_dict, hi_bin_dict : dict
        Mapping U → (lo_bin, hi_bin) window coordinates.

    Notes
    -----
    - This function enables efficient computation of multiple window sizes
      in one pass, suitable for robustness analysis.
    - All bins are clipped to valid [0, B) boundaries.
    - No randomness inside; fully deterministic.
    """

    # ------------------------------
    # 1. Basic shape / indexing setup
    # ------------------------------
    T, nbins = ref_track.shape

    # Motif-to-bin index
    idx_bin = int((motif_start - win_start) // bin_size)
    idx_bin = max(0, min(idx_bin, nbins - 1))  # clip boundaries

    # Output containers
    LFC_dict = {}
    Delta_m_dict = {}
    lo_bin_dict = {}
    hi_bin_dict = {}

    # ------------------------------
    # 2. Loop over U = 2..6 (or user-specified)
    # ------------------------------
    eps = 1e-6  # numerical stability constant for log2 fold-change
    for U in U_values:
        HALF_BINS = U

        # Window bounds
        lo_bin = max(0, idx_bin - HALF_BINS)
        hi_bin = min(nbins, idx_bin + HALF_BINS + 1)

        # Cache the window
        lo_bin_dict[U] = lo_bin
        hi_bin_dict[U] = hi_bin

        # Number of bins in this window
        n_bins = hi_bin - lo_bin

        # Extract and sum over the window → shape (T,)
        sum_ref = np.nansum(ref_track[:, lo_bin:hi_bin], axis=1)
        sum_abl = np.nansum(abl_track[:, lo_bin:hi_bin], axis=1)

        # ------------------------------
        # LFC(U) = log2( (abl + eps) / (ref + eps) )
        # ------------------------------
        LFC = np.log2((sum_abl + eps) / (sum_ref + eps))
        LFC_dict[U] = LFC

        # ------------------------------
        # Δm(U) = mean(abl - ref) across the window
        # ------------------------------
        if n_bins == 0:
            Delta_m = np.full(T, np.nan)
        else:
            Delta_m = (sum_abl - sum_ref) / float(n_bins)
        Delta_m_dict[U] = Delta_m

        # Optional debugging
        print(
            f"[compute_local_effects_multiU] U={U} (±{HALF_BINS} bins): "
            f"idx={idx_bin}, bins=[{lo_bin},{hi_bin}), window={n_bins} bins"
        )
        print("  LFC:", "  ".join(f"{v:.4f}" for v in LFC))
        print("  Δm :", "  ".join(f"{v:.4f}" for v in Delta_m))

    return LFC_dict, Delta_m_dict, lo_bin_dict, hi_bin_dict

def plot_overlay_around_motif(
    chrom: str,
    tf_label: str,
    pos_bp: np.ndarray,
    ref_bp_s: np.ndarray,
    abl_bp_s: np.ndarray,
    win_start: int,
    win_end: int,
    motif_name: str,
    motif_start: int,
    motif_end: int,
    motif_rel_start: int,
    motif_rel_end: int,
    histone_mark: str,
    motif_effect: str,
    cfg
) -> None:
    """
    Plot smoothed 1bp-resolution profiles for reference and ablated sequences
    in a local window around the motif, and save the figure.
    """
    OUT_DIR = os.path.join(cfg.alpha_genome.output_dir, cfg.experiment_name)
    PLOT_RADIUS = cfg.ablation.plot_radius_bp / 2
    SHIFT_BP = cfg.ablation.shift_bp

    # Define the plotting window: motif ± PLOT_RADIUS
    left_bp = max(win_start, win_start + motif_rel_start - PLOT_RADIUS)
    right_bp = min(win_end, win_start + motif_rel_end + PLOT_RADIUS)
    mask_bp = (pos_bp >= left_bp + SHIFT_BP) & (pos_bp <= right_bp + SHIFT_BP)

    fig, ax = plt.subplots(1, 1, figsize=(3.5, 1.5), constrained_layout=True)

    # Main curves: solid for reference, dashed for ablated
    ax.plot(
        pos_bp[mask_bp],
        ref_bp_s[mask_bp],
        # color="#96B6D8",
        linewidth=1,
        label="Original",
        zorder = 1,
    )
    ax.plot(
        pos_bp[mask_bp],
        abl_bp_s[mask_bp],
        color="#E18E60",
        linewidth=1.2,
        linestyle="--",
        label="Ablated",
        zorder = 2,
    )

    # Highlight motif span
    color_repressive = "#01847E"   
    color_neutral    = "#DEE3E9"   
    color_activating = "#D34947"
    if motif_effect == "repressive":
        color = color_repressive
    elif motif_effect == "neutral": 
        color = color_neutral
    elif motif_effect == "activating":
        color = color_activating
    else:
        raise ValueError(f"Unknown motif effect: {motif_effect}")
    
    label=re.sub(r"motif(\d+)", r"Motif \1", motif_name)
    label = f"{label}, {motif_effect}"
    ax.axvspan(
        motif_start,
        motif_end,
        color=color,      # "#FB6542", 
        # alpha=0.75,
        linewidth=1,
        # label=f"{tf_label} motif",
        label=label,
        zorder = 3,
    )

    # ax.text(
    #     motif_end + 50,
    #     np.nanmin(ref_bp_s[mask_bp]),
    #     re.sub(r"motif(\d+)", r"Motif: \1", motif_name),
    #     ha="left",
    #     va="bottom",
    #     fontsize=10
    # )

    # Optional: fill the difference region between curves
    # delta = abl_bp_s[mask_bp] - ref_bp_s[mask_bp]
    # ax.fill_between(pos_bp[mask_bp], 0, delta, alpha=0.12, linewidth=0)

    # Axes labels and title
    ax.set_ylabel(f"{histone_mark} pred. (a.u.)")
    # ax.set_title(
    #     f"Cut {chrom}:{motif_start}-{motif_end}", fontsize=12, pad=8
    # )

    # Adaptive y-limits with padding
    finite_mask = np.isfinite(ref_bp_s[mask_bp]) | np.isfinite(abl_bp_s[mask_bp])
    if finite_mask.any():
        vals = np.concatenate(
            [
                ref_bp_s[mask_bp][np.isfinite(ref_bp_s[mask_bp])],
                abl_bp_s[mask_bp][np.isfinite(abl_bp_s[mask_bp])],
            ]
        )
        ymin = float(np.nanmin(vals))
        ymax = float(np.nanmax(vals))
        pad = max(1e-6, 0.07 * (ymax - ymin if ymax > ymin else 1.0))
        ax.set_ylim(ymin - pad, ymax + pad)

    # Cosmetic tweaks and genomic x-axis formatting
    beautify_ax(ax)
    format_bp_ticks(ax, chrom, show_xaxis_label=False)

    ax.legend(frameon=False, handlelength=3)

    fig.tight_layout(rect=[0.02, 0.02, 0.98, 0.98])

    os.makedirs(OUT_DIR, exist_ok=True)
    out_png = os.path.join(
        OUT_DIR, f"{motif_name}_{histone_mark}_1bp.pdf"
    )
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[Saved figure] {out_png}")


def save_lfc_ctrls_matrix(lfc_ctrls, histone_marks, out_tsv):
    """
    Save LFC control values as a K x 9 matrix TSV.

    Parameters
    ----------
    lfc_ctrls : list of np.ndarray
        Each element is a 1D array (length = number of histone marks).
    histone_marks : list of str
        Names of histone marks, e.g., ["H3K27ac", "H3K4me1", ...]
    out_tsv : str
        Output TSV file path.
    """
    # Convert to 2D numpy array (K × 9)
    mat = np.vstack(lfc_ctrls)   # shape: (K, 9)

    # Convert to DataFrame with column names = histone marks
    df = pd.DataFrame(mat, columns=histone_marks)

    # Save as TSV
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"[INFO] Saved LFC controls matrix to {out_tsv}")


def compute_null_lfc_controls_multiU(
    seq_ref: str,
    chrom: str,
    win_start: int,
    win_end: int,
    motif_name: str,
    motif_rel_start: int,
    motif_rel_end: int,
    ref_tracks: np.ndarray,
    ref_meta: pd.DataFrame,
    bin_size: int,
    model,
    rng,
    cfg,
    U_values: List[int],
) -> Tuple[
    Dict[int, np.ndarray],
    Dict[int, np.ndarray],
    Dict[int, np.ndarray],
    Dict[int, np.ndarray],
]:
    """
    Sample length-matched control deletions within the 1 Mb window, run
    AlphaGenome predictions, and build null LFC distributions for multiple
    window half-sizes U in a single pass.

    Parameters
    ----------
    seq_ref : str
        Reference 1 Mb DNA sequence.
    chrom : str
        Chromosome name (e.g. "chrX").
    win_start, win_end : int
        Genomic coordinates of the 1 Mb window [win_start, win_end).
    motif_name : str
        Name of the TF motif, e.g. "motif1".
    motif_rel_start, motif_rel_end : int
        Motif coordinates relative to the window, in bp, half-open
        interval [motif_rel_start, motif_rel_end).
    ref_tracks : np.ndarray
        Reference tracks in bin space, shape (T, B) where T is number
        of histone marks / tracks and B is number of bins.
    ref_meta : pd.DataFrame
        Metadata for the reference tracks (e.g., histone_mark names).
    bin_size : int
        Bin size in bp.
    model :
        AlphaGenome DNA client.
    rng :
        NumPy random generator (np.random.Generator) used for control sampling.
    cfg :
        Experiment config object. Must provide:
          - cfg.ablation.num_controls
          - cfg.ablation.max_trails_per_control
          - cfg.ablation.eps
          - cfg.alpha_genome.sequence_length
          - cfg.alpha_genome.fasta_path
          - cfg.alpha_genome.output_dir
          - cfg.alpha_genome.ontology_terms
          - cfg.alpha_genome.output_types
          - cfg.experiment_name
    U_values : Sequence[int]
        List of half-window sizes in bin units (e.g. [2, 3, 4, 5, 6]).
        For each U, we form a window [idx_bin-U, idx_bin+U] in bin space
        and compute a separate null LFC distribution.

    Returns
    -------
    lfc_ctrls_by_U : dict[int, np.ndarray]
        For each U, a matrix of shape (N_ctrl, T) containing control LFC
        values for all histone tracks (T = number of tracks).
    ci_low_by_U : dict[int, np.ndarray]
        For each U, 2.5% percentile across controls, shape (T,).
    ci_high_by_U : dict[int, np.ndarray]
        For each U, 97.5% percentile across controls, shape (T,).
    ci_mean_by_U : dict[int, np.ndarray]
        For each U, mean LFC across controls, shape (T,).

    Notes
    -----
    - The function also writes one TSV per U containing the control LFC
      matrix: rows = controls, columns = histone marks.
    - Output directory convention:
        * If cfg.experiment_name contains "MultiU", we replace "MultiU"
          by f"U{U}" when constructing the per-U directory.
        * Otherwise, we append "-U{U}" to cfg.experiment_name.
    """
    global ALPHAGENOME_TIME

    # ------------ config & helpers ------------
    K_CONTROLS          = cfg.ablation.num_controls
    MAX_TRIALS_PER_CTRL = cfg.ablation.max_trails_per_control
    EPS                 = cfg.ablation.eps
    SEQ_LEN             = cfg.alpha_genome.sequence_length
    OUT_DIR = os.path.join(cfg.alpha_genome.output_dir, cfg.experiment_name)

    # Load reference genome FASTA
    fasta = Fasta(cfg.alpha_genome.fasta_path)

    # Length of the motif in bp (used to length-match controls)
    del_len = motif_rel_end - motif_rel_start

    # Helper: interval overlap in [l, r) half-open convention
    def _overlap(a_l: int, a_r: int, b_l: int, b_r: int) -> bool:
        """Return True if two half-open intervals [a_l, a_r) and [b_l, b_r) overlap."""
        return not (a_r <= b_l or b_r <= a_l)

    # Prepare per-U container: for each U we keep a list of LFC vectors (one per control)
    U_values = list(U_values)
    lfc_ctrls_lists: Dict[int, List[np.ndarray]] = {U: [] for U in U_values}

    picked_positions: List[Tuple[int, int]] = []
    T, L = ref_tracks.shape

    trials = 0
    while (
        min(len(lst) for lst in lfc_ctrls_lists.values()) < K_CONTROLS
        and trials < K_CONTROLS * MAX_TRIALS_PER_CTRL
    ):
        trials += 1

        # Sample a random start position for a length-matched control segment.
        c_left_rel = int(rng.integers(low=0, high=SEQ_LEN - del_len + 1))
        c_right_rel = c_left_rel + del_len

        # Skip segments that overlap the true motif.
        if _overlap(c_left_rel, c_right_rel, motif_rel_start, motif_rel_end):
            continue

        picked_positions.append((c_left_rel, c_right_rel))

        # Construct control ablated sequence in the same way as the motif deletion.
        seq_abl_ctrl = splice_delete(
            seq_ref,
            chrom,
            win_start,
            win_end,
            c_left_rel,
            c_right_rel,
            fasta,
            SEQ_LEN,
        )

        # Predict AlphaGenome output for control ablation.
        t0 = time.perf_counter()
        res_abl_ctrl = model.predict_sequence(
            seq_abl_ctrl,
            ontology_terms    = cfg.alpha_genome.ontology_terms,
            requested_outputs = cfg.alpha_genome.output_types,
        )
        ALPHAGENOME_TIME += (time.perf_counter() - t0)

        abl_ctrl_tracks, abl_ctrl_meta = _extract_chip_histone(res_abl_ctrl)        

        # Sanity checks on shapes/metadata
        if abl_ctrl_tracks.shape != ref_tracks.shape:
            raise ValueError(
                f"Control ablation track shape {abl_ctrl_tracks.shape} "
                f"does not match reference track shape {ref_tracks.shape}"
            )
        if not abl_ctrl_meta.equals(ref_meta):
            raise ValueError(
                f"Track metadata mismatch between ref and control ablation.\n"
                f"ref_meta:\n{ref_meta}\n\nabl_meta:\n{abl_ctrl_meta}"
            )

        # Anchor the local window at the control deletion left boundary (bin space).
        idx_bin_ctrl = int(c_left_rel // bin_size)
        idx_bin_ctrl = max(0, min(idx_bin_ctrl, L - 1))  # boundary protection

        # For each U, compute a separate LFC vector
        for U in U_values:
            half_bins = int(U)
            lo_bin_ctrl = max(0, idx_bin_ctrl - half_bins)
            hi_bin_ctrl = min(L, idx_bin_ctrl + half_bins + 1)

            # Sum in the local window for each track
            sum_ref_bins_ctrl = np.nansum(ref_tracks[:, lo_bin_ctrl:hi_bin_ctrl], axis=1)
            sum_abl_bins_ctrl = np.nansum(abl_ctrl_tracks[:, lo_bin_ctrl:hi_bin_ctrl], axis=1)

            # LFC for this control and this U: shape (T,)
            LFC_ctrl = np.log2((EPS + sum_abl_bins_ctrl) / (EPS + sum_ref_bins_ctrl))

            lfc_ctrls_lists[U].append(LFC_ctrl)

    # ---------- convert lists to arrays & compute summary stats ----------
    lfc_ctrls_by_U: Dict[int, np.ndarray] = {}
    ci_low_by_U: Dict[int, np.ndarray] = {}
    ci_high_by_U: Dict[int, np.ndarray] = {}
    ci_mean_by_U: Dict[int, np.ndarray] = {}

    histone_marks = abl_ctrl_meta["histone_mark"].tolist()

    for U in U_values:
        arr = np.asarray(lfc_ctrls_lists[U], dtype=float)  # shape (N_ctrl, T)
        lfc_ctrls_by_U[U] = arr

        if arr.size > 0:
            ci_low_by_U[U]  = np.nanpercentile(arr,  2.5, axis=0)  # (T,)
            ci_high_by_U[U] = np.nanpercentile(arr, 97.5, axis=0)  # (T,)
            ci_mean_by_U[U] = np.nanmean(arr, axis=0)              # (T,)
        else:
            nchan = ref_tracks.shape[0]
            ci_low_by_U[U] = np.full(nchan, np.nan)
            ci_high_by_U[U] = np.full(nchan, np.nan)
            ci_mean_by_U[U] = np.full(nchan, np.nan)

        # ---------- save per-U control LFC matrix ----------
        out_dir_U = os.path.join(OUT_DIR, f"U{U}")
        os.makedirs(out_dir_U, exist_ok=True)

        out_path = os.path.join(out_dir_U, f"{motif_name}_LFC_ctrls.tsv")
        save_lfc_ctrls_matrix(arr, histone_marks, out_path)

    return lfc_ctrls_by_U, ci_low_by_U, ci_high_by_U, ci_mean_by_U


def compute_null_lfc_controls_multiU_offline(
    motif_name: str,
    ref_tracks: np.ndarray,
    ref_meta: pd.DataFrame,
    cfg,
    U_values: List[int],
) -> Tuple[
    Dict[int, np.ndarray],
    Dict[int, np.ndarray],
    Dict[int, np.ndarray],
    Dict[int, np.ndarray],
]:
    """
    Offline version of compute_null_lfc_controls_multiU.

    Instead of re-running AlphaGenome and re-sampling controls, this function:
      - loads per-U control LFC matrices from previously saved TSV files,
      - reconstructs the null distributions,
      - recomputes CI (2.5%, 97.5%) and mean for each histone mark.

    Expected existing files (created by the online version):
      OUT_DIR = cfg.alpha_genome.output_dir / cfg.experiment_name
      For each U in U_values:
        OUT_DIR/U{U}/{motif_name}_LFC_ctrls.tsv

    Each TSV should have shape (N_ctrl, T), columns = histone marks
    (same order as ref_meta["histone_mark"]).

    Parameters
    ----------
    motif_name : str
        Motif name, e.g. "motif1".
    ref_tracks : np.ndarray
        Reference tracks in bin space, shape (T, B).
        Only used to determine T (number of tracks) if needed.
    ref_meta : pd.DataFrame
        Metadata for the reference tracks (must contain 'histone_mark').
    cfg :
        Experiment config object. Must provide:
          - cfg.alpha_genome.output_dir
          - cfg.experiment_name
    U_values : list[int]
        List of half-window sizes (bin units), e.g. [2, 3, 4, 5, 6].

    Returns
    -------
    lfc_ctrls_by_U : dict[int, np.ndarray]
        For each U, matrix of shape (N_ctrl, T) with control LFC values.
    ci_low_by_U : dict[int, np.ndarray]
        For each U, 2.5% percentile across controls, shape (T,).
    ci_high_by_U : dict[int, np.ndarray]
        For each U, 97.5% percentile across controls, shape (T,).
    ci_mean_by_U : dict[int, np.ndarray]
        For each U, mean LFC across controls, shape (T,).
    """

    # ---------- locate base output dir (same as online version) ----------
    OUT_DIR = os.path.join(cfg.alpha_genome.output_dir, cfg.experiment_name)
    U_values = list(U_values)

    # Number of tracks / histone marks
    nchan = ref_tracks.shape[0]
    if "histone_mark" not in ref_meta.columns:
        raise KeyError("ref_meta must contain a 'histone_mark' column.")
    histone_marks = ref_meta["histone_mark"].tolist()

    # ---------- containers for outputs ----------
    lfc_ctrls_by_U: Dict[int, np.ndarray] = {}
    ci_low_by_U: Dict[int, np.ndarray] = {}
    ci_high_by_U: Dict[int, np.ndarray] = {}
    ci_mean_by_U: Dict[int, np.ndarray] = {}

    # ---------- per-U: load TSV and recompute CI ----------
    for U in U_values:
        in_dir_U = os.path.join(OUT_DIR, f"U{U}")
        in_path = os.path.join(in_dir_U, f"{motif_name}_LFC_ctrls.tsv")

        if not os.path.exists(in_path):
            print(f"[WARN] Missing null LFC TSV for motif={motif_name}, U={U}: {in_path}")
            # Fill with empty / NaN arrays to keep dict keys consistent
            arr = np.empty((0, nchan), dtype=float)
            lfc_ctrls_by_U[U] = arr
            ci_low_by_U[U] = np.full(nchan, np.nan)
            ci_high_by_U[U] = np.full(nchan, np.nan)
            ci_mean_by_U[U] = np.full(nchan, np.nan)
            continue

        # Load matrix, columns = histone marks
        df_ctrl = pd.read_csv(in_path, sep="\t")

        # Ensure columns align with ref_meta["histone_mark"]
        cols = df_ctrl.columns.tolist()
        if cols != histone_marks:
            # Try to reorder to match histone_marks
            missing = [h for h in histone_marks if h not in cols]
            if missing:
                raise ValueError(
                    f"Columns in {in_path} do not match ref_meta histone marks.\n"
                    f"Missing marks: {missing}\n"
                    f"File columns: {cols}"
                )
            df_ctrl = df_ctrl[histone_marks]

        # 这里取负是因为这里的LFC是log2(abl/ref)，但之前跑实验的时候定义的是log2(ref/abl)
        # 如果重新跑实验，这里就不需要取负了
        arr = df_ctrl.to_numpy(dtype=float)  # shape (N_ctrl, T)
        lfc_ctrls_by_U[U] = arr

        if arr.size > 0:
            ci_low_by_U[U] = np.nanpercentile(arr, 2.5, axis=0)
            ci_high_by_U[U] = np.nanpercentile(arr, 97.5, axis=0)
            ci_mean_by_U[U] = np.nanmean(arr, axis=0)
        else:
            ci_low_by_U[U] = np.full(nchan, np.nan)
            ci_high_by_U[U] = np.full(nchan, np.nan)
            ci_mean_by_U[U] = np.full(nchan, np.nan)

    return lfc_ctrls_by_U, ci_low_by_U, ci_high_by_U, ci_mean_by_U


def load_offline_pred_tracks(motif_name, base_dir):
    """
    Load previously saved AlphaGenome meta + predicted tracks (128bp resolution)
    for one motif.

    Parameters
    ----------
    motif_name : str
        e.g., "motif1", "motif2", ...
    base_dir : str
        The folder where *_meta.tsv and *_pred_tracks_128bp.npz are stored.

    Returns
    -------
    ref_meta : pd.DataFrame
        Metadata table originally saved as {motif_name}_meta.tsv
    ref_tracks : np.ndarray
        Shape (T, L/128), float32. Predicted track for original sequence.
    abl_tracks : np.ndarray
        Shape (T, L/128), float32. Predicted track for ablated sequence.
    """

    # ----------------------------
    # 1) Load meta information
    # ----------------------------
    meta_path = os.path.join(base_dir, f"{motif_name}_meta.tsv")
    if not os.path.exists(meta_path):
        raise FileNotFoundError(f"[ERROR] Cannot find meta TSV: {meta_path}")

    ref_meta = pd.read_csv(meta_path, sep="\t")


    # ----------------------------
    # 2) Load predicted tracks
    # ----------------------------
    npz_path = os.path.join(base_dir, f"{motif_name}_pred_tracks_128bp.npz")
    if not os.path.exists(npz_path):
        raise FileNotFoundError(f"[ERROR] Cannot find NPZ track file: {npz_path}")

    data = np.load(npz_path)
    ref_tracks = data["ref"]    # shape (T, L/128)
    abl_tracks = data["abl"]    # shape (T, L/128)


    # ----------------------------
    # 3) Return reconstructed objects
    # ----------------------------
    bin_size = 128
    return ref_tracks, abl_tracks, ref_meta, bin_size


def run_in_silico_ablation_multiU(cfg, run_online=False) -> pd.DataFrame:
    """
    Main entry point: iterate over candidate motifs, run in-silico ablation
    at multiple window sizes (U values), compute local LFC / Δ, run null
    controls, and save a per-motif summary table.

    Args
    ----
    cfg : experiment config object

    Returns
    -------
    df_lfc : pd.DataFrame
        Long-format summary with one row per (motif, histone_mark, U).
    """
    # Root output directory for this experiment (now MultiU-style name).
    OUT_DIR = os.path.join(cfg.alpha_genome.output_dir, cfg.experiment_name)
    os.makedirs(OUT_DIR, exist_ok=True)

    # AlphaGenome DNA client
    model = dna_client.create(cfg.alpha_genome.api_key)

    # Random generator (used inside null-control function as well)
    seed = cfg.ablation.random_seed
    rng = np.random.default_rng(seed)

    # All U values (half-bin radii) we want to analyze in one pass
    U_values: List[int] = [2, 3, 4, 5, 6]

    # 1) Load motif table from FIMO output (local unique loci)
    df_lul = pd.read_csv(cfg.motif_scan.motifs_tsv, sep="\t")
    print(df_lul)

    lfc_rows: List[Dict[str, Any]] = []

    # 2) Iterate over each motif
    for _, rowp in df_lul.iterrows():
        chrom       = str(rowp["sequence_name"])
        motif_start = int(rowp["start"])
        motif_end   = int(rowp["stop"])
        motif_name  = str(rowp["motif_name"])
        tf_label    = str(rowp["TF"])

        # --- Step 1: build reference / ablated sequences and window coords ---
        (
            seq_ref,
            seq_abl,
            win_start,
            win_end,
            motif_rel_start,
            motif_rel_end,
        ) = build_window_sequences(chrom, motif_start, motif_end, cfg)

        if run_online:
            # --- Online Step 2: AlphaGenome predictions for ref vs ablated (bin space) ---
            (
                ref_tracks,   # shape (T, B)
                abl_tracks,   # shape (T, B)
                ref_meta,
                bin_size,
            ) = predict_chip_histone_tracks(seq_ref, seq_abl, model, cfg)
        else:
            # --- Offline Step 2: Load previously saved tracks ---
            ref_tracks, abl_tracks, ref_meta, bin_size = load_offline_pred_tracks(motif_name, OUT_DIR)

        # --- Step 3: upsample to 1bp + smoothing (for overlay plotting only) ---
        pos_bp, ref_bp_s, abl_bp_s = upsample_and_smooth_tracks(
            ref_tracks, abl_tracks, win_start, win_end, bin_size, cfg
        )

        # --- Step 4: local LFC/Δ for all U in one shot (bin space) ---
        LFC_dict, Delta_m_dict, lo_dict, hi_dict = compute_local_effects_multiU(
            ref_track=ref_tracks,
            abl_track=abl_tracks,
            motif_start=motif_start,
            win_start=win_start,
            bin_size=bin_size,
            U_values=U_values,
        )

        # --- Step 5: null controls for all U in one shot ---
        if run_online:
            lfc_ctrls_by_U, ci_low_by_U, ci_high_by_U, ci_mean_by_U = compute_null_lfc_controls_multiU(
                seq_ref=seq_ref,
                chrom=chrom,
                win_start=win_start,
                win_end=win_end,
                motif_name=motif_name,
                motif_rel_start=motif_rel_start,
                motif_rel_end=motif_rel_end,
                ref_tracks=ref_tracks,
                ref_meta=ref_meta,
                bin_size=bin_size,
                model=model,
                rng=rng,
                cfg=cfg,
                U_values=U_values,
            )
        else:
            # --- Offline Step 5: load previously saved LFC CI values ---
            lfc_ctrls_by_U, ci_low_by_U, ci_high_by_U, ci_mean_by_U = compute_null_lfc_controls_multiU_offline(
                motif_name=motif_name,
                ref_tracks=ref_tracks,
                ref_meta=ref_meta,
                cfg=cfg,
                U_values=U_values,
            )        

        # --- Step 6: assemble summary rows for each U and each track ---
        T = len(ref_meta)

        for U in U_values:
            # Local LFC / Δ for this window size
            LFC_bins = LFC_dict[U]        # shape (T,)
            Delta_m  = Delta_m_dict[U]    # shape (T,)
            lo_bin   = lo_dict[U]
            hi_bin   = hi_dict[U]

            # Null distribution statistics for this U
            lfc_ctrls = lfc_ctrls_by_U[U]  # shape (K, T)
            ci_low    = ci_low_by_U[U]     # shape (T,)
            ci_high   = ci_high_by_U[U]    # shape (T,)
            ci_mean   = ci_mean_by_U[U]    # shape (T,)

            # Motif calls based on CI (per track)
            call_by_CI = (LFC_bins >= ci_high) | (LFC_bins <= ci_low)

            # activ_mask = (LFC_bins >= ci_high)   # activating
            # repr_mask  = (LFC_bins <= ci_low)    # repressive

            repr_mask   = (LFC_bins >= ci_high)   # repressive
            activ_mask  = (LFC_bins <= ci_low)    # activating

            effects = np.array(["neutral"] * T, dtype=object)
            effects[activ_mask] = "activating"
            effects[repr_mask]  = "repressive"

            # Window size info
            window_bins = hi_bin - lo_bin             # number of bins
            window_bp   = window_bins * bin_size      # bp length

            # One row per histone track
            for t in range(T):
                histone_mark = ref_meta.iloc[t]["histone_mark"]

                lfc_rows.append(
                    {
                        "motif_name":       motif_name,
                        "chromosome":       chrom,
                        "motif_start":      motif_start,
                        "motif_end":        motif_end,
                        "TF":               tf_label,
                        "histone_mark":     histone_mark,
                        "U":                U,                 # half-bins
                        "window_bins":      window_bins,
                        "window_bp":        window_bp,
                        "LFC_bins":         float(LFC_bins[t]),
                        "Delta_bins":       float(Delta_m[t]),
                        "bins_lo":          int(lo_bin),
                        "bins_hi":          int(hi_bin),
                        "ctrl_K":           int(lfc_ctrls.shape[0]),
                        "ctrl_CI95_low":    float(ci_low[t]),
                        "ctrl_CI95_high":   float(ci_high[t]),
                        "ctrl_mean_LFC":    float(ci_mean[t]),
                        "call_by_ctrl_CI":  int(call_by_CI[t]),
                        "effect":           str(effects[t]),
                    }
                )

            # d) overlay plots (U=1152, histone=H3K27ac only)
            for t in range(T):
                histone_mark = ref_meta.iloc[t]["histone_mark"]
                if histone_mark != "H3K27ac":
                    continue
                if U != 4:
                    continue
                
                plot_overlay_around_motif(
                    chrom=chrom,
                    tf_label=tf_label,
                    pos_bp=pos_bp,
                    ref_bp_s=ref_bp_s[t, :],
                    abl_bp_s=abl_bp_s[t, :],
                    win_start=win_start,
                    win_end=win_end,
                    motif_name=motif_name,
                    motif_start=motif_start,
                    motif_end=motif_end,
                    motif_rel_start=motif_rel_start,
                    motif_rel_end=motif_rel_end,
                    histone_mark=histone_mark,
                    motif_effect=str(effects[t]),
                    cfg=cfg,
                )


        # --- Step 7: save motif-level meta / tracks (do NOT depend on U) ---
        if run_online:
            # a) meta information
            meta_tsv = os.path.join(OUT_DIR, f"{motif_name}_meta.tsv")
            ref_meta.to_csv(meta_tsv, sep="\t", index=False)
            print(f"[Saved meta] {meta_tsv}  rows={len(ref_meta)}")

            # b) raw predicted tracks at 128 bp resolution (ref + abl)
            tracks_npz_128 = os.path.join(OUT_DIR, f"{motif_name}_pred_tracks_128bp.npz")
            np.savez_compressed(
                tracks_npz_128,
                ref=ref_tracks.astype(np.float32),  # shape (T, L/128)
                abl=abl_tracks.astype(np.float32),  # shape (T, L/128)
            )

            # c) smoothed 1 bp resolution tracks (position + ref + abl)
            tracks_npz_1bp = os.path.join(OUT_DIR, f"{motif_name}_pred_tracks_1bp.npz")
            np.savez_compressed(
                tracks_npz_1bp,
                position=pos_bp.astype(np.int32),      # length L
                ref=ref_bp_s.astype(np.float32),       # shape (T, L)
                abl=abl_bp_s.astype(np.float32),       # shape (T, L)
            )
            print(
                f"[Saved tracks] {tracks_npz_1bp}  pos_len={pos_bp.shape[0]}  "
                f"T={ref_bp_s.shape[0]}"
            )

    # 3) Build and save the long-format summary table (multi-U)
    df_lfc = pd.DataFrame(lfc_rows)

    # A consistent sort order: by motif index, then histone, then U
    if "motif_name" in df_lfc.columns:
        df_lfc = df_lfc.sort_values(
            by=["motif_name", "histone_mark", "U"],
            key=lambda col: (
                col.str.extract(r"(\d+)")[0].astype(int)
                if col.name == "motif_name"
                else col
            ),
        )

    if run_online: # save or not depends on needs
        df_lfc_path = os.path.join(OUT_DIR, "LFC_summary.tsv")
        df_lfc.to_csv(df_lfc_path, sep="\t", index=False)
        print(f"[Saved LFC summary] {df_lfc_path}  rows={len(df_lfc)}")

    return df_lfc

def format_hms(seconds: float) -> str:
    """
    Convert seconds to Hh Mm Ss string.
    """
    seconds = int(seconds)
    h = seconds // 3600
    m = (seconds % 3600) // 60
    s = seconds % 60
    return f"{h}h {m}m {s}s"

def log_runtime(cfg, ALPHAGENOME_TIME, total_time, log_path="./runtime_log.tsv"):
    """
    Append runtime information to a TSV log file.
    
    Format:
    TIMESTAMP (YYYY-MM-DD:HH-MM-SS)   experiment_name   ALPHAGENOME_TIME   total_time
    """

    # Format timestamp
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    # If file does not exist → create with header
    new_file = not os.path.exists(log_path)

    with open(log_path, "a") as f:
        if new_file:
            f.write("timestamp\texperiment_name\talphagenome_time_sec\ttotal_time_sec\n")

        f.write(
            f"{timestamp}\t{cfg.experiment_name}"
            f"\t{format_hms(ALPHAGENOME_TIME)}"
            f"\t{format_hms(total_time)}\n"
        )

    print(f"[INFO] Runtime logged to {log_path}")

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Run in silico online or offline.",
        add_help=True,
    )

    parser.add_argument(
        "--config",
        default="configs/mm1s_h3k27ac_tsc22d3_K3000.yaml",
        help="Path to experiment config file.",
    )

    parser.add_argument(
        "--mode",
        default="offline",
        choices=["online", "offline"],
        help="Online or offline mode.",
    )

    args, unknown = parser.parse_known_args(argv)
    if unknown:
        print("[warning] Ignoring unknown args:", " ".join(unknown))

    return args

def main():
    TOTAL_START = time.perf_counter()
    global ALPHAGENOME_TIME
    ALPHAGENOME_TIME = 0.0

    args = parse_args()
    cfg = load_experiment_config(args.config)
    cfg.experiment_name = "All_Marks-" + cfg.experiment_name
    cfg.experiment_name = re.sub(r"-U\d+-", "-MultiU-", cfg.experiment_name)

    # Prepare output directory
    OUT_DIR = os.path.join(cfg.alpha_genome.output_dir, cfg.experiment_name)
    os.makedirs(OUT_DIR, exist_ok=True)

    print(f"Running experiment: {cfg.experiment_name}")
    print(f"Gene: {cfg.gene}")
    print(f"Ontology: {cfg.alpha_genome.ontology_label}")
    print(f"Tracks: {cfg.alpha_genome.tracks}")

    if args.mode == "online":
        run_in_silico_ablation_multiU(cfg, run_online=True)
        total_time = time.perf_counter() - TOTAL_START
        log_runtime(cfg, ALPHAGENOME_TIME, total_time)    
    else:
        run_in_silico_ablation_multiU(cfg, run_online=False)

if __name__ == "__main__":
    # Example usage: default mode is offline, which loads previously saved tracks.
    # python Step02_in_silico_analysis_Multi_U_one_K_new.py --config configs/mm1s_h3k27ac_tsc22d3_K3000.yaml --mode offline

    main()
