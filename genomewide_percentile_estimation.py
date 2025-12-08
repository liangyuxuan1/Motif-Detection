import os
import pyBigWig
import numpy as np

def open_bigwigs(paths):
    """Open a list of bigWig files with pyBigWig."""
    bws = []
    for p in paths:
        if not os.path.exists(p):
            raise FileNotFoundError(f"bigWig not found: {p}")
        bws.append(pyBigWig.open(p))
    return bws


def get_standard_chroms(bw):
    """
    Return a list of 'standard' chromosomes (chr1-22, chrX, chrY) present
    in this bigWig. This is used for genome-wide percentile estimation.
    """
    wanted = {f"chr{i}" for i in range(1, 23)}
    wanted.update({"chrX", "chrY"})
    chroms_dict = bw.chroms()
    return [c for c in chroms_dict.keys() if c in wanted]


def get_specific_chroms(bw, chrom_list):
    """Return the subset of chrom_list that exist in the bigWig."""
    chroms_dict = bw.chroms()
    return [c for c in chrom_list if c in chroms_dict]


def estimate_genomewide_percentile(
    bws,
    percentile,
    sample_rate,
    max_samples,
    chunk_size,
):
    """
    Estimate a genome-wide percentile for the mean H3K27ac signal across
    multiple bigWig replicates using reservoir sampling.

    Strategy:
    - Iterate over standard chromosomes (chr1-22, X, Y).
    - For each chunk, read signal from all replicates.
    - Drop positions where *all* replicates are NaN (no coverage anywhere).
    - For the remaining positions, treat NaN as zero signal (missing in some
      replicates, present in others).
    - Compute mean signal per base across replicates.
    - Sample a fraction of positions into a fixed-size reservoir, and finally
      compute the desired percentile from the reservoir.
    """

    print(f"Estimating {percentile:.1f}th percentile (genome-wide, standard chroms)...")

    ref_bw = bws[0]
    chroms_dict = ref_bw.chroms()
    chrom_list = get_standard_chroms(ref_bw)

    rng = np.random.default_rng(42)

    # Fixed-size reservoir for sampled values
    reservoir = np.empty(max_samples, dtype=float)
    reservoir_size = 0

    for chrom in chrom_list:
        chrom_len = chroms_dict[chrom]
        print(f"  Sampling chromosome {chrom} (len={chrom_len:,})")

        for start in range(0, chrom_len, chunk_size):
            end = min(chrom_len, start + chunk_size)

            vals_list = []
            for bw in bws:
                vals = np.array(
                    bw.values(chrom, start, end, numpy=True),
                    dtype=float
                )
                vals_list.append(vals)

            # shape: (n_rep, chunk_len)
            stacked = np.vstack(vals_list)

            # 1) Remove positions where *all* replicates are NaN
            all_nan_cols = np.all(np.isnan(stacked), axis=0)
            if np.all(all_nan_cols):
                # Entire chunk has no coverage in any replicate
                continue

            stacked = stacked[:, ~all_nan_cols]

            # 2) For remaining positions (at least one replicate has data),
            #    treat NaN in other replicates as zero signal.
            stacked = np.nan_to_num(stacked, nan=0.0)

            # 3) Mean signal across replicates, no NaN at this stage
            mean_vals = stacked.mean(axis=0)

            # 4) Sample a subset of positions from this chunk
            n = mean_vals.size
            k = int(n * sample_rate)
            if k <= 0:
                continue

            idx = rng.choice(n, size=k, replace=False)
            samples = mean_vals[idx]

            # 5) Reservoir sampling
            for v in samples:
                if reservoir_size < max_samples:
                    reservoir[reservoir_size] = v
                    reservoir_size += 1
                else:
                    j = rng.integers(0, reservoir_size + 1)
                    if j < max_samples:
                        reservoir[j] = v

    if reservoir_size == 0:
        raise RuntimeError("No signal values collected; check bigWig files.")

    thr = float(np.percentile(reservoir[:reservoir_size], percentile))
    print(f"  -> Threshold = {thr:.6f}")
    return thr


def call_enhancers(
    bws,
    threshold,
    out_bed,
    chrom_list,
    chunk_size,
    min_len,
):
    """
    Call enhancers in RPMI by scanning the average signal across
    replicates and taking all contiguous regions above `threshold` with
    length >= `min_len`.

    Enhancers are called only on chromosomes listed in `chrom_list`.
    Output is written as BED: chrom  start  end

    IMPORTANT:
    - NaN values from bigWig are treated as zero signal, consistent with
      the percentile estimation step.
    """

    print("Calling RPMI enhancers using mean signal...")

    ref_bw = bws[0]
    chroms_dict = ref_bw.chroms()

    enhancers = []

    for chrom in chrom_list:
        chrom_len = chroms_dict[chrom]
        print(f"  Scanning chromosome {chrom} (len={chrom_len:,})")

        current_start = None  # start of current enhancer region (if any)

        for start in range(0, chrom_len, chunk_size):
            end = min(chrom_len, start + chunk_size)

            vals_list = []
            for bw in bws:
                vals = np.array(
                    bw.values(chrom, start, end, numpy=True), dtype=float
                )
                # Treat NaN as zero CUT&RUN signal
                vals = np.nan_to_num(vals, nan=0.0)
                vals_list.append(vals)

            # shape: (n_rep, chunk_len)
            stacked = np.vstack(vals_list)
            mean_vals = stacked.mean(axis=0)  # no nanmean, no NaNs now

            # positions above enhancer threshold
            above = mean_vals > threshold

            for i, flag in enumerate(above):
                pos = start + i  # genomic coordinate (0-based)
                if flag and current_start is None:
                    # Enter enhancer region
                    current_start = pos
                elif (not flag) and (current_start is not None):
                    # Leave enhancer region
                    if pos - current_start >= min_len:
                        enhancers.append((chrom, current_start, pos))
                    current_start = None

        # Close region at chromosome end if still open
        if current_start is not None:
            if chrom_len - current_start >= min_len:
                enhancers.append((chrom, current_start, chrom_len))
            current_start = None

    # Write BED file
    with open(out_bed, "w") as f:
        for chrom, start, end in enhancers:
            f.write(f"{chrom}\t{start}\t{end}\n")

    print(f"  -> Wrote {len(enhancers)} enhancers to {out_bed}")
    return enhancers
