# Functional Motif Detection via In Silico Ablation Using AlphaGenome

This repository contains the reproducible code and sample data for the paper “Functional Motif Detection via In Silico Ablation Using AlphaGenome.” We combine AlphaGenome track prediction with in silico motif ablation: for candidate motifs in a given cell type, we delete/smooth the motif region, quantify changes in predicted tracks, and identify sequence patterns with functional impact.

![Graphical Abstract](graphical_abstract.png)

## Features
- AlphaGenome-driven, cell-type specific track prediction (e.g., `CHIP_HISTONE`)
- Candidate motif scanning via FIMO and curated tables (`motifs.tsv` / `motifs.bed`)
- In silico ablation with multi-window U sizes, local LFC and controls
- Side-by-side comparison with experimental RPMI H3K27ac WT/KO data and heatmaps
- Configuration-driven, reproducible pipeline; batch visualization and exports

## Environment and Dependencies
- OS and language
  - macOS or Linux recommended
  - Python ≥ 3.9 (conda recommended)
- Python packages (example)
  - `numpy`, `pandas`, `pyyaml`, `matplotlib`, `tqdm`, `pyfaidx`, `pyBigWig`
  - AlphaGenome Python client (install and authenticate per official docs)
- External tools
  - MEME Suite/FIMO (motif scanning)
  - `bedtools` (sequence extraction and interval processing)
- Environment variables
  - Set `ALPHAGENOME_API_KEY` for AlphaGenome access (or specify in `configs/*.yaml`)
- Example setup
  ```bash
  conda create -n alphagenome-motif python=3.10 -y
  conda activate alphagenome-motif
  pip install numpy pandas pyyaml matplotlib tqdm pyfaidx pyBigWig
  # Install AlphaGenome client, MEME Suite/FIMO, and bedtools per their official instructions.
  ```

## Directory Overview
- `configs/`: YAML experiment configs (see `configs/mm1s_h3k27ac_tsc22d3_K2000.yaml:1-33`)
- `inputs/`: inputs and intermediates
  - `inputs/fimo/`: FIMO outputs and candidate motif tables (`motifs.tsv`, `motifs.bed`, `fimo_out/*`)
  - `inputs/bw_data/`: RPMI H3K27ac bigWigs (WT/KO; DMSO/DEX; replicates)
  - `inputs/reference_genomes/`: reference genome FASTA (e.g., `hg38.fa`)
- `outputs/`: experiment outputs and figures (LFC summary, null controls, overlays, heatmaps)
- Root-level scripts:
  - `Step01_FIMO_motif_selection.py`: MM.1S enhancer calling, FIMO scanning, motif curation
  - `Step02_in_silico_analysis_multi_U_one_K_new.py`: AlphaGenome in silico ablation (Multi-U)
  - `Step03_rpmi_enhancer_and_motif_overlap.py`: RPMI enhancer calling and MM.1S motif overlap
  - `Step03_rpmi_enhancer_sensitivity_analysis.py`: parameter sensitivity batch evaluation
  - `Step04_in_silico_vs_experiment_new.py`: compare in silico vs experimental LFC, draw heatmaps
- Utility modules (newly added):
  - `utils_plot.py` (plotting utilities)
  - `genomewide_percentile_estimation.py` (percentile estimation, enhancer calling helpers)
  - `config_schema.py` (typed schema for YAML; validates and documents config structure)
  - `config_loader.py` (loads YAML into typed objects with dynamic attributes used by scripts)

Note: Configuration is loaded via `config_loader.py`, which parses `configs/*.yaml` using `config_schema.py` and exposes dynamic, typed attributes (e.g., `cfg.alpha_genome.sequence_length`, `cfg.motif_scan.motifs_tsv`, `cfg.ablation.num_controls`). Ensure these modules are importable from the repository root.

## Configuration
Example: `configs/mm1s_h3k27ac_tsc22d3_K2000.yaml`.
- `alpha_genome`: ontology (`ontology_terms`/`ontology_label`), `sequence_length`, `fasta_path`, `output_dir`, `output_types`, `tracks`
  - See `configs/mm1s_h3k27ac_tsc22d3_K2000.yaml:4-18`
- `motif_scan`: candidate motif table, p-value threshold, PWM id, TF name
  - See `configs/mm1s_h3k27ac_tsc22d3_K2000.yaml:20-26`
- `ablation`: shift, smoothing window, half-window U, control sampling, seed
  - See `configs/mm1s_h3k27ac_tsc22d3_K2000.yaml:28-33`

## Usage

### Step 01: MM.1S Enhancers and FIMO (CEBPB)
Requires `bedtools`, FIMO, and a reference FASTA.

```bash
python Step01_FIMO_motif_selection.py
```

Outputs:
- `inputs/fimo/H3K27ac_MM1S_peaks_region_*.bed` (regional enhancers)
- `inputs/fimo/H3K27ac_MM1S_peaks.fa` (sequence fragments)
- `inputs/fimo/fimo_out/fimo.tsv` (FIMO hits)
- `inputs/fimo/motifs.tsv`, `inputs/fimo/motifs.bed` (deduplicated candidate motifs)

Relevant code: `Step01_FIMO_motif_selection.py:27-107` (FIMO to curated motif tables), `Step01_FIMO_motif_selection.py:182-189` (FIMO run and save).

### Step 02: AlphaGenome In Silico Ablation (Multi-U)
Online (AlphaGenome API) or offline (load precomputed tracks). Prepare `configs/*.yaml` and set `ALPHAGENOME_API_KEY`.

```bash
# Online: call AlphaGenome, save per-motif tracks and null controls
python Step02_in_silico_analysis_multi_U_one_K_new.py --config configs/mm1s_h3k27ac_tsc22d3_K3000.yaml --mode online

# Offline: load previously saved predictions (no API calls)
python Step02_in_silico_analysis_multi_U_one_K_new.py --config configs/mm1s_h3k27ac_tsc22d3_K3000.yaml --mode offline
```

Script behavior:
- Loads and validates the YAML via `config_loader.py`/`config_schema.py` and exposes fields under `cfg` used throughout the pipeline.
- Dynamically derives `experiment_name`/output directory and uses `cfg.alpha_genome`, `cfg.motif_scan`, and `cfg.ablation` to control prediction, ablation windows (U), smoothing, and null controls.

Typical outputs (names vary by `experiment_name` and K):
- `outputs/All_Marks-Prediction-MM.1S-[CHIP_HISTONE]-MultiU-K*/LFC_summary.tsv`
- `outputs/.../U{2..6}/motif*_LFC_ctrls.tsv` (per-U null control matrices)
- `outputs/.../{motif}_meta.tsv`, `{motif}_pred_tracks_128bp.npz`, `{motif}_pred_tracks_1bp.npz`
- `outputs/.../{motif}_H3K27ac_1bp.pdf` (local overlays)

Relevant code: summary building `Step02_in_silico_analysis_multi_U_one_K_new.py:1178-1397`; null controls `Step02_in_silico_analysis_multi_U_one_K_new.py:766-980`.

### Step 03: RPMI Enhancers and Motif Overlap
Requires `pyBigWig` and RPMI bigWig inputs.

```bash
# Default DMSO group
python Step03_rpmi_enhancer_and_motif_overlap.py

# DEX group
python Step03_rpmi_enhancer_and_motif_overlap.py --data-group DEX
```

Outputs:
- `outputs/enhancers_RPMI/H3K27ac_RPMI_{DMSO|DEX}_enhancers.bed`
- `outputs/enhancers_RPMI/motif_enhancer_overlap_{DMSO|DEX}.tsv`

Sensitivity analysis (batch):
```bash
python Step03_rpmi_enhancer_sensitivity_analysis.py --data-group DEX
```

Relevant code: CLI and overlap pipeline `Step03_rpmi_enhancer_and_motif_overlap.py:65-136`, `Step03_rpmi_enhancer_and_motif_overlap.py:195-327`.

### Step 04: In Silico vs Experimental LFC
Requires Step 02 `LFC_summary.tsv` and Step 03 `motif_enhancer_overlap_*.tsv`.

```bash
# DMSO only
python Step04_in_silico_vs_experiment_new.py --data-group DMSO

# DEX only
python Step04_in_silico_vs_experiment_new.py --data-group DEX

# DMSO + DEX side-by-side
python Step04_in_silico_vs_experiment_new.py --data-group BOTH
```

Outputs:
- `outputs/Fig_insilico_vs_experimental_{DMSO|DEX|BOTH}.pdf` (categorical heatmap)
- `outputs/Fig_insilico_vs_experimental_{DMSO|DEX}.tsv` (long-format summary)

Relevant code: heatmap builder `Step04_in_silico_vs_experiment_new.py:195-447`, per-group processing `Step04_in_silico_vs_experiment_new.py:451-617`.

## Reproducibility Tips
- Fix `random_seed`, `num_controls`, and related ablation parameters for stability
- Ensure `configs/*.yaml` paths match local inputs (`fasta_path`, `tracks`, etc.)
- When online access is limited, first run online to materialize offline files, then switch to offline mode

## Citation
If you use this code or pipeline, please cite this repository and AlphaGenome. BibTeX entries will be provided upon publication.

## License
See `LICENSE`.
