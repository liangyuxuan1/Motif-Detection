# config_schema.py
from dataclasses import dataclass, field
from typing import List, Optional

@dataclass
class AlphaGenomeConfig:
    api_key: str
    ontology_terms: List[str]          # e.g. ["EFO:0005724"], ["UBERON:0000955"]
    ontology_label: str                # e.g. "MM.1S", "brain"
    window_size: str                   # e.g. "SEQUENCE_LENGTH_1MB", Supported sequence window length (AlphaGenome supports 16kb / 100kb / 500kb / 1Mb depending on model variant)
    sequence_length: int               # will be filled by loader using dna_client
    fasta_path: str                    # e.g. "hg38.fa"
    output_dir: str                    # where to save tracks and figures
    output_types: str                  # e.g. "CHIP_HISTONE", "ATAC"
    tracks: List[str]                  # e.g. ["H3K27ac"], ["H3K27ac","atac"]

@dataclass
class MotifScanConfig:
    motifs_tsv: str                    # input motif lists in TSV format
    pvalue_threshold: float            # e.g. 1e-3
    pwm_id: str                        # e.g. "MA0466.1"
    tf_name: str                       # e.g. "CEBPB"

@dataclass
class AblationConfig:
    shift_bp: int                      # shift size in bp 
    smooth_win_bp: int                 # smoothing window size in bp
    half_u_bp: int                     # half width of U window (bp) for LFC
    eps: float                         # epsilon for log2
    half_bins: int                     # bins on each side for bin-based LFC
    plot_radius_bp: int                # radius in bp for visualization
    num_controls: int                  # number of controls for ablation analysis
    max_trails_per_control: int        # maximum number of trails per control for ablation analysis
    random_seed: int                   # random seed for reproducibility

@dataclass
class ExperimentConfig:
    experiment_name: str               # used for logging and output subdirectory, will be modified by loader
    gene: str                          # target gene name, e.g. "TSC22D3"
    alpha_genome: AlphaGenomeConfig
    motif_scan: MotifScanConfig
    ablation: AblationConfig
