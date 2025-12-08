# config_loader.py
import os
import yaml
from typing import Any, Dict
from alphagenome.models import dna_client, dna_output
from config_schema import (
    ExperimentConfig,
    AlphaGenomeConfig,
    MotifScanConfig,
    AblationConfig,
)

def _load_yaml(path: str) -> Dict[str, Any]:
    with open(path, "r") as f:
        return yaml.safe_load(f)

def load_experiment_config(path: str, api_key_env: str = "ALPHAGENOME_API_KEY") -> ExperimentConfig:
    """Load experiment configuration from YAML and construct typed config objects."""
    cfg_dict = _load_yaml(path)

    alpha_dict = cfg_dict["alpha_genome"]
    # Allow overriding API key by environment variable
    if os.getenv(api_key_env):
        alpha_dict["api_key"] = os.getenv(api_key_env)

    # Set sequence length using dna_client
    # alpha_dict["sequence_length"] = dna_client.SUPPORTED_SEQUENCE_LENGTHS[alpha_dict["window_size"]]
    supported = dna_client.SUPPORTED_SEQUENCE_LENGTHS
    win_key = alpha_dict["window_size"]
    if win_key not in supported:
        raise ValueError(f"Unsupported window_size: {win_key}. Supported: {list(supported.keys())}")
    seq_len = supported[win_key]
    alpha_dict["sequence_length"] = seq_len
    
    # Set output types
    raw_output_types = alpha_dict.get("output_types", None)
    if raw_output_types is None:
        raise ValueError("Missing 'alpha_genome.output_types' in config.")
    # Allow a single string or a list of strings
    if isinstance(raw_output_types, str):
        raw_output_types = [raw_output_types]
    # Map each string to the corresponding OutputType enum
    alpha_dict["output_types"] = [
        dna_output.OutputType[name] for name in raw_output_types
    ]

    ablation_dict = cfg_dict["ablation"]
    cfg_dict["experiment_name"] = "-".join(
        [cfg_dict["experiment_name"], 
         alpha_dict["ontology_label"],
         alpha_dict["output_types"].__str__(),
         f"U{ablation_dict["half_bins"]}",
         f"K{ablation_dict["num_controls"]}"
        ]
    )

    alpha_cfg = AlphaGenomeConfig(**alpha_dict)
    motif_cfg = MotifScanConfig(**cfg_dict["motif_scan"])
    abl_cfg   = AblationConfig(**ablation_dict)

    exp_cfg = ExperimentConfig(
        experiment_name=cfg_dict["experiment_name"],
        gene=cfg_dict["gene"],
        alpha_genome=alpha_cfg,
        motif_scan=motif_cfg,
        ablation=abl_cfg,
    )
    return exp_cfg
