# ww-alphafold3 Module

[![Project Status: Prototype – Useable, some support, open to feedback, unstable API.](https://getwilds.org/badges/badges/prototype.svg)](https://getwilds.org/badges/#prototype)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A WILDS WDL module for biomolecular structure prediction using AlphaFold 3. AlphaFold 3 predicts the joint 3D structure of proteins, nucleic acids (DNA and RNA), small-molecule ligands, ions, and modified residues.

## Overview

AlphaFold 3 takes a JSON description of a molecular system, searches genetic and structural databases to build multiple sequence alignments (MSAs) and templates (CPU stage), and then predicts the structure with a diffusion-based model (GPU stage). This module wraps the full pipeline in a single task.

**Important requirements before use:**
- **Model parameters are not included.** They are distributed by Google DeepMind on request and are subject to their [terms of use](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md). You must obtain them yourself and supply the directory as `model_dir`.
- **Databases are not included.** The data pipeline needs roughly 630 GB of genetic databases. See the [upstream installation guide](https://github.com/google-deepmind/alphafold3/blob/main/docs/installation.md) for the download script. Supply the directory as `db_dir`.
- **A GPU is required** for inference (see Parameters and Resource Requirements below).

**WDL version:** this module uses `version 1.2` because it relies on the `Directory` type to pass the very large parameter and database directories to the task without copying them. As a result, it is not tested with Cromwell (no WDL 1.2 support), only with Sprocket and miniWDL.

## Module Structure

This module is part of the [WILDS WDL Library](https://github.com/getwilds/wilds-wdl-library) and follows the standard WILDS module structure:

- **Main WDL file**: `ww-alphafold3.wdl` - Contains task definitions for AlphaFold 3 prediction
- **Test workflow**: `testrun_hpc.wdl` for HPC validation (this module ships no CI testrun, see "Testing the Module" below)
- **Documentation**: This README with usage examples and parameter descriptions

## Available Tasks

### `alphafold3_predict`

Predict biomolecular complex structures with AlphaFold 3 from an input JSON file (data pipeline plus inference).

**Inputs:**
- `input_json` (File): AlphaFold 3 input JSON describing the molecular system (see the [input format docs](https://github.com/google-deepmind/alphafold3/blob/main/docs/input.md))
- `output_prefix` (String): Prefix for naming the output tarball
- `model_dir` (Directory): Directory containing the AlphaFold 3 model parameters
- `db_dir` (Directory): Directory containing the AlphaFold 3 databases
- `run_data_pipeline` (Boolean, default=true): Run the MSA and template search stage; set to false only if the input JSON already contains MSAs and templates
- `num_recycles` (Int, default=10): Number of recycles used during inference
- `num_diffusion_samples` (Int, default=5): Number of diffusion samples generated per seed
- `num_seeds` (Int, default=0): Number of seeds to run starting from the single seed in the input JSON (0 uses the seeds listed in the input JSON)
- `max_template_date` (String, default=""): Latest template release date (YYYY-MM-DD); empty uses the AlphaFold 3 default
- `save_embeddings` (Boolean, default=false): Save the final trunk embeddings (large files)
- `save_distogram` (Boolean, default=false): Save the final distogram (large file)
- `cpu_cores` (Int, default=8): Number of CPU cores allocated for the task (also used for MSA search)
- `memory_gb` (Int, default=64): Memory allocated for the task in GB
- `gpu_enabled` (Boolean, default=true): Request a GPU and run inference; set to false only for data-pipeline-only debugging
- `docker_image` (String, default=`getwilds/alphafold3:3.0.5`): Docker image to use for this task

**Outputs:**
- `results_tarball` (File): Compressed tarball of the full AlphaFold 3 output directory (all seeds and samples, ranking scores, augmented input JSON)
- `model_cifs` (Array[File]): Top-ranked predicted structure (mmCIF) for each job
- `summary_confidences` (Array[File]): Summary confidence JSON (pTM, ipTM, ranking score) for the top-ranked prediction of each job

## Usage as a Module

### Importing into Your Workflow

```wdl
version 1.2

import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-alphafold3/ww-alphafold3.wdl" as alphafold3_tasks

workflow my_structure_prediction {
  input {
    File input_json
    Directory model_dir
    Directory db_dir
  }

  call alphafold3_tasks.alphafold3_predict { input:
      input_json = input_json,
      output_prefix = "my_prediction",
      model_dir = model_dir,
      db_dir = db_dir
  }

  output {
    Array[File] predicted_structures = alphafold3_predict.model_cifs
    File full_results = alphafold3_predict.results_tarball
  }
}
```

### Advanced Usage Examples

**Quick, lower-cost prediction:**
```wdl
call alphafold3_tasks.alphafold3_predict { input:
    input_json = input_json,
    output_prefix = "quick_test",
    model_dir = model_dir,
    db_dir = db_dir,
    num_recycles = 3,
    num_diffusion_samples = 1
}
```

**Many seeds from a single starting seed:**
```wdl
call alphafold3_tasks.alphafold3_predict { input:
    input_json = input_json,
    output_prefix = "multi_seed",
    model_dir = model_dir,
    db_dir = db_dir,
    num_seeds = 20
}
```

### Integration Examples

This module integrates with other WILDS components:
- **ww-testdata**: Provides a minimal AlphaFold 3 input JSON (`create_test_alphafold3_json`) for demonstrations
- **ww-colabfold** and **ww-esmfold**: Alternative structure prediction modules (AlphaFold2 + MMseqs2 and ESM-2, respectively)

## Testing the Module

> **Note:** AlphaFold 3 requires a GPU, license-gated model parameters, and roughly 630 GB of databases, none of which can be auto-provisioned on GitHub Actions runners. This module therefore ships **no `testrun.wdl`**, only an HPC variant. Linting checks still run in CI as normal.

The HPC test workflow (`testrun_hpc.wdl`) defaults to the Fred Hutch shared copy of the parameters and databases (`/shared/biodata/alphafold3`, available on Chorus nodes only). On other systems, override `model_dir` and `db_dir`:

```bash
# Using Sprocket
sprocket run testrun_hpc.wdl \
  model_dir=/path/to/alphafold3/parameter_models \
  db_dir=/path/to/alphafold3/databases

# Using miniWDL
miniwdl run testrun_hpc.wdl \
  model_dir=/path/to/alphafold3/parameter_models \
  db_dir=/path/to/alphafold3/databases
```

### Automatic Demo Mode

The HPC test workflow automatically:
1. Creates a minimal AlphaFold 3 input JSON (Trp-cage miniprotein, 20 residues) using `ww-testdata`
2. Runs AlphaFold 3 prediction with a single diffusion sample
3. Validates that mmCIF structure files and ranking scores were generated

## Fred Hutch Notes

> **Warning: not compatible with PROOF.** This module uses WDL `version 1.2`, but PROOF currently only supports WDL `version 1.0`, so it cannot be submitted through PROOF at this time. Fred Hutch users can still run it directly on the HPC with Sprocket (see "Testing the Module" above) or miniWDL. This note will be removed once PROOF supports WDL 1.2.

At Fred Hutch, the parameters and databases are available at `/shared/biodata/alphafold3` on the Chorus partition. The Fred Hutch SciWiki page for [AlphaFold 3](https://sciwiki.fredhutch.org/compdemos/alphafold3/) describes requesting 2 or 4 GPUs, a maximum of 8 CPUs per task, and up to 1024 GB of memory for large jobs. Adjust `cpu_cores` and `memory_gb` accordingly.

The repository's Sprocket HPC configuration ([`.github/configs/sprocket-hpc.toml`](../../.github/configs/sprocket-hpc.toml)) routes GPU tasks to the `chorus` partition, which is what lets `testrun_hpc.wdl` see the shared weights and databases.

## Docker Container

This module uses the `getwilds/alphafold3:3.0.5` container image, which includes:
- AlphaFold 3 v3.0.5 source code (Apache 2.0) at `/app/alphafold`
- HMMER 3.4 built with the AlphaFold 3 speed-up patches
- CUDA 12.9 runtime and the JAX GPU dependencies

The image does **not** contain model parameters or databases.

## Citation

> Abramson, J., Adler, J., Dunger, J., et al. (2024).
> Accurate structure prediction of biomolecular interactions with AlphaFold 3.
> Nature, 630, 493-500.
> DOI: https://doi.org/10.1038/s41586-024-07487-w

AlphaFold 3 outputs and model parameters are subject to the [AlphaFold 3 output terms](https://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md) and [model parameters terms of use](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md).

## Parameters and Resource Requirements

### Default Resources
- **CPU**: 8 cores
- **Memory**: 64 GB
- **GPU**: 1 GPU requested by default

### Resource Scaling
- `cpu_cores`: Also sets the number of threads for the jackhmmer and nhmmer MSA searches
- `memory_gb`: Increase for large complexes and for database search performance; databases are read heavily during the data pipeline, so fast storage matters
- `gpu_enabled`: AlphaFold 3 inference requires a GPU; setting this to false disables inference and only makes sense for data-pipeline debugging
- `num_recycles` and `num_diffusion_samples`: Lower these for quicker, lower-cost runs

## Support and Feedback

For questions about this module or to report issues:
- Open an issue in the [WILDS WDL Library repository](https://github.com/getwilds/wilds-wdl-library/issues)
- Contact the [Fred Hutch Translational Data Accelerator (TDA)](https://accelerator.fredhutch.org/) at wilds@fredhutch.org
- See the library's [Contributor Guide](https://github.com/getwilds/wilds-wdl-library/blob/main/.github/CONTRIBUTING.md) for detailed guidelines

## Related Resources

- **[WILDS Docker Library](https://github.com/getwilds/wilds-docker-library)**: Container images used by WDL workflows
- **[WILDS Documentation](https://getwilds.org/)**: Comprehensive guides and best practices
- **[WDL Specification](https://openwdl.org/)**: Official WDL language documentation
- **[AlphaFold 3 GitHub](https://github.com/google-deepmind/alphafold3)**: Official AlphaFold 3 source code and documentation
