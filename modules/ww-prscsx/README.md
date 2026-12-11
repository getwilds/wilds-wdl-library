# ww-prscsx Module

[![Project Status: Prototype – Useable, some support, open to feedback, unstable API.](https://getwilds.org/badges/badges/prototype.svg)](https://getwilds.org/badges/#prototype)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A WILDS WDL module for cross-ancestry polygenic prediction with [PRS-CSx](https://github.com/getian107/PRScsx).

## Overview

PRS-CSx integrates GWAS summary statistics and external LD reference panels from multiple populations to improve polygenic prediction in ancestrally diverse populations. Posterior SNP effect sizes are inferred under coupled continuous shrinkage (CS) priors across populations. This module wraps the `PRScsx.py` command line tool in a single task.

## Module Structure

This module is part of the [WILDS WDL Library](https://github.com/getwilds/wilds-wdl-library) and follows the standard WILDS module structure:

- **Main WDL file**: `ww-prscsx.wdl` - Contains task definitions for the module
- **Test workflow**: `testrun.wdl` - Demonstration workflow for testing and examples
- **Documentation**: This README with usage examples and parameter descriptions

## Available Tasks

### `prscsx`

Infers posterior SNP effect sizes from multi-population GWAS summary statistics and LD reference panels.

**Inputs:**
- `sample_name` (String): Prefix for output file names (passed to PRS-CSx as `--out_name`)
- `sumstats_files` (Array[File]): GWAS summary statistics files, one per discovery population (columns: SNP, A1, A2, BETA/OR, SE or P)
- `n_gwas` (Array[Int]): GWAS sample sizes, in the same order as `sumstats_files`
- `populations` (Array[String]): Population labels, in the same order as `sumstats_files` (AFR, AMR, EAS, EUR, or SAS)
- `bim_file` (File): PLINK `.bim` file of the target dataset, used to define the available SNPs
- `ref_tarballs` (Array[File]): LD reference panel tarballs, one per population (e.g. `ldblk_1kg_eur.tar.gz`)
- `snpinfo_file` (File): PRS-CSx SNP information file (`snpinfo_mult_1kg_hm3` or `snpinfo_mult_ukbb_hm3`)
- `ref_panel` (String, default=`1kg`): Reference panel the tarballs and SNP information file come from (`1kg` or `ukbb`)
- `chromosomes` (String, optional): Comma-separated chromosomes to model (e.g. `22` or `1,3,5`). If unset, all 22 autosomes are run sequentially
- `phi` (Float, optional): Global shrinkage parameter. If unset, phi is learned from the data
- `a` (Int, default=1): Parameter a in the gamma-gamma prior
- `b` (Float, default=0.5): Parameter b in the gamma-gamma prior
- `n_iter` (Int, optional): Total MCMC iterations (must be set together with `n_burnin`)
- `n_burnin` (Int, optional): MCMC burn-in iterations (must be set together with `n_iter`)
- `thin` (Int, default=5): Thinning factor of the Markov chain
- `write_meta` (Boolean, default=false): Also write inverse-variance-weighted meta-analyzed effect sizes
- `write_pst` (Boolean, default=false): With `write_meta`, also write all thinned posterior samples
- `seed` (Int, optional): Seed for the random number generator
- `cpu_cores` (Int, default=4): Number of CPU cores allocated for the task (also limits numpy/scipy threads)
- `memory_gb` (Int, default=16): Memory allocated for the task in GB
- `docker_image` (String, default=`getwilds/prscsx:1.1.0`): Docker image to use for this task

**Outputs:**
- `posterior_effects` (Array[File]): Posterior SNP effect size files, one per population per chromosome (plus `META` files when `write_meta` is true)
- `output_directory_tarball` (File): Tarball of the complete PRS-CSx output directory, including any posterior sample files

## Usage as a Module

### Importing into Your Workflow

```wdl
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-prscsx/ww-prscsx.wdl" as prscsx_tasks

workflow my_prs_pipeline {
  input {
    Array[File] sumstats_files
    Array[Int] n_gwas
    Array[String] populations
    File bim_file
    Array[File] ref_tarballs
    File snpinfo_file
  }

  call prscsx_tasks.prscsx { input:
      sample_name = "my_trait",
      sumstats_files = sumstats_files,
      n_gwas = n_gwas,
      populations = populations,
      bim_file = bim_file,
      ref_tarballs = ref_tarballs,
      snpinfo_file = snpinfo_file,
      phi = 0.01
  }

  output {
    Array[File] posterior_effects = prscsx.posterior_effects
  }
}
```

### Advanced Usage Examples

**Parallelize across chromosomes (recommended for genome-wide runs):**
```wdl
scatter (chrom in range(22)) {
  call prscsx_tasks.prscsx { input:
      sample_name = "my_trait_chr~{chrom + 1}",
      sumstats_files = sumstats_files,
      n_gwas = n_gwas,
      populations = populations,
      bim_file = bim_file,
      ref_tarballs = ref_tarballs,
      snpinfo_file = snpinfo_file,
      chromosomes = "~{chrom + 1}",
      write_meta = true
  }
}
```

**Using the UK Biobank reference panel:**
```wdl
call prscsx_tasks.prscsx { input:
    sample_name = "my_trait",
    sumstats_files = sumstats_files,
    n_gwas = n_gwas,
    populations = ["EUR", "AFR"],
    bim_file = bim_file,
    ref_tarballs = [ldblk_ukbb_eur, ldblk_ukbb_afr],
    snpinfo_file = snpinfo_mult_ukbb_hm3,
    ref_panel = "ukbb"
}
```

### Reference Panels

The LD reference panels (4-7 GB per population) and SNP information files are **not** bundled with the Docker image. Download them from the [PRS-CSx repository](https://github.com/getian107/PRScsx#getting-started) and pass the `.tar.gz` files directly as `ref_tarballs`; the task extracts them for you. Every tarball must come from the same panel (1000 Genomes or UK Biobank) as `snpinfo_file`, and `ref_panel` must match.

### Integration Examples

This module integrates with other WILDS components:
- **ww-testdata**: `download_prscsx_data` provisions chromosome 22 example data for demonstrations
- **Other WILDS modules**: Posterior effects can be scored against genotypes (e.g. with PLINK) in downstream workflows

## Testing the Module

The module includes a test workflow (`testrun.wdl`) that can be run independently:

```bash
# Using miniWDL
miniwdl run testrun.wdl

# Using Sprocket
sprocket run testrun.wdl

# Using Cromwell
java -jar cromwell.jar run testrun.wdl
```

### Automatic Demo Mode

The test workflow automatically:
1. Downloads example EUR and EAS summary statistics, a bim file, and chromosome 22 LD reference panels using `ww-testdata`
2. Runs PRS-CSx on chromosome 22 with a fixed phi, a short MCMC chain, and a fixed seed
3. Writes population-specific and meta-analyzed posterior effect sizes

**Note**: The official LD reference tarballs are about 4.5 GB each and must be streamed in full to extract chromosome 22, so the test data download transfers roughly 9 GB. The MCMC settings in the test are intentionally tiny and are not appropriate for real analyses.

## Docker Container

This module uses the `getwilds/prscsx:1.1.0` container image, which includes:
- PRS-CSx (upstream commit `bdf5f30`, post-v1.1.0 with the SciPy compatibility fix and `--write_pst` support)
- Python 3.12 with numpy 1.26.4, scipy 1.11.4, and h5py 3.12.1

## Citation

If you use PRS-CSx, please cite the original authors:

> PRS-CSx: Improving polygenic prediction in ancestrally diverse populations
> Ruan Y, Lin YF, Feng YCA, Chen CY, Lam M, Guo Z, Stanley Global Asia Initiatives, He L, Sawa A, Martin AR, Qin S, Huang H, Ge T. (2022)
> Nature Genetics, 54:573-580
> DOI: [10.1038/s41588-022-01054-7](https://doi.org/10.1038/s41588-022-01054-7)

## Parameters and Resource Requirements

### Default Resources
- **CPU**: 4 cores
- **Memory**: 16 GB
- **Runtime**: Under a few minutes for the demo (one chromosome, 100 MCMC iterations); hours for a genome-wide run with default MCMC settings

### Resource Scaling
- `cpu_cores`: numpy/scipy thread count is capped at this value, which matters on shared nodes
- `memory_gb`: Larger chromosomes and more populations need more memory
- `chromosomes`: Scatter one task per chromosome for genome-wide analyses
