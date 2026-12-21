# ww-multisusie Module

[![Project Status: Prototype – Useable, some support, open to feedback, unstable API.](https://getwilds.org/badges/badges/prototype.svg)](https://getwilds.org/badges/#prototype)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A WILDS WDL module for multi-ancestry statistical fine-mapping with [MultiSuSiE](https://github.com/jordanero/MultiSuSiE), starting from per-population GWAS summary statistics and LD matrices.

## Overview

MultiSuSiE extends the Sum of Single Effects (SuSiE) model to multiple ancestries. Given GWAS summary statistics and an LD correlation matrix for each population at a locus, it estimates posterior inclusion probabilities (PIPs), per-population posterior effect sizes, and credible sets of putatively causal variants. MultiSuSiE is a Python package without a command-line interface, so this module wraps the `multisusie_rss` function in a small Python script (`multisusie_rss.py`) that the task downloads from this repository and runs inside the container.

## Module Structure

This module is part of the [WILDS WDL Library](https://github.com/getwilds/wilds-wdl-library) and follows the standard WILDS module structure:

- **Main WDL file**: `ww-multisusie.wdl` - Contains task definitions for the module
- **Scripts**: `multisusie_rss.py` (fine-mapping wrapper, downloaded by the task at runtime) and `generate_multisusie_data.py` (synthetic test data generator, downloaded by the `ww-testdata` task at runtime)
- **Test workflow**: `testrun.wdl` - Demonstration workflow for testing and examples
- **Documentation**: This README with usage examples and parameter descriptions

## Available Tasks

### `multisusie_rss`

Runs MultiSuSiE fine-mapping from per-population summary statistics and LD matrices.

**Inputs:**
- `sample_name` (String): Name prefix for output files (e.g., the locus or trait being fine-mapped)
- `population_names` (Array[String]): Population names, in the same order as all other per-population inputs
- `sumstats` (Array[File]): One tab-delimited file per population with a header line and columns `SNP`, `BETA`, `SE` (and optionally `A1`, `A2`, which are checked for consistency across populations). All files must list the same variants in the same order. The `export_sumstats` task in `ww-gwaslab` produces this format with `align_populations = true`
- `ld_matrices` (Array[File]): One tab-delimited LD correlation matrix per population (no header, P x P, same variant order as `sumstats`)
- `population_sizes` (Array[Int]): GWAS sample size for each population
- `var_y` (Array[Float]): Sample variance of the outcome in each population
- `rho` (Float, default=0.75): Cross-population effect size correlation
- `max_causal_variants` (Int, default=10): Maximum number of causal variants (L)
- `coverage` (Float, default=0.95): Minimum coverage of each credible set
- `min_abs_corr` (Float, default=0.5): Minimum absolute correlation within a credible set (purity filter)
- `mac_threshold` (Float, default=20): Variants with minor allele count below this value in a population are censored in that population
- `cpu_cores` (Int, default=2): Number of CPU cores allocated for the task
- `memory_gb` (Int, default=8): Memory allocated for the task in GB
- `docker_image` (String, default=`getwilds/multisusie:1.0`): Docker image to use for this task

**Outputs:**
- `pip` (File): Table of PIPs plus per-population posterior effect sizes (`coef_<pop>`) and standard deviations (`coef_sd_<pop>`) for every variant
- `credible_sets` (File): Credible sets passing the purity filter, with purity, coverage, size and member variant IDs

## Usage as a Module

### Importing into Your Workflow

```wdl
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-multisusie/ww-multisusie.wdl" as multisusie_tasks

workflow my_finemapping {
  input {
    Array[String] population_names
    Array[File] sumstats
    Array[File] ld_matrices
    Array[Int] population_sizes
    Array[Float] var_y
  }

  call multisusie_tasks.multisusie_rss { input:
      sample_name = "my_locus",
      population_names = population_names,
      sumstats = sumstats,
      ld_matrices = ld_matrices,
      population_sizes = population_sizes,
      var_y = var_y
  }

  output {
    File pip = multisusie_rss.pip
    File credible_sets = multisusie_rss.credible_sets
  }
}
```

### Advanced Usage Examples

**Larger loci and custom resources:**
```wdl
call multisusie_tasks.multisusie_rss { input:
    sample_name = "large_locus",
    population_names = population_names,
    sumstats = sumstats,
    ld_matrices = ld_matrices,
    population_sizes = population_sizes,
    var_y = var_y,
    max_causal_variants = 5,
    cpu_cores = 4,
    memory_gb = 32
}
```

### Integration Examples

This module integrates with other WILDS components:
- **ww-testdata**: Provides synthetic multi-ancestry summary statistics and LD matrices via `generate_multisusie_data`
- **Other WILDS modules**: Can follow GWAS and LD-computation steps in a larger fine-mapping pipeline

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
1. Simulates summary statistics and LD matrices for 3 populations (50 variants, 500 individuals each, causal variants at `rs11` and `rs31`) using `ww-testdata`
2. Runs `multisusie_rss` on the simulated data
3. Writes the PIP table and credible sets

## Design Notes

This module is a first draft. MultiSuSiE is a Python package with no command-line interface or standard file formats, so the wrapper script (`multisusie_rss.py`) and its input and output formats were designed for this module rather than copied from an upstream workflow. They are meant to be a reasonable starting point and can be adjusted as users' needs become clear.

**Choices made for this module (open to change):**
- Input files: a per-population TSV (`variant_id`, `beta`, `se`) and a headerless tab-delimited LD matrix. Upstream takes numpy arrays, and its tutorial suggests users would typically produce summary statistics with PLINK2 and LD matrices with LDstore2, so a conversion step may be needed in practice.
- Output files: a PIP table with per-population effect sizes, and a table of credible sets that pass the purity filter.
- `min_abs_corr` defaults to 0.5 here (the usual SuSiE purity threshold), while the upstream function defaults to 0. Credible sets that fail the purity filter are dropped from `credible_sets`.
- `rho` is a single scalar applied to all population pairs. Upstream also accepts a full K x K matrix.

## Docker Container

This module uses the `getwilds/multisusie:1.0` container image, which includes:
- Python 3.11
- MultiSuSiE 1.0 and its dependencies (numpy, scipy, numba, tqdm)

## Citation

If you use this module, please cite MultiSuSiE:

> MultiSuSiE improves multi-ancestry fine-mapping in All of Us whole-genome sequencing data
> Rossen, J., Shi, H., Strober, B.J. et al. (2026)
> Nature Genetics, 58, 67-76
> DOI: [10.1038/s41588-025-02450-5](https://doi.org/10.1038/s41588-025-02450-5)

MultiSuSiE is distributed under the GPL-3.0 license.

## Parameters and Resource Requirements

### Default Resources
- **CPU**: 2 cores
- **Memory**: 8 GB
- **Runtime**: Under a minute for the demo data

### Resource Scaling
- Memory scales with the square of the number of variants and the number of populations (one P x P LD matrix per population). Increase `memory_gb` for large loci.
- The upstream authors note that a `low_memory_mode` exists for large inputs; it is not exposed by this module yet.

## Contributing

To improve this module or report issues:
1. Fork the [WILDS WDL Library repository](https://github.com/getwilds/wilds-wdl-library)
2. Make your changes following WILDS conventions
3. Test thoroughly with the demonstration workflow
4. Submit a pull request with detailed documentation

## Support and Feedback

For questions about this module or to report issues:
- Open an issue in the [WILDS WDL Library repository](https://github.com/getwilds/wilds-wdl-library/issues)
- Contact the Fred Hutch Office of the Chief Data Officer (OCDO) at wilds@fredhutch.org
- See the library's [Contributor Guide](https://github.com/getwilds/wilds-wdl-library/blob/main/.github/CONTRIBUTING.md) for detailed guidelines

## Related Resources

- **[WILDS Docker Library](https://github.com/getwilds/wilds-docker-library)**: Container images used by WDL workflows
- **[SciWiki Documentation](https://sciwiki.fredhutch.org/datascience/wilds_wdl/)**: Comprehensive guide and best practices
- **[WDL Specification](https://openwdl.org/)**: Official WDL language documentation
- **[MultiSuSiE](https://github.com/jordanero/MultiSuSiE)**: Upstream tool repository
