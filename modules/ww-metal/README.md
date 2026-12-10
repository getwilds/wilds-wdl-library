# ww-metal Module

[![Project Status: Prototype – Useable, some support, open to feedback, unstable API.](https://getwilds.org/badges/badges/prototype.svg)](https://getwilds.org/badges/#prototype)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A WILDS WDL module for meta-analysis of genome-wide association study (GWAS) summary statistics using [METAL](https://github.com/statgen/METAL).

## Overview

METAL combines association results (effect sizes, standard errors, p-values, and sample sizes) from multiple GWAS into a single set of meta-analysis statistics, without needing access to individual-level genotypes. This module wraps METAL in a single task that builds the METAL command script from typed WDL inputs, so no hand-written script is required.

## Module Structure

This module is part of the [WILDS WDL Library](https://github.com/getwilds/wilds-wdl-library) and follows the standard WILDS module structure:

- **Main WDL file**: `ww-metal.wdl` - Contains task definitions for the module
- **Test workflow**: `testrun.wdl` - Demonstration workflow for testing and examples
- **Documentation**: This README with usage examples and parameter descriptions

## Available Tasks

### `meta_analysis`

Combine GWAS summary statistics from multiple studies using METAL.

**Inputs:**
- `input_files` (Array[File]): GWAS summary statistics files, one per study (plain text or gzipped, with a header row)
- `output_prefix` (String, default="metal_results"): Prefix for output files; METAL appends `1` and the `.tbl` suffix
- `scheme` (String, default="STDERR"): `STDERR` (inverse-variance weighted effect sizes) or `SAMPLESIZE` (sample-size weighted p-values)
- `separator` (String, default="TAB"): Column separator in the input files (`TAB`, `WHITESPACE`, `COMMA`, `SPACE`, or `SEMICOLON`)
- `marker_column` (String, default="MarkerName"): Header of the marker identifier column
- `allele1_column` (String, default="Allele1"): Header of the effect allele column
- `allele2_column` (String, default="Allele2"): Header of the other allele column
- `effect_column` (String, default="Beta"): Header of the effect size column
- `stderr_column` (String, default="SE"): Header of the standard error column
- `pvalue_column` (String, default="P"): Header of the p-value column
- `weight_column` (String?): Header of the per-marker sample size column (required for the `SAMPLESIZE` scheme)
- `freq_column` (String?): Header of the effect allele frequency column; if set, average and min/max frequency are reported
- `genomic_control` (Boolean, default=false): Apply genomic control correction to each input study
- `heterogeneity` (Boolean, default=true): Also compute heterogeneity statistics (Q test and I-squared)
- `cpu_cores` (Int, default=1): Number of CPU cores allocated for the task (METAL is single-threaded)
- `memory_gb` (Int, default=4): Memory allocated for the task in GB
- `docker_image` (String, default=`getwilds/metal:2020-05-05`): Docker image to use for this task

**Outputs:**
- `meta_results` (File): Tab-delimited meta-analysis results with one row per marker
- `meta_results_info` (File): METAL info file describing the inputs and settings used
- `metal_log` (File): METAL standard output log, including genomic control lambda values

## Usage as a Module

### Importing into Your Workflow

```wdl
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-metal/ww-metal.wdl" as metal_tasks

workflow my_meta_analysis {
  input {
    Array[File] study_files
  }

  call metal_tasks.meta_analysis { input:
      input_files = study_files,
      output_prefix = "my_trait"
  }

  output {
    File results = meta_analysis.meta_results
  }
}
```

### Advanced Usage Examples

**Sample-size weighted analysis with custom column names:**
```wdl
call metal_tasks.meta_analysis { input:
    input_files = study_files,
    scheme = "SAMPLESIZE",
    marker_column = "SNP",
    allele1_column = "A1",
    allele2_column = "A2",
    effect_column = "OR",
    pvalue_column = "PVAL",
    weight_column = "N"
}
```

**Genomic control with frequency summaries:**
```wdl
call metal_tasks.meta_analysis { input:
    input_files = study_files,
    genomic_control = true,
    freq_column = "Freq1"
}
```

### Integration Examples

This module integrates with other WILDS components:
- **ww-testdata**: Provides synthetic GWAS summary statistics (`generate_metal_gwas_data`) for demonstrations
- **Other WILDS modules**: Can be used downstream of association testing steps that produce per-study summary statistics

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
1. Generates three synthetic GWAS summary statistics files using `ww-testdata`
2. Runs an inverse-variance weighted meta-analysis with genomic control and heterogeneity statistics
3. Produces a results table with one row per marker

## Docker Container

This module uses the `getwilds/metal:2020-05-05` container image, which includes:
- METAL (release 2020-05-05), built from source
- zlib for reading gzipped input files

METAL uses date-based release versions rather than semantic version numbers. The image is built for both `linux/amd64` and `linux/arm64`.

## Citation

If you use METAL in your research, please cite:

> METAL: fast and efficient meta-analysis of genomewide association scans
> Willer CJ, Li Y, Abecasis GR (2010)
> Bioinformatics, 26(17), 2190-2191
> DOI: [10.1093/bioinformatics/btq340](https://doi.org/10.1093/bioinformatics/btq340)

## Parameters and Resource Requirements

### Default Resources
- **CPU**: 1 core
- **Memory**: 4 GB
- **Runtime**: Under a minute for the demo data

### Resource Scaling
- `cpu_cores`: METAL is single-threaded, so increasing this has no effect on speed
- `memory_gb`: Scale up for studies with millions of markers (genome-wide imputed data)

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
- **[WILDS Documentation](https://getwilds.org/)**: Comprehensive guides and best practices
- **[METAL](https://github.com/statgen/METAL)**: Upstream METAL source and documentation
