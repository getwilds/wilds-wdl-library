# ww-gwaslab Module

[![Project Status: Prototype – Useable, some support, open to feedback, unstable API.](https://getwilds.org/badges/badges/prototype.svg)](https://getwilds.org/badges/#prototype)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A WILDS WDL module for standardizing, quality-controlling, and visualizing genome-wide association study (GWAS) summary statistics using [GWASLab](https://cloufield.github.io/gwaslab/).

## Overview

This module wraps GWASLab, a Python toolkit for working with GWAS summary statistics. It provides two tasks: `sumstats_qc`, which loads a summary statistics file, standardizes it, and runs GWASLab's basic quality control checks, and `plot_manhattan_qq`, which generates Manhattan and QQ plots from GWASLab-format summary statistics. The tasks are designed to be chained together, with the cleaned output of `sumstats_qc` feeding directly into `plot_manhattan_qq`.

## Module Structure

This module is part of the [WILDS WDL Library](https://github.com/getwilds/wilds-wdl-library) and follows the standard WILDS module structure:

- **Main WDL file**: `ww-gwaslab.wdl` - Contains task definitions for the module
- **Scripts**: `gwaslab_qc.py` and `gwaslab_plot.py` - Python scripts fetched by the tasks at runtime
- **Test workflow**: `testrun.wdl` - Demonstration workflow for testing and examples
- **Documentation**: This README with usage examples and parameter descriptions

## Available Tasks

### `sumstats_qc`

Loads GWAS summary statistics, standardizes variant IDs, chromosomes, positions, alleles, and statistics, normalizes indels, sorts by genomic coordinate, and writes the cleaned result. Variants that fail sanity checks (for example malformed IDs or out-of-range positions) are removed or flagged, and every step is recorded in the log.

**Inputs:**
- `sumstats` (File): GWAS summary statistics file (delimited text, optionally gzip-compressed) with a header row
- `sample_name` (String): Name identifier for the summary statistics, used as the output file prefix
- `genome_build` (String, default=`99`): Genome build: `19` (GRCh37/hg19), `38` (GRCh38/hg38), or `99` (unknown)
- `snpid_col` (String, default=`SNPID`): Name of the variant ID column in the input file
- `chrom_col` (String, default=`CHR`): Name of the chromosome column in the input file
- `pos_col` (String, default=`POS`): Name of the base-pair position column in the input file
- `ea_col` (String, default=`EA`): Name of the effect allele column in the input file
- `nea_col` (String, default=`NEA`): Name of the non-effect allele column in the input file
- `beta_col` (String, default=`BETA`): Name of the effect size column in the input file
- `se_col` (String, default=`SE`): Name of the standard error column in the input file
- `p_col` (String, default=`P`): Name of the P-value column in the input file
- `eaf_col` (String, optional): Name of the effect allele frequency column in the input file
- `n_col` (String, optional): Name of the sample size column in the input file
- `cpu_cores` (Int, default=1): Number of CPU cores allocated for the task
- `memory_gb` (Int, default=4): Memory allocated for the task in GB
- `docker_image` (String, default=`getwilds/gwaslab:4.2.1`): Docker image to use for this task

**Outputs:**
- `qc_sumstats` (File): Cleaned summary statistics in GWASLab format (tab-delimited, gzip-compressed) with an added `STATUS` column
- `qc_log` (File): GWASLab processing log describing every QC step and the number of variants affected

### `plot_manhattan_qq`

Generates a Manhattan plot, a QQ plot, or both side by side from GWASLab-format summary statistics.

**Inputs:**
- `sumstats` (File): Summary statistics in GWASLab format, such as the `qc_sumstats` output of `sumstats_qc`
- `sample_name` (String): Name identifier for the summary statistics, used as the output file prefix
- `genome_build` (String, default=`99`): Genome build: `19`, `38`, or `99`
- `plot_mode` (String, default=`mqq`): Plot type: `mqq` (Manhattan and QQ), `m` (Manhattan only), or `qq` (QQ only)
- `significance_level` (String, default=`5e-8`): Genome-wide significance P-value threshold drawn on the Manhattan plot, in decimal or scientific notation (a String is used because WDL Float formatting would truncate small values to 0)
- `dpi` (Int, default=150): Resolution of the output image in dots per inch
- `cpu_cores` (Int, default=1): Number of CPU cores allocated for the task
- `memory_gb` (Int, default=4): Memory allocated for the task in GB
- `docker_image` (String, default=`getwilds/gwaslab:4.2.1`): Docker image to use for this task

**Outputs:**
- `plot` (File): PNG image named `<sample_name>.<plot_mode>.png`

## Usage as a Module

### Importing into Your Workflow

```wdl
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-gwaslab/ww-gwaslab.wdl" as gwaslab_tasks

struct GwasSample {
    String name
    File sumstats
    String genome_build
}

workflow my_gwas_pipeline {
  input {
    Array[GwasSample] samples
  }

  scatter (sample in samples) {
    call gwaslab_tasks.sumstats_qc { input:
        sumstats = sample.sumstats,
        sample_name = sample.name,
        genome_build = sample.genome_build
    }

    call gwaslab_tasks.plot_manhattan_qq { input:
        sumstats = sumstats_qc.qc_sumstats,
        sample_name = sample.name,
        genome_build = sample.genome_build
    }
  }

  output {
    Array[File] qc_sumstats = sumstats_qc.qc_sumstats
    Array[File] plots = plot_manhattan_qq.plot
  }
}
```

### Advanced Usage Examples

**Input with non-default column names:**
```wdl
call gwaslab_tasks.sumstats_qc { input:
    sumstats = my_sumstats,
    sample_name = "my_trait",
    genome_build = "38",
    snpid_col = "rsid",
    chrom_col = "chromosome",
    pos_col = "base_pair_location",
    ea_col = "effect_allele",
    nea_col = "other_allele",
    beta_col = "beta",
    se_col = "standard_error",
    p_col = "p_value",
    eaf_col = "effect_allele_frequency",
    n_col = "n"
}
```

**Manhattan plot only, with a custom significance threshold and resource allocation:**
```wdl
call gwaslab_tasks.plot_manhattan_qq { input:
    sumstats = sumstats_qc.qc_sumstats,
    sample_name = "my_trait",
    genome_build = "38",
    plot_mode = "m",
    significance_level = "5e-9",
    memory_gb = 16
}
```

### Integration Examples

This module integrates with other WILDS components:
- **ww-testdata**: Automatic provisioning of example summary statistics via `download_gwaslab_test_data`
- **Other WILDS modules**: The cleaned summary statistics can feed downstream fine-mapping, colocalization, or polygenic score workflows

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
1. Downloads a small example GWAS summary statistics file using `ww-testdata`
2. Standardizes and quality-controls it with `sumstats_qc`
3. Generates a combined Manhattan and QQ plot from the cleaned result with `plot_manhattan_qq`

## Docker Container

This module uses the `getwilds/gwaslab:4.2.1` container image, which includes:
- GWASLab 4.2.1
- Python 3.12 with GWASLab's dependency stack (pandas, numpy, scipy, matplotlib, seaborn, pysam, and others)

The image is maintained in the [WILDS Docker Library](https://github.com/getwilds/wilds-docker-library/tree/main/gwaslab).

## Citation

If you use this module, please cite GWASLab:

> GWASLab: a Python package for processing and visualizing GWAS summary statistics
> He Y, Koiko M, Shimmori Y, Kamatani Y (2023)
> Preprint at Jxiv, 2023-5
> DOI: [10.51094/jxiv.370](https://doi.org/10.51094/jxiv.370)

GWASLab is licensed under GPL-3.0. This module only invokes it inside a container and does not redistribute its code.

## Parameters and Resource Requirements

### Default Resources
- **CPU**: 1 core
- **Memory**: 4 GB
- **Runtime**: Under 1 minute per task for the demo data

### Resource Scaling
- `memory_gb`: Full-size GWAS summary statistics (millions of variants) are held in memory as a data frame, so increase memory (for example 16 to 32 GB) for large files
- `cpu_cores`: GWASLab's QC and plotting steps are largely single-threaded, so extra cores give little benefit

### Notes
- Set `genome_build` accurately when known. Build `99` (unknown) is fine for QC and plotting, but steps that depend on coordinates will not be meaningful.
- This module does not yet cover steps that need large external reference files (for example harmonization against a reference genome or reference VCF).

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

- **[GWASLab Documentation](https://cloufield.github.io/gwaslab/)**: Official GWASLab documentation
- **[WILDS Docker Library](https://github.com/getwilds/wilds-docker-library)**: Container images used by WILDS WDL workflows
- **[WILDS Documentation](https://getwilds.org/)**: Comprehensive guides and best practices
- **[WDL Specification](https://openwdl.org/)**: Official WDL language documentation
