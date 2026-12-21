# ww-gwaslab Module

[![Project Status: Prototype – Useable, some support, open to feedback, unstable API.](https://getwilds.org/badges/badges/prototype.svg)](https://getwilds.org/badges/#prototype)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A WILDS WDL module for standardizing, quality-controlling, and visualizing genome-wide association study (GWAS) summary statistics using [GWASLab](https://cloufield.github.io/gwaslab/).

## Overview

This module wraps GWASLab, a Python toolkit for working with GWAS summary statistics. It provides three tasks: `sumstats_qc`, which loads a summary statistics file, standardizes it, and runs GWASLab's basic quality control checks; `plot_manhattan_qq`, which generates Manhattan and QQ plots from GWASLab-format summary statistics; and `export_sumstats`, which converts the cleaned statistics into a common `SNP`, `A1`, `A2`, `BETA`, `SE` table, the input format of [ww-prscsx](../ww-prscsx/) and [ww-multisusie](../ww-multisusie/). The tasks are designed to be chained together, with the cleaned output of `sumstats_qc` feeding directly into the plotting and export tasks.

## Module Structure

This module is part of the [WILDS WDL Library](https://github.com/getwilds/wilds-wdl-library) and follows the standard WILDS module structure:

- **Main WDL file**: `ww-gwaslab.wdl` - Contains task definitions for the module
- **Scripts**: `gwaslab_qc.py`, `gwaslab_plot.py`, and `gwaslab_export.py` - Python scripts fetched by the tasks at runtime
- **Test workflow**: `testrun.wdl` - Demonstration workflow for testing and examples
- **Documentation**: This README with usage examples and parameter descriptions

## Available Tasks

### `sumstats_qc`

Loads GWAS summary statistics, standardizes variant IDs, chromosomes, positions, alleles, and statistics, normalizes indels, sorts by genomic coordinate, and writes the cleaned result. Variants that fail sanity checks (for example malformed IDs or out-of-range positions) are removed or flagged, and every step is recorded in the log.

Uses the `gwaslab_qc.py` script.

We recommend specific parameters settings if using PRS-CSx downstream:
- `rsid_col` = the rsID column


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
- `rsid_col` (String, optional): Name of the rsID column in the input file (required to export PRS-CSx input with rsIDs)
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

Uses the `gwaslab_plot.py` script.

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

### `export_sumstats`

Converts GWASLab-format summary statistics for one or more populations into tab-delimited tables with the columns `SNP`, `A1`, `A2`, `BETA`, `SE`. This is the input format of [ww-prscsx](../ww-prscsx/) and, read by column name, of [ww-multisusie](../ww-multisusie/). Variants without an ID are dropped.

The two downstream tools differ in how they treat multiple populations, which is controlled by `align_populations`:
- **`align_populations = false` (default, PRS-CSx):** each population is written independently with its own variants, and duplicate IDs are collapsed to the first occurrence. PRS-CSx matches the `SNP` column against the rsIDs in its LD reference, so keep the default `snp_column` of `rsID` and map the rsID column by setting `rsid_col` in `sumstats_qc`.
- **`align_populations = true` (MultiSuSiE):** only variants present in every population are kept, in identical order, because MultiSuSiE needs its summary statistics rows to line up with the LD matrices. Variants are matched by chromosome, position, and allele set, and `BETA` is flipped where a population reports the opposite effect allele from the first population, so every output uses the first population's alleles. Variants that appear more than once within a population are excluded. Strand flips are not resolved, so palindromic (A/T or C/G) variants are assumed to be on the same strand in every population. Any ID is acceptable here, so `snp_column = "SNPID"` works without rsIDs.

**Inputs:**
- `sumstats` (Array[File]): Summary statistics in GWASLab format, one per population, such as the `qc_sumstats` outputs of `sumstats_qc`
- `population_names` (Array[String]): Population names, in the same order as `sumstats`
- `snp_column` (String, default=`rsID`): GWASLab column to write as the `SNP` column: `rsID` or `SNPID`
- `align_populations` (Boolean, default=false): Keep only shared, identically ordered, allele-aligned variants across populations
- `region` (String, optional): Region as `CHR:START-END` (inclusive); all populations are restricted to variants inside it before any alignment, for example to fine-map one locus at a time
- `cpu_cores` (Int, default=1): Number of CPU cores allocated for the task
- `memory_gb` (Int, default=4): Memory allocated for the task in GB
- `docker_image` (String, default=`getwilds/gwaslab:4.2.1`): Docker image to use for this task

**Outputs:**
- `formatted_sumstats` (Array[File]): One `<population>.formatted.tsv` per population, in the same order as the inputs
- `shared_variants` (File, optional): Only when `align_populations` is true. The shared variants (SNP column, `CHR`, `POS`, `EA`, `NEA`) in output row order, useful for subsetting LD matrices to the same variants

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
    snpid_col = "variant_id",
    rsid_col = "rsid",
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

**Preparing input for PRS-CSx and MultiSuSiE from QC'd summary statistics:**
```wdl
# PRS-CSx: each population written independently, keyed by rsID
call gwaslab_tasks.export_sumstats as export_for_prscsx { input:
    sumstats = [eur_qc.qc_sumstats, eas_qc.qc_sumstats],
    population_names = ["EUR", "EAS"]
}

# MultiSuSiE: shared variants only, identically ordered and allele-aligned
call gwaslab_tasks.export_sumstats as export_for_multisusie { input:
    sumstats = [eur_qc.qc_sumstats, eas_qc.qc_sumstats],
    population_names = ["EUR", "EAS"],
    snp_column = "SNPID",
    align_populations = true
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
