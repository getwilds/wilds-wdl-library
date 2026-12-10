# ww-plink2 Module

[![Project Status: Prototype – Useable, some support, open to feedback, unstable API.](https://getwilds.org/badges/badges/prototype.svg)](https://getwilds.org/badges/#prototype)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A WILDS WDL module for [PLINK 2](https://www.cog-genomics.org/plink/2.0/), a comprehensive toolset for whole-genome association and population genetics analysis.

## Overview

This module wraps common PLINK 2 steps used in GWAS and population structure workflows: converting VCF/BCF files to the PLINK 2 binary format, quality control filtering, summary statistics, LD pruning, principal component analysis, association testing (`--glm`), clumping of association results (`--clump`), converting clumps into loci, and computing LD matrices.

## Module Structure

This module is part of the [WILDS WDL Library](https://github.com/getwilds/wilds-wdl-library) and follows the standard WILDS module structure:

- **Main WDL file**: `ww-plink2.wdl` - Contains task definitions for the module
- **Test workflow**: `testrun.wdl` - Demonstration workflow for testing and examples
- **Manifest**: `module.json` - Module manifest
- **Documentation**: This README with usage examples and parameter descriptions

## Available Tasks

All tasks (except `vcf_to_pgen`) take a PLINK 2 fileset as three separate files (`pgen`, `pvar`, `psam`) and share the resource inputs `cpu_cores` (Int, default=2), `memory_gb` (Int, default=8), and `docker_image` (String, default=`getwilds/plink:2.0.0-b.1.6`).

### `vcf_to_pgen`

Convert a VCF, bgzipped VCF, or BCF file to the PLINK 2 binary fileset format.

**Inputs:**
- `vcf` (File): Input variant file (`.vcf`, `.vcf.gz`, or `.bcf`, detected by extension)
- `output_prefix` (String): Prefix for output files
- `set_missing_var_ids` (Boolean, default=true): Assign `chr:pos:ref:alt` IDs to variants with missing IDs
- `max_alleles` (Int, default=2): Maximum number of alleles per variant
- `double_id` (Boolean, default=false): Use the sample ID as both family ID and individual ID

**Outputs:**
- `pgen`, `pvar`, `psam` (File): PLINK 2 fileset
- `log` (File): PLINK 2 log file

### `qc_filter`

Apply variant and sample QC filters to a PLINK 2 fileset.

**Inputs:**
- `pgen`, `pvar`, `psam` (File): Input fileset
- `output_prefix` (String): Prefix for output files
- `maf` (Float, default=0.01): Minimum minor allele frequency
- `geno` (Float, default=0.05): Maximum per-variant missing call rate
- `mind` (Float, default=0.05): Maximum per-sample missing call rate
- `hwe` (Float, default=0.000001): Hardy-Weinberg p-value threshold (0 disables)

**Outputs:**
- `out_pgen`, `out_pvar`, `out_psam` (File): Filtered PLINK 2 fileset
- `log` (File): PLINK 2 log file

### `summary_stats`

Compute allele frequencies, missingness, and Hardy-Weinberg statistics.

**Inputs:**
- `pgen`, `pvar`, `psam` (File): Input fileset
- `output_prefix` (String): Prefix for output files

**Outputs:**
- `afreq`, `vmiss`, `smiss`, `hardy` (File): Frequency, variant missingness, sample missingness, and HWE reports
- `log` (File): PLINK 2 log file

### `ld_prune`

Identify approximately independent variants with windowed pairwise LD pruning (`--indep-pairwise`).

**Inputs:**
- `pgen`, `pvar`, `psam` (File): Input fileset
- `output_prefix` (String): Prefix for output files
- `window_size` (String, default="50"): Window size in variants (or with a `kb` suffix)
- `step_size` (Int, default=5): Window step in variants
- `r2_threshold` (Float, default=0.2): r^2 pruning threshold

**Outputs:**
- `prune_in` (File): Variant IDs retained
- `prune_out` (File): Variant IDs removed
- `log` (File): PLINK 2 log file

### `pca`

Compute principal components of the genotype matrix.

**Inputs:**
- `pgen`, `pvar`, `psam` (File): Input fileset
- `output_prefix` (String): Prefix for output files
- `extract_variants` (File, optional): Variant ID list to restrict to, typically `prune_in` from `ld_prune`
- `num_pcs` (Int, default=10): Number of principal components

**Outputs:**
- `eigenvec` (File): Sample PC scores
- `eigenval` (File): Eigenvalues
- `log` (File): PLINK 2 log file

### `glm`

Run per-variant association tests with `--glm`. PLINK 2 picks linear or logistic regression from the phenotype type. Covariate rows are hidden from the output so the result files can go straight into `clump`.

**Inputs:**
- `pgen`, `pvar`, `psam` (File): Input fileset
- `pheno_file` (File): Phenotype file with a `#IID` (or `#FID IID`) header
- `pheno_name` (String): Phenotype column name(s) to test, comma-separated
- `covar_file` (File, optional): Covariate file, e.g. `eigenvec` from `pca`
- `covar_names` (String, optional): Covariate columns to use, comma-separated (all columns if omitted)
- `output_prefix` (String): Prefix for output files

**Outputs:**
- `results` (Array[File]): One result file per phenotype (`*.glm.linear` or `*.glm.logistic.hybrid`)
- `log` (File): PLINK 2 log file

### `clump`

Group association results into LD-based clumps around index variants (`--clump`). The genotype fileset is used to compute LD, so it should match the variants in the association files.

**Inputs:**
- `pgen`, `pvar`, `psam` (File): Input fileset
- `assoc_results` (Array[File]): Association result file(s), e.g. `results` from `glm`
- `output_prefix` (String): Prefix for output files
- `p1` (String, default="0.0001"): Index variant p-value ceiling, as text (for example `"5e-8"`); a String because WDL writes small Float values such as 5e-8 as `0.000000`
- `p2` (String, default="0.01"): Secondary p-value threshold for clump members
- `r2` (Float, default=0.5): LD r^2 threshold
- `kb` (Int, default=250): Clump radius in kb
- `id_field` (String, default="ID"): Variant ID column name
- `p_field` (String, default="P"): p-value column name
- `test` (String, default="ADD"): TEST column value to keep
- `allow_overlap` (Boolean, default=false): Let non-index variants join multiple clumps
- `unphased` (Boolean, default=false): Use unphased r^2

**Outputs:**
- `clumps` (File): Clump report, one row per index variant (empty if none pass `p1`)
- `log` (File): PLINK 2 log file

### `clumps_to_loci`

Turn the index variants of a clump report into genomic loci: a fixed window around each index variant, with overlapping windows on the same chromosome merged. Use it to fine-map each locus separately.

**Inputs:**
- `clumps` (File): Clump report from `clump` (needs `#CHROM` and `POS` columns)
- `window_kb` (Int, default=250): Window radius in kilobases around each index variant
- `docker_image` (String, default=`getwilds/plink:2.0.0-b.1.6`): Needs awk and sort

**Outputs:**
- `loci` (Array[String]): Loci as `CHR:START-END` (chromosome without a `chr` prefix, inclusive positions), sorted by position; empty if the report has no index variants
- `loci_file` (File): The same loci, one per line

### `ld_matrix`

Compute a square signed-correlation LD matrix for a list of variants from a reference panel, with correlations coded relative to the effect alleles you give and rows in the order you give. This is the LD input that fine-mapping tools such as MultiSuSiE need, because their LD rows must line up with the summary statistics.

PLINK 2 reports the sign of `r` relative to the major alleles unless told otherwise, and it cannot change reference alleles in the same run as `--r-unphased`. The task therefore runs in two steps: it first writes the requested variants with REF set to the effect allele, then computes `r` with `ref-based`. This was checked against a direct correlation of effect-allele dosages (agreement to within 5e-7, including variants whose alleles were flipped).

**Inputs:**
- `pgen`, `pvar`, `psam` (File): PLINK 2 reference panel; variant IDs must match `variants_file`
- `variants_file` (File): Tab-delimited file with a header row and the columns variant ID, CHR, POS, effect allele, other allele (for example the `shared_variants` output of `ww-gwaslab` `export_sumstats`). The row order sets the matrix order
- `output_prefix` (String): Prefix for output files
- `zero_monomorphic` (Boolean, default=false): Set the undefined correlations of variants with no variation in the panel to 0 (1 on the diagonal), and report how many; if false, the task fails when any exist
- `cpu_cores` (Int, default=2), `memory_gb` (Int, default=8), `docker_image` (String, default=`getwilds/plink:2.0.0-b.1.6`)

**Outputs:**
- `ld_matrix` (File): Tab-delimited square matrix with no header
- `variant_ids` (File): Variant IDs in matrix row and column order
- `log` (File): PLINK 2 log file

The task fails with a message if a variant is missing from the panel, if an effect allele is neither REF nor ALT in the panel, or if the panel order differs from the order of `variants_file`.

## Usage as a Module

### Importing into Your Workflow

```wdl
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-plink2/ww-plink2.wdl" as plink2_tasks

workflow my_gwas_prep {
  input {
    File vcf
  }

  call plink2_tasks.vcf_to_pgen { input:
      vcf = vcf,
      output_prefix = "cohort"
  }

  call plink2_tasks.qc_filter { input:
      pgen = vcf_to_pgen.pgen,
      pvar = vcf_to_pgen.pvar,
      psam = vcf_to_pgen.psam,
      output_prefix = "cohort.qc"
  }

  call plink2_tasks.ld_prune { input:
      pgen = qc_filter.out_pgen,
      pvar = qc_filter.out_pvar,
      psam = qc_filter.out_psam,
      output_prefix = "cohort.qc"
  }

  call plink2_tasks.pca { input:
      pgen = qc_filter.out_pgen,
      pvar = qc_filter.out_pvar,
      psam = qc_filter.out_psam,
      extract_variants = ld_prune.prune_in,
      output_prefix = "cohort.qc"
  }

  output {
    File eigenvec = pca.eigenvec
    File eigenval = pca.eigenval
  }
}
```

### Integration Examples

This module integrates with other WILDS components:
- **ww-testdata**: Automatic provisioning of test data for demonstrations
- **ww-glimpse2**: Imputed VCFs can be converted with `vcf_to_pgen` for downstream association analysis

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
1. Downloads a 2 Mb region of chr1 from the 1000 Genomes high-coverage panel using `ww-testdata`
2. Converts it to PLINK 2 format and applies QC filters
3. Computes summary statistics, LD prunes, and runs a 5-PC PCA
4. Generates a synthetic random phenotype (the test panel has none), runs `glm` using PC1 and PC2 as covariates, and clumps the results. Because the phenotype is noise, the clump report is expected to be empty or nearly so; this checks the wiring, not biology
5. Converts the clumps to loci with `clumps_to_loci`, and computes an LD matrix for the first 200 variants with `ld_matrix`, using the reference allele as the effect allele for every second variant

## Docker Container

This module uses the `getwilds/plink:2.0.0-b.1.6` container image, which includes PLINK 2.0.0-b.1.6 (the `plink2` binary). See the [WILDS Docker Library](https://github.com/getwilds/wilds-docker-library) for the Dockerfile.

## Citation

If you use PLINK 2 in your work, please cite:

> Second-generation PLINK: rising to the challenge of larger and richer datasets
> Chang CC, Chow CC, Tellier LC, Vattikuti S, Purcell SM, Lee JJ (2015)
> GigaScience, 4:7
> DOI: [10.1186/s13742-015-0047-8](https://doi.org/10.1186/s13742-015-0047-8)

## Parameters and Resource Requirements

### Default Resources
- **CPU**: 2 cores
- **Memory**: 8 GB
- **Runtime**: A few minutes for the demo data

### Resource Scaling
- `cpu_cores`: PLINK 2 scales well across threads; increase for large cohorts
- `memory_gb`: Passed to PLINK 2 via `--memory`; increase for biobank-scale data

## Contributing

To improve this module or report issues:
1. Fork the [WILDS WDL Library repository](https://github.com/getwilds/wilds-wdl-library)
2. Make your changes following WILDS conventions
3. Test thoroughly with the demonstration workflow
4. Submit a pull request with detailed documentation

## Support and Feedback

- Open an issue in the [WILDS WDL Library repository](https://github.com/getwilds/wilds-wdl-library/issues)
- Contact the Fred Hutch Office of the Chief Data Officer (OCDO) at wilds@fredhutch.org
- See the library's [Contributor Guide](https://github.com/getwilds/wilds-wdl-library/blob/main/.github/CONTRIBUTING.md) for detailed guidelines

## Related Resources

- **[WILDS Docker Library](https://github.com/getwilds/wilds-docker-library)**: Container images used by WDL workflows
- **[WILDS Documentation](https://getwilds.org/)**: Comprehensive guides and best practices
- **[PLINK 2 Documentation](https://www.cog-genomics.org/plink/2.0/)**: Official tool documentation
