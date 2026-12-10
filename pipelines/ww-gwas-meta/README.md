# ww-gwas-meta Pipeline
[![Project Status: Prototype – Useable, some support, open to feedback, unstable API.](https://getwilds.org/badges/badges/prototype.svg)](https://getwilds.org/badges/#prototype)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A WILDS WDL pipeline for multi-ancestry GWAS summary statistics: per-population quality control and plots with GWASLab, followed by METAL meta-analysis, cross-ancestry polygenic prediction with PRS-CSx and statistical fine-mapping with MultiSuSiE.

## Overview

Given GWAS summary statistics from two or more populations, this pipeline cleans and visualizes each population, combines the populations with a METAL fixed-effect meta-analysis, converts the cleaned statistics into the formats that PRS-CSx and MultiSuSiE expect, and runs those tools when their reference inputs are supplied. The tools do not depend on each other, so METAL (discovery), PRS-CSx (genome-wide polygenic prediction), and MultiSuSiE (locus-level fine-mapping) run in parallel after QC.

**Complexity level:** Basic (4 modules).

## Pipeline Structure

This pipeline is part of the [WILDS WDL Library](https://github.com/getwilds/wilds-wdl-library) and combines:

- **ww-gwaslab**: `sumstats_qc`, `plot_manhattan_qq`, and `export_sumstats`
- **ww-metal**: `meta_analysis`
- **ww-prscsx**: `prscsx`
- **ww-multisusie**: `multisusie_rss`

```
scatter over populations:
    sumstats_qc -> plot_manhattan_qq
gather QC'd summary statistics
    -> export_sumstats (independent per population)    -> meta_analysis    [METAL, unless run_metal is false]
    -> export_sumstats (aligned, shared variants only) -> multisusie_rss   [if every population has an LD matrix]
    -> export_sumstats (independent per population)    -> prscsx           [if PRS-CSx reference inputs are given]
```

## Pipeline Steps

1. **Per-population QC and plots** (`ww-gwaslab`): Each population's summary statistics are standardized and quality-controlled, then plotted as a Manhattan and QQ plot.
2. **Alignment for fine-mapping** (`ww-gwaslab`, `export_sumstats` with `align_populations = true`): Keeps only variants present in every population, in identical order, with effect directions aligned to the first population. Always runs, and produces `shared_variants`.
3. **Meta-analysis** (`ww-metal`): Runs by default (set `run_metal` to false to skip). Each population is exported independently, so variants missing from some populations are still analyzed, and METAL matches markers by ID and flips alleles as needed. Uses the inverse-variance (`STDERR`) scheme with heterogeneity statistics.
4. **Polygenic prediction** (`ww-prscsx`): Runs only when `bim_file`, `ref_tarballs`, and `snpinfo_file` are all provided. Each population is exported independently, because PRS-CSx handles its own variant matching against the LD reference.
5. **Fine-mapping** (`ww-multisusie`): Runs only when every population has an `ld_matrix`.

## Module Dependencies

This pipeline imports and uses:
- **ww-gwaslab module**: QC, plots, and conversion of summary statistics to the common `SNP`, `A1`, `A2`, `BETA`, `SE` format
- **ww-metal module**: fixed-effect meta-analysis across populations
- **ww-prscsx module**: cross-ancestry polygenic prediction
- **ww-multisusie module**: multi-ancestry fine-mapping

## Usage

### Requirements

- WDL-compatible workflow executor (Cromwell, miniWDL, Sprocket, etc.)
- Docker/Apptainer support
- Per-population GWAS summary statistics with chromosome, position, alleles, effect size, standard error, and P-value columns
- For PRS-CSx: a PLINK `.bim` file, per-population LD reference tarballs, and the matching SNP information file
- For MultiSuSiE: per-population LD matrices (see below)

### Two-pass workflow for MultiSuSiE

MultiSuSiE needs LD matrices whose rows and columns match the variants in the aligned summary statistics, in the same order. Those variants (`shared_variants`) are only known after QC and alignment. A typical workflow is therefore:

1. Run the pipeline without `ld_matrix` entries. It produces QC'd statistics, plots, `aligned_sumstats`, and `shared_variants`.
2. Compute a locus-specific LD matrix per population over the variants in `shared_variants` (in that row order).
3. Run the pipeline again with the `ld_matrix` entries filled in to perform the fine-mapping. Because MultiSuSiE is locus-level, restrict the input summary statistics to the locus of interest first.

### Input Configuration

Create an inputs JSON file (see [inputs.json](inputs.json) for a full template):

```json
{
  "gwas_meta.populations": [
    {
      "name": "EUR",
      "sumstats": "/path/to/eur_sumstats.tsv.gz",
      "n_gwas": 200000,
      "rsid_col": "rsid",
      "ld_matrix": "/path/to/eur_locus_ld.tsv"
    },
    {
      "name": "EAS",
      "sumstats": "/path/to/eas_sumstats.tsv.gz",
      "n_gwas": 100000,
      "rsid_col": "rsid",
      "ld_matrix": "/path/to/eas_locus_ld.tsv"
    }
  ],
  "gwas_meta.genome_build": "38",
  "gwas_meta.bim_file": "/path/to/target_dataset.bim",
  "gwas_meta.ref_tarballs": ["/path/to/ldblk_1kg_eur.tar.gz", "/path/to/ldblk_1kg_eas.tar.gz"],
  "gwas_meta.snpinfo_file": "/path/to/snpinfo_mult_1kg_hm3"
}
```

### Running the Pipeline

```bash
# Using Cromwell
java -jar cromwell.jar run ww-gwas-meta.wdl --inputs inputs.json

# Using miniWDL
miniwdl run ww-gwas-meta.wdl -i inputs.json

# Using Sprocket
sprocket run ww-gwas-meta.wdl @inputs.json
```

### For Fred Hutch Users

Fred Hutch users can use [PROOF](https://sciwiki.fredhutch.org/datademos/proof-how-to/) to submit this pipeline directly to the on-premise HPC cluster.

## Input Parameters

| Parameter | Description | Type | Required? | Default |
|-----------|-------------|------|-----------|---------|
| `populations` | One entry per population (see PopulationInfo below) | Array[PopulationInfo] | Yes | - |
| `sample_name` | Name for the analysis, used as the PRS-CSx and MultiSuSiE output prefix | String | No | `gwas_meta` |
| `genome_build` | Genome build of the summary statistics: 19, 38, or 99 (unknown) | String | No | `99` |
| `run_metal` | Run the METAL meta-analysis | Boolean | No | true |
| `metal_snp_column` | GWASLab column used as the METAL marker ID (`rsID` or `SNPID`). Marker IDs must match across populations, so prefer `rsID` if your `SNPID` values encode alleles in different orders | String | No | `SNPID` |
| `metal_genomic_control` | Apply genomic control to each population before meta-analysis | Boolean | No | false |
| `prscsx_snp_column` | GWASLab column used as the PRS-CSx SNP column (`rsID` or `SNPID`) | String | No | `rsID` |
| `multisusie_snp_column` | GWASLab column used as the MultiSuSiE variant ID (`rsID` or `SNPID`) | String | No | `SNPID` |
| `bim_file` | PLINK .bim file of the target dataset (PRS-CSx) | File | No | - |
| `ref_tarballs` | PRS-CSx LD reference tarballs, one per population in the same order | Array[File] | No | - |
| `snpinfo_file` | PRS-CSx SNP information file | File | No | - |
| `ref_panel` | PRS-CSx reference panel: `1kg` or `ukbb` | String | No | `1kg` |
| `prscsx_chromosomes` | Comma-separated chromosomes for PRS-CSx (all autosomes if unset, which is slow) | String | No | all |
| `prscsx_phi` | PRS-CSx global shrinkage parameter | Float | No | learned |
| `prscsx_n_iter`, `prscsx_n_burnin` | PRS-CSx MCMC iterations and burn-in (set together) | Int | No | tool default |
| `prscsx_write_meta` | Also write meta-analyzed posterior effects | Boolean | No | true |
| `prscsx_seed` | Random seed for PRS-CSx | Int | No | - |
| `multisusie_rho` | Cross-population effect size correlation | Float | No | 0.75 |
| `multisusie_max_causal_variants` | Maximum number of causal variants (L) | Int | No | 10 |
| `multisusie_mac_threshold` | Minor allele count threshold below which variants are censored | Float | No | 20 |
| `cpu_cores`, `memory_gb` | Resources for the GWASLab tasks | Int | No | 1, 4 |
| `prscsx_cpu_cores`, `prscsx_memory_gb` | Resources for PRS-CSx | Int | No | 4, 16 |
| `multisusie_cpu_cores`, `multisusie_memory_gb` | Resources for MultiSuSiE | Int | No | 2, 8 |

PRS-CSx runs only when `bim_file`, `ref_tarballs`, and `snpinfo_file` are all provided. MultiSuSiE runs only when every population has an `ld_matrix`.

### PopulationInfo Structure

```json
{
  "name": "EUR",
  "sumstats": "/path/to/sumstats.tsv.gz",
  "n_gwas": 200000,
  "snpid_col": "SNPID",
  "rsid_col": "rsid",
  "chrom_col": "CHR",
  "pos_col": "POS",
  "ea_col": "EA",
  "nea_col": "NEA",
  "beta_col": "BETA",
  "se_col": "SE",
  "p_col": "P",
  "eaf_col": "EAF",
  "n_col": "N",
  "ld_matrix": "/path/to/locus_ld.tsv",
  "var_y": 1.0
}
```

- `name`, `sumstats`, and `n_gwas` are required. All other fields are optional.
- Column names default to the GWASLab names (`SNPID`, `CHR`, `POS`, `EA`, `NEA`, `BETA`, `SE`, `P`). `rsid_col` is needed for PRS-CSx, which matches variants by rsID. `eaf_col` and `n_col` are optional.
- When PRS-CSx is used, `name` must be a PRS-CSx population code: `AFR`, `AMR`, `EAS`, `EUR`, or `SAS`.
- `var_y` is the variance of the outcome in that population (default 1.0).

## Output Files

| Output | Description | Source Module |
|--------|-------------|---------------|
| `qc_sumstats` | Cleaned summary statistics per population | ww-gwaslab |
| `qc_logs` | QC logs per population | ww-gwaslab |
| `mqq_plots` | Manhattan and QQ plots per population | ww-gwaslab |
| `aligned_sumstats` | Per-population tables restricted to shared variants, identically ordered | ww-gwaslab |
| `shared_variants` | Shared variants in the row order of `aligned_sumstats`, for building LD matrices | ww-gwaslab |
| `metal_results` | METAL meta-analysis results with effect, standard error, P-value, direction, and heterogeneity (optional) | ww-metal |
| `metal_results_info` | METAL info file describing the result columns (optional) | ww-metal |
| `metal_log` | METAL log including genomic control lambda values (optional) | ww-metal |
| `prscsx_sumstats` | Per-population tables passed to PRS-CSx (optional) | ww-gwaslab |
| `prscsx_posterior_effects` | PRS-CSx posterior SNP effect sizes (optional) | ww-prscsx |
| `prscsx_output_tarball` | Complete PRS-CSx output directory (optional) | ww-prscsx |
| `multisusie_pip` | MultiSuSiE posterior inclusion probabilities and per-population effects (optional) | ww-multisusie |
| `multisusie_credible_sets` | MultiSuSiE credible sets (optional) | ww-multisusie |

## Resource Considerations

- **PRS-CSx** is the most demanding step: 16 GB and 4 cores by default, and running all autosomes is slow. Use `prscsx_chromosomes` to restrict it.
- **MultiSuSiE** memory scales with the square of the number of variants and the number of populations. Keep the locus modest in size or raise `multisusie_memory_gb`.
- The GWASLab steps are light (1 core, 4 GB) and scale with the number of variants.

## Limitations

- METAL assumes a shared effect across populations (fixed effect), which can be unrealistic for diverse ancestries. Check the heterogeneity columns, and consider an ancestry-aware method such as MR-MEGA for many cohorts.
- Variants are matched across populations by chromosome, position, and allele set. Strand flips are not resolved, so palindromic (A/T or C/G) variants are assumed to be on the same strand in every population.
- LD matrices are not computed by this pipeline and must be supplied.
- The pipeline does not call loci or assemble a combined report.

## Pipeline Development

This pipeline is automatically tested as part of the WILDS WDL Library CI/CD pipeline on multiple WDL executors (Cromwell, miniWDL, Sprocket).

## Extending the Pipeline

This pipeline can be extended by:
- Using the METAL results to call lead variants and define loci, so MultiSuSiE can be scattered over loci
- Adding an LD computation step so users do not need to supply LD matrices
- Assembling a combined report of the plots, PRS-CSx effects, and credible sets

## Related WILDS Components

- **ww-gwaslab module**: Summary statistics QC, plots, and export
- **ww-metal module**: METAL meta-analysis
- **ww-prscsx module**: PRS-CSx polygenic prediction
- **ww-multisusie module**: MultiSuSiE fine-mapping

## Testing the Pipeline

The pipeline includes a test workflow that runs with no configuration:

```bash
# Using Cromwell
java -jar cromwell.jar run testrun.wdl

# Using miniWDL
miniwdl run testrun.wdl

# Using Sprocket
sprocket run testrun.wdl
```

The test workflow makes two calls to the pipeline, so that every leg is exercised:

1. **PRS-CSx example data** (chromosome 22, EUR and EAS): downloads the PRS-CSx example summary statistics, bim file, and 1000 Genomes LD reference with `ww-testdata`, converts the statistics to GWASLab format (`convert_sumstats_to_gwaslab`), then runs QC, plots, alignment, METAL, and PRS-CSx.
2. **Synthetic multi-ancestry data** (3 populations, 50 variants, two planted causal variants): generates summary statistics and LD matrices with `ww-testdata`, converts them to GWASLab format, then runs QC, plots, alignment, METAL, and MultiSuSiE. The synthetic variants have ascending positions in the same order as the LD matrices, so the aligned variants match the LD rows without a second pass.

Note that the PRS-CSx data download streams two reference tarballs of about 4.5 GB each, so expect roughly 9 GB of download traffic and a long first run.

## Citation

If you use this pipeline, please cite the tools it runs:

> GWASLab: a Python package for processing and visualizing GWAS summary statistics
> He Y, Koiko M, Shimmori Y, Kamatani Y (2023). Preprint at Jxiv, 2023-5.
> DOI: [10.51094/jxiv.370](https://doi.org/10.51094/jxiv.370)

> METAL: a tool for meta-analysis of genome-wide association scans
> Willer CJ, Li Y, Abecasis GR. (2010). Bioinformatics, 26(17):2190-2191.
> DOI: [10.1093/bioinformatics/btq340](https://doi.org/10.1093/bioinformatics/btq340)

> PRS-CSx: Improving polygenic prediction in ancestrally diverse populations
> Ruan Y, Lin YF, Feng YCA, Chen CY, Lam M, Guo Z, Stanley Global Asia Initiatives, He L, Sawa A, Martin AR, Qin S, Huang H, Ge T. (2022). Nature Genetics, 54:573-580.
> DOI: [10.1038/s41588-022-01054-7](https://doi.org/10.1038/s41588-022-01054-7)

> MultiSuSiE improves multi-ancestry fine-mapping in All of Us whole-genome sequencing data
> Rossen J, Shi H, Strober BJ et al. (2026). Nature Genetics, 58:67-76.
> DOI: [10.1038/s41588-025-02450-5](https://doi.org/10.1038/s41588-025-02450-5)

## Support

For questions, bugs, and/or feature requests, reach out to the Fred Hutch Office of the Chief Data Officer (OCDO) at wilds@fredhutch.org, or open an issue on the [WILDS WDL Library issue tracker](https://github.com/getwilds/wilds-wdl-library/issues).

## Contributing

If you would like to contribute to this WILDS WDL pipeline, please see our [contributing guidelines](https://github.com/getwilds/wilds-wdl-library/blob/main/.github/CONTRIBUTING.md) for more details.

## License

Distributed under the MIT License. See `LICENSE` for details.
