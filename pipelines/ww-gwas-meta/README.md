# ww-gwas-meta Pipeline
[![Project Status: Prototype – Useable, some support, open to feedback, unstable API.](https://getwilds.org/badges/badges/prototype.svg)](https://getwilds.org/badges/#prototype)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A WILDS WDL pipeline for multi-ancestry GWAS summary statistics: per-population quality control and plots with GWASLab, followed by METAL meta-analysis, PLINK 2 clumping of the results into loci, cross-ancestry polygenic prediction with PRS-CSx and statistical fine-mapping with MultiSuSiE.

## Overview

Given GWAS summary statistics from two or more populations, this pipeline cleans and visualizes each population, combines the populations with a METAL fixed-effect meta-analysis, clumps the meta-analysis results into independent loci with PLINK 2 (when a reference panel is supplied), and fine-maps each locus with MultiSuSiE using LD computed from per-population reference panels. PRS-CSx polygenic prediction runs in parallel when its reference inputs are supplied. METAL, clumping, and MultiSuSiE are chained: each locus is defined from the METAL results and fine-mapped across all populations.

**Complexity level:** Intermediate (5 modules).

## Pipeline Structure

This pipeline is part of the [WILDS WDL Library](https://github.com/getwilds/wilds-wdl-library) and combines:

- **ww-gwaslab**: `sumstats_qc`, `plot_manhattan_qq`, and `export_sumstats`
- **ww-metal**: `meta_analysis`
- **ww-plink2**: `clump`, `clumps_to_loci`, and `ld_matrix`
- **ww-prscsx**: `prscsx`
- **ww-multisusie**: `multisusie_rss`

```
scatter over populations:
    sumstats_qc -> plot_manhattan_qq
gather QC'd summary statistics
    -> export_sumstats (independent per population) -> meta_analysis -> clump -> clumps_to_loci   [METAL unless run_metal is false; clump needs a reference panel]
         scatter over loci (only if every population has an LD reference panel):
             export_sumstats (region = locus, aligned) -> ld_matrix per population -> multisusie_rss
    -> export_sumstats (independent per population) -> prscsx                                     [if PRS-CSx reference inputs are given]
```

## Pipeline Steps

1. **Per-population QC and plots** (`ww-gwaslab`): Each population's summary statistics are standardized and quality-controlled, then plotted as a Manhattan and QQ plot.
2. **Meta-analysis** (`ww-metal`): Runs by default (set `run_metal` to false to skip). Each population is exported independently, so variants missing from some populations are still analyzed, and METAL matches markers by ID and flips alleles as needed. Uses the inverse-variance (`STDERR`) scheme with heterogeneity statistics.
3. **Clumping** (`ww-plink2`, `clump`): Runs only when METAL ran and `clump_pgen`, `clump_pvar`, and `clump_psam` are all provided. Groups the METAL results into independent index variants and their LD neighbors.
4. **Loci** (`ww-plink2`, `clumps_to_loci`): Turns each index variant into a window of `locus_window_kb` on either side, and merges overlapping windows into one locus.
5. **Fine-mapping** (`ww-gwaslab`, `ww-plink2`, `ww-multisusie`): Runs only when clumping ran and every population has an LD reference panel (`ld_pgen`, `ld_pvar`, `ld_psam`). For each locus: the populations are restricted to the locus and to the same allele-aligned variants in identical order (`export_sumstats` with `region` and `align_populations`), a per-population LD matrix is computed from that population's panel for exactly those variants (`ld_matrix`), and `multisusie_rss` fine-maps the locus.
6. **Polygenic prediction** (`ww-prscsx`): Runs only when `bim_file`, `ref_tarballs`, and `snpinfo_file` are all provided. Each population is exported independently, because PRS-CSx handles its own variant matching against the LD reference.

## Module Dependencies

This pipeline imports and uses:
- **ww-gwaslab module**: QC, plots, and conversion of summary statistics to the common `SNP`, `A1`, `A2`, `BETA`, `SE` format
- **ww-metal module**: fixed-effect meta-analysis across populations
- **ww-plink2 module**: clumping of the meta-analysis results, loci definition, and LD matrices
- **ww-prscsx module**: cross-ancestry polygenic prediction
- **ww-multisusie module**: multi-ancestry fine-mapping

## Usage

### Requirements

- WDL-compatible workflow executor (Cromwell, miniWDL, Sprocket, etc.)
- Docker/Apptainer support
- Per-population GWAS summary statistics with chromosome, position, alleles, effect size, standard error, and P-value columns
- For PRS-CSx: a PLINK `.bim` file, per-population LD reference tarballs, and the matching SNP information file
- For clumping and MultiSuSiE: a PLINK 2 genotype reference panel (`pgen`, `pvar`, `psam`) for clumping, and one per population, ideally matched to that population's ancestry, for LD. Variant IDs in the panels must match the variant IDs of the summary statistics (see `metal_snp_column` and `multisusie_snp_column`)

### Variant IDs and reference panels

Clumping and LD are computed from genotype reference panels, so the variant IDs in the panels must match the summary statistics. For clumping, the panel's variant IDs must match the METAL marker IDs (`metal_snp_column`). For MultiSuSiE, each population's panel IDs must match `multisusie_snp_column`, and every variant of a locus must be present in every panel, or the `ld_matrix` task fails with a message naming the missing variants. Variants with no variation in a panel have an undefined correlation, which is set to 0 by default (`ld_zero_monomorphic`).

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
      "ld_pgen": "/path/to/eur_reference.pgen",
      "ld_pvar": "/path/to/eur_reference.pvar",
      "ld_psam": "/path/to/eur_reference.psam"
    },
    {
      "name": "EAS",
      "sumstats": "/path/to/eas_sumstats.tsv.gz",
      "n_gwas": 100000,
      "rsid_col": "rsid",
      "ld_pgen": "/path/to/eas_reference.pgen",
      "ld_pvar": "/path/to/eas_reference.pvar",
      "ld_psam": "/path/to/eas_reference.psam"
    }
  ],
  "gwas_meta.genome_build": "38",
  "gwas_meta.clump_pgen": "/path/to/clumping_reference.pgen",
  "gwas_meta.clump_pvar": "/path/to/clumping_reference.pvar",
  "gwas_meta.clump_psam": "/path/to/clumping_reference.psam",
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
| `clump_pgen`, `clump_pvar`, `clump_psam` | PLINK 2 reference panel for clumping the METAL results. Clumping runs only when all three are provided, and the panel's variant IDs must match the METAL marker IDs (see `metal_snp_column`) | File | No | - |
| `clump_p1`, `clump_p2` | Clumping index variant and secondary p-value thresholds, given as text because WDL writes small Float values such as 5e-8 as 0.000000 | String | No | `5e-8`, `0.01` |
| `clump_r2`, `clump_kb` | Clumping LD r^2 threshold and radius in kilobases | Float, Int | No | 0.5, 250 |
| `prscsx_snp_column` | GWASLab column used as the PRS-CSx SNP column (`rsID` or `SNPID`) | String | No | `rsID` |
| `locus_window_kb` | Radius in kilobases around each clumped index variant that defines a locus for MultiSuSiE; overlapping windows are merged | Int | No | 250 |
| `multisusie_snp_column` | GWASLab column used as the MultiSuSiE variant ID (`rsID` or `SNPID`); must match the variant IDs of every population's LD panel | String | No | `SNPID` |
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
| `ld_zero_monomorphic` | Give variants with no variation in an LD panel zero correlation with all others instead of failing | Boolean | No | true |
| `ld_cpu_cores`, `ld_memory_gb` | Resources for each LD matrix calculation | Int | No | 2, 8 |
| `multisusie_cpu_cores`, `multisusie_memory_gb` | Resources for MultiSuSiE | Int | No | 2, 8 |

PRS-CSx runs only when `bim_file`, `ref_tarballs`, and `snpinfo_file` are all provided. MultiSuSiE runs only when clumping ran and every population has `ld_pgen`, `ld_pvar`, and `ld_psam`.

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
  "ld_pgen": "/path/to/eur_reference.pgen",
  "ld_pvar": "/path/to/eur_reference.pvar",
  "ld_psam": "/path/to/eur_reference.psam",
  "var_y": 1.0
}
```

- `name`, `sumstats`, and `n_gwas` are required. All other fields are optional.
- Column names default to the GWASLab names (`SNPID`, `CHR`, `POS`, `EA`, `NEA`, `BETA`, `SE`, `P`). `rsid_col` is needed for PRS-CSx, which matches variants by rsID. `eaf_col` and `n_col` are optional.
- When PRS-CSx is used, `name` must be a PRS-CSx population code: `AFR`, `AMR`, `EAS`, `EUR`, or `SAS`.
- `ld_pgen`, `ld_pvar`, and `ld_psam` are the PLINK 2 reference panel used to compute that population's LD for MultiSuSiE. They are needed for every population, or MultiSuSiE does not run.
- `var_y` is the variance of the outcome in that population (default 1.0).

## Output Files

| Output | Description | Source Module |
|--------|-------------|---------------|
| `qc_sumstats` | Cleaned summary statistics per population | ww-gwaslab |
| `qc_logs` | QC logs per population | ww-gwaslab |
| `mqq_plots` | Manhattan and QQ plots per population | ww-gwaslab |
| `metal_results` | METAL meta-analysis results with effect, standard error, P-value, direction, and heterogeneity (optional) | ww-metal |
| `metal_results_info` | METAL info file describing the result columns (optional) | ww-metal |
| `metal_log` | METAL log including genomic control lambda values (optional) | ww-metal |
| `clumps` | PLINK 2 clump report of independent index variants from the METAL results (optional) | ww-plink2 |
| `prscsx_sumstats` | Per-population tables passed to PRS-CSx (optional) | ww-gwaslab |
| `prscsx_posterior_effects` | PRS-CSx posterior SNP effect sizes (optional) | ww-prscsx |
| `prscsx_output_tarball` | Complete PRS-CSx output directory (optional) | ww-prscsx |
| `loci` | Loci (`CHR:START-END`) defined around the clumped index variants (optional) | ww-plink2 |
| `multisusie_pip` | MultiSuSiE posterior inclusion probabilities and per-population effects, one file per locus in the order of `loci` (optional) | ww-multisusie |
| `multisusie_credible_sets` | MultiSuSiE credible sets, one file per locus in the order of `loci` (optional) | ww-multisusie |

## Resource Considerations

- **PRS-CSx** is the most demanding step: 16 GB and 4 cores by default, and running all autosomes is slow. Use `prscsx_chromosomes` to restrict it.
- **MultiSuSiE** and the **LD matrices** scale with the square of the number of variants in a locus and with the number of populations. Loci come from `locus_window_kb`, so on dense reference panels a smaller window keeps loci tractable; raise `ld_memory_gb` and `multisusie_memory_gb` for large loci.
- The GWASLab steps are light (1 core, 4 GB) and scale with the number of variants.

## Limitations

- Clumping and LD come from genotype reference panels, which must have variant IDs matching the summary statistics and ideally the ancestry of each population. The LD matrix step fails if a locus variant is missing from a panel, and variants with no variation in a panel are given zero correlation.
- MultiSuSiE needs statistics that are consistent with the LD matrix, so the summary statistics and the reference panel should come from similar populations.
- The locus window is fixed (`locus_window_kb`), and loci are defined only from the METAL results.
- METAL assumes a shared effect across populations (fixed effect), which can be unrealistic for diverse ancestries. Check the heterogeneity columns, and consider an ancestry-aware method such as MR-MEGA for many cohorts.
- Variants are matched across populations by chromosome, position, and allele set. Strand flips are not resolved, so palindromic (A/T or C/G) variants are assumed to be on the same strand in every population.
- The pipeline does not assemble a combined report.

## Pipeline Development

This pipeline is automatically tested as part of the WILDS WDL Library CI/CD pipeline on multiple WDL executors (Cromwell, miniWDL, Sprocket).

## Extending the Pipeline

This pipeline can be extended by:
- Defining loci in other ways than a fixed window around clumped index variants
- Restricting each locus to variants present in every LD panel, instead of failing when one is missing
- Assembling a combined report of the plots, PRS-CSx effects, and credible sets

## Related WILDS Components

- **ww-gwaslab module**: Summary statistics QC, plots, and export
- **ww-metal module**: METAL meta-analysis
- **ww-plink2 module**: Clumping, loci, and LD matrices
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

1. **PRS-CSx example data** (chromosome 22, EUR and EAS): downloads the PRS-CSx example summary statistics, bim file, and 1000 Genomes LD reference with `ww-testdata`, converts the statistics to GWASLab format (`convert_sumstats_to_gwaslab`), then runs QC, plots, METAL, and PRS-CSx.
2. **Locus workflow on a 1000 Genomes panel** (chromosome 1, first 2 Mb, 45,273 variants): downloads the panel and converts it to PLINK 2 format, simulates per-population statistics from its genotypes with three planted signals (`simulate_gwas_from_pgen`), then runs QC, plots, METAL, clumping, locus definition, per-locus LD matrices, and MultiSuSiE. The same panel stands in for the LD reference of both populations. Two of the three planted signals reach genome-wide significance, giving two loci, and in both of them a MultiSuSiE credible set contains the planted variant.

Note that the PRS-CSx data download streams two reference tarballs of about 4.5 GB each, so expect roughly 9 GB of download traffic and a long first run.

## Citation

If you use this pipeline, please cite the tools it runs:

> GWASLab: a Python package for processing and visualizing GWAS summary statistics
> He Y, Koiko M, Shimmori Y, Kamatani Y (2023). Preprint at Jxiv, 2023-5.
> DOI: [10.51094/jxiv.370](https://doi.org/10.51094/jxiv.370)

> METAL: a tool for meta-analysis of genome-wide association scans
> Willer CJ, Li Y, Abecasis GR. (2010). Bioinformatics, 26(17):2190-2191.
> DOI: [10.1093/bioinformatics/btq340](https://doi.org/10.1093/bioinformatics/btq340)

> Second-generation PLINK: rising to the challenge of larger and richer datasets
> Chang CC, Chow CC, Tellier LC, Vattikuti S, Purcell SM, Lee JJ. (2015). GigaScience, 4:7.
> DOI: [10.1186/s13742-015-0047-8](https://doi.org/10.1186/s13742-015-0047-8)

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
