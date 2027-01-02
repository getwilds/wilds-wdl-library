# ww-deseq2
[![Project Status: Experimental – Useable, some support, not open to feedback, unstable API.](https://getwilds.org/badges/badges/experimental.svg)](https://getwilds.org/badges/#experimental)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A WILDS WDL module for differential expression analysis using DESeq2.

## Overview

This module provides reusable WDL tasks for comprehensive differential gene expression analysis using DESeq2. It handles the complete workflow from count matrix preparation through statistical analysis and visualization generation. The module supports both single-factor and complex experimental designs with comprehensive output validation.

The module can run completely standalone with automatic test data generation. Individual tasks can be imported and used with existing count matrices and metadata files for production analyses.

## Module Structure

This module is part of the [WILDS WDL Library](https://github.com/getwilds/wilds-wdl-library) and contains:

- **Tasks**: `combine_count_matrices`, `run_deseq2`, `compile_deseq2_results`
- **Scripts**: `combine_star_counts.py`, `deseq2_analysis.R`, `compile_deseq2_results.py`, `generate_pasilla_counts.R` (fetched via curl at runtime)
- **Test workflow**: `testrun.wdl` (demonstration workflow using test data)
- **Containers**: `getwilds/python-utils:0.1.0` (count matrix tasks), `getwilds/deseq2:1.40.2` (DESeq2 analysis)
- **Dependencies**: Integrates with `ww-testdata` module for test data generation
- **Test Data**: Uses Pasilla test dataset with 7 samples and 10,000 genes

## Scripts

All scripts are fetched from this repository at runtime via `curl`. This keeps the Docker images generic and makes it easy to iterate on analysis logic without rebuilding containers.

| Script | Used by | Language | Description |
|--------|---------|----------|-------------|
| [`combine_star_counts.py`](combine_star_counts.py) | `combine_count_matrices` | Python | Reads individual STAR `ReadsPerGene.out.tab` files, extracts the specified count column (unstranded, forward, or reverse), merges them into a single gene-by-sample count matrix, and writes a sample metadata file for DESeq2 |
| [`deseq2_analysis.R`](deseq2_analysis.R) | `run_deseq2` | R | Runs the full DESeq2 pipeline: reads counts and metadata, applies configurable gene filtering, fits the DESeq2 model, extracts results with optional log fold change shrinkage, generates MA/PCA/volcano/heatmap plots, and writes results CSVs |
| [`compile_deseq2_results.py`](compile_deseq2_results.py) | `compile_deseq2_results` | Python | Merges the all-genes results CSV with normalized counts on gene ID, parses GTF annotations (gene_name, gene_biotype, product, locus_tag, db_xref) by walking every feature row and aggregating per gene_id, and joins them into a single comprehensive output CSV. Handles GTFs without `gene` rows (e.g. UCSC ncbiRefSeq) and NCBI's `gene "name"` attribute (promoted to `gene_name`). |
| [`generate_pasilla_counts.R`](generate_pasilla_counts.R) | `generate_pasilla_counts` (in ww-testdata) | R | Generates synthetic STAR-format count files from the Bioconductor Pasilla dataset for testing; creates individual `ReadsPerGene.out.tab` files with realistic header statistics |

## Tasks

### `combine_count_matrices`
Combines STAR gene count files from multiple samples into a single count matrix with accompanying metadata.

**Inputs:**
- `gene_count_files` (Array[File]): Array of STAR gene count files (ReadsPerGene.out.tab)
- `sample_names` (Array[String]): Sample names corresponding to the gene_count_files
- `sample_conditions` (Array[String]): Experimental conditions for each sample
- `memory_gb` (Int): Memory allocation in GB (default: 4)
- `cpu_cores` (Int): Number of CPU cores (default: 1)
- `count_column` (Int): Column number to extract from STAR files (default: 2)
  - 2 = unstranded counts
  - 3 = stranded counts, first read forward
  - 4 = stranded counts, first read reverse
- `docker_image` (String): Docker image to use for this task (default: `getwilds/python-utils:0.1.0`)

**Outputs:**
- `counts_matrix` (File): Combined matrix of gene-level counts from all samples
- `sample_metadata` (File): Metadata file containing sample names and conditions

### `run_deseq2`
Performs differential expression analysis using DESeq2 with comprehensive statistical analysis and visualization via a prewritten R script: [deseq2_analysis.R](deseq2_analysis.R) (fetched from this repository at runtime via wget)

The task automatically selects the appropriate variance-stabilizing transformation method based on dataset size:
- **≥1000 genes with counts**: Uses `vst()` for fast, efficient transformation
- **<1000 genes with counts**: Uses `rlog()` for more robust transformation on smaller datasets

This ensures the analysis works reliably across diverse dataset sizes, from small pilot studies to large-scale experiments.

**Inputs:**
- `counts_matrix` (File): Combined matrix of gene-level counts
- `sample_metadata` (File): Sample metadata with experimental conditions
- `condition_column` (String): Column name containing experimental conditions (default: "condition")
- `reference_level` (String): Reference level for DESeq2 contrast (typically control condition)
- `contrast` (String): DESeq2 contrast string in format 'condition,treatment,control'
- `min_counts` (Int): Minimum counts a gene must have to pass filtering (default: 10)
- `min_samples` (Int): A gene must meet the `min_counts` threshold in this many samples to be kept. 0 = Gene is kept if its count across all samples meets the `min_count` threshold (default: 0)
- `shrinkage_method` (String): LFC shrinkage method — `apeglm`, `ashr`, or `normal`; empty = no shrinkage (default: "")
- `memory_gb` (Int): Memory allocation in GB (default: 8)
- `cpu_cores` (Int): Number of CPU cores (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/deseq2:1.40.2`)

**Outputs:**
- `deseq2_results` (File): Complete DESeq2 differential expression results with statistics (used to make volcano plot)
- `deseq2_significant` (File): Filtered results containing only statistically significant genes (used to make heatmap)
- `deseq2_normalized_counts` (File): DESeq2 normalized count values for all samples
- `deseq2_pca_plot` (File): Principal Component Analysis plot showing sample clustering
- `deseq2_volcano_plot` (File): Volcano plot showing log fold change vs. statistical significance
- `deseq2_heatmap` (File): Heatmap visualization of differentially expressed genes (top 50 significant genes, zero-variance genes excluded). A placeholder PDF with an explanatory message is written instead if there are no significant genes, too few variable genes to cluster, or heatmap generation fails
- `deseq2_ma_plot` (File): MA plot showing log fold change vs. mean expression (unshrunken)
- `deseq2_ma_plot_shrunk` (File): MA plot with shrunken log fold changes (empty if shrinkage not applied)
- `deseq2_results_shrunk` (File): DESeq2 results with shrunken log fold changes (empty if shrinkage not applied)

### `compile_deseq2_results`
Merges DESeq2 differential expression results with normalized counts and gene annotations from a GTF file into a single comprehensive CSV. Uses [compile_deseq2_results.py](compile_deseq2_results.py) (fetched from this repository at runtime via wget).

**Inputs:**
- `deseq2_results` (File): DESeq2 all-genes results CSV (output of `run_deseq2`)
- `normalized_counts` (File): DESeq2 normalized counts CSV (output of `run_deseq2`)
- `gtf_file` (File): GTF annotation file for extracting gene descriptions. Use the original (non-normalized) GTF so NCBI/Ensembl-specific attributes like `gene_biotype`, `product`, and `locus_tag` are preserved.
- `output_name` (String): Name for the output CSV file (default: "deseq2_compiled_results.csv")
- `memory_gb` (Int): Memory allocation in GB (default: 8)
- `cpu_cores` (Int): Number of CPU cores (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/python-utils:0.1.0`)

**Outputs:**
- `compiled_results` (File): Combined CSV with DESeq2 statistics, normalized counts, and gene annotations (gene_name, gene_biotype, product, locus_tag, db_xref where available; columns that are entirely empty are dropped)

## Usage as a Module

### Importing into Your Workflow

```wdl
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-deseq2/ww-deseq2.wdl" as deseq2_tasks

workflow my_rna_seq_analysis {
  input {
    Array[File] star_count_files
    Array[String] sample_names
    Array[String] conditions
    String treatment_condition
    String control_condition
  }
  
  call deseq2_tasks.combine_count_matrices {
    input:
      gene_count_files = star_count_files,
      sample_names = sample_names,
      sample_conditions = conditions
  }
  
  call deseq2_tasks.run_deseq2 {
    input:
      counts_matrix = combine_count_matrices.counts_matrix,
      sample_metadata = combine_count_matrices.sample_metadata,
      condition_column = "condition",
      reference_level = control_condition,
      contrast = "condition,${treatment_condition},${control_condition}"
  }
  
  output {
    File differential_expression_results = run_deseq2.deseq2_results
    File significant_genes = run_deseq2.deseq2_significant
    File pca_plot = run_deseq2.deseq2_pca_plot
    File volcano_plot = run_deseq2.deseq2_volcano_plot
    File heatmap = run_deseq2.deseq2_heatmap
  }
}
```

### Advanced Usage Examples

**Using pre-combined count matrix:**
```wdl
call deseq2_tasks.run_deseq2 {
  input:
    counts_matrix = my_existing_matrix,
    sample_metadata = my_existing_metadata,
    condition_column = "treatment_group",
    reference_level = "control"
}
```

**Complex contrast specification:**
```wdl
call deseq2_tasks.run_deseq2 {
  input:
    contrast = "treatment,drug_treated,vehicle_control",
    reference_level = "vehicle_control"
}
```

**Resource optimization for large datasets:**
```wdl
call deseq2_tasks.run_deseq2 {
  input:
    memory_gb = 16,
    cpu_cores = 4
}
```

### Integration Examples

This module integrates seamlessly with other WILDS components:
- **ww-star**: Use gene count outputs from STAR alignment for differential expression
- **ww-testdata**: Automatic provisioning of test count data and metadata
- **Custom workflows**: Foundation for complete RNA-seq analysis pipelines
- **Downstream analysis**: Outputs can feed into pathway analysis or other modules

## Testing the Module

The module includes a test workflow that runs with test data and requires no inputs:

```bash
# Using Cromwell
java -jar cromwell.jar run testrun.wdl

# Using miniWDL
miniwdl run testrun.wdl

# Using Sprocket
sprocket run testrun.wdl
```

### Test Data Workflow

The test workflow automatically:
1. Generates Pasilla test dataset using `ww-testdata`
2. Combines individual count files into a count matrix
3. Performs differential expression analysis with DESeq2
4. Generates comprehensive visualizations
5. Validates all outputs

No input files or parameters are required - the workflow uses pre-configured test data and parameters.

## Configuration Guidelines

### Resource Allocation

The module supports flexible resource configuration:

- **Memory**: 4-16 GB recommended (scales with dataset size and number of samples)
- **CPUs**: 1-4 cores recommended; DESeq2 benefits from modest parallelization
- **Count Column**: Choose appropriate column from STAR output:
  - Column 2 (unstranded): Most common for standard protocols
  - Column 3/4 (stranded): For stranded RNA-seq protocols

### Statistical Parameters

- **Contrast**: Specify comparisons in DESeq2 format (condition,numerator,denominator)
- **Reference Level**: Set control or baseline condition for proper fold change calculation
- **Condition Column**: Ensure metadata column name matches your experimental design

### Test Workflow Configuration

The `deseq2_example` workflow:
- Uses Pasilla dataset with 7 samples and 10,000 genes
- Demonstrates basic treatment vs. control comparison
- Runs with fixed parameters optimized for test data
- Requires no user inputs or configuration

## Requirements

- WDL-compatible workflow executor (Cromwell, miniWDL, Sprocket, etc.)
- Internet access for fetching scripts from GitHub at runtime
- R environment with DESeq2 package (provided by `getwilds/deseq2:1.40.2` container)
- Python 3 with pandas (provided by `getwilds/python-utils:0.1.0` container)

## Support

For questions, bugs, and/or feature requests, reach out to the Fred Hutch Office of the Chief Data Officer (OCDO) at wilds@fredhutch.org, or open an issue on the [WILDS WDL Library issue tracker](https://github.com/getwilds/wilds-wdl-library/issues).

For questions specific to DESeq2 usage or interpretation, please refer to the [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html). Please make sure to cite their work if you use DESeq2 in your analyses:

Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology. 2014;15(12):550.

## Contributing

Special thanks to [Elle Glenny](https://github.com/eglenny) for extensive testing of this module, identifying bugs, and suggesting feature improvements that have shaped the current design. Thank you for your contributions!

If you would like to contribute to this WILDS WDL module, please see our [contributing guidelines](https://github.com/getwilds/wilds-wdl-library/blob/main/.github/CONTRIBUTING.md) for more details.

## License

Distributed under the MIT License. See `LICENSE` for details.
