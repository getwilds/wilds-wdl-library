# WILDS WDL Modules

WILDS WDL modules are the building blocks of the WILDS WDL ecosystem. Each module is a tool-specific collection of reusable WDL tasks packaged with a demonstration workflow that serves both as an example and as a comprehensive test suite.

## Module Philosophy

The WILDS WDL module system is designed around several key principles:

### **Modularity and Reusability**
Each module encapsulates a specific bioinformatics tool or process, making it easy to:
- Import individual tasks into larger workflows
- Combine multiple modules to create complex pipelines
- Maintain and update tools independently
- Share common functionality across projects

### **Zero-Configuration Testing**
Every module includes a "unit test" workflow that:
- Requires no input parameters or configuration
- Automatically downloads realistic test data
- Executes each task at least once with hardcoded inputs
- Validates outputs to ensure correctness
- Serves as living documentation of proper usage
- Enables continuous integration testing

### **Standardization**
All modules follow consistent patterns for:
- File organization and naming conventions
- Input/output specifications
- Documentation structure
- Container image management
- Validation approaches

## Module Structure

Each module directory contains the following standard components:

```
modules/module-name/
├── module-name.wdl         # Main WDL file with task definitions
├── testrun.wdl             # Zero-configuration test workflow used in CI
├── testrun_hpc.wdl         # Optional HPC-only test workflow (see below)
├── module.json             # Optional, experimental module manifest (see below)
└── README.md               # Module-specific documentation
```

### **Required Components**

- **WDL File**: Contains all task definitions for the module, each with `meta` and `parameter_meta` blocks for documentation. Tasks optionally include [EDAM ontology](https://www.ebi.ac.uk/ols4/ontologies/edam) tags and file input/output descriptors. See the [Contributing Guidelines](https://github.com/getwilds/wilds-wdl-library/blob/main/.github/CONTRIBUTING.md) for details.
- **Test Workflow**: At least one of `testrun.wdl` (used in CI) or `testrun_hpc.wdl` (used in monthly HPC test runs). Most modules ship just `testrun.wdl`; modules whose tools require GPUs, an HPC environment module, or more memory than GitHub Actions provides may add a `testrun_hpc.wdl`, and modules that cannot run in CI at all may ship only `testrun_hpc.wdl` (e.g. `ww-esmfold`). See the [contributing guide](https://github.com/getwilds/wilds-wdl-library/blob/main/.github/CONTRIBUTING.md) for the full table of file combinations.
- **README**: Module-specific documentation with usage examples

### **Optional: `module.json` (Experimental)**

In anticipation of the proposed WDL v1.4 [module manifest spec](https://github.com/openwdl/wdl/pull/765), a small set of modules (currently `ww-bwa` and `ww-gatk`) ship a `module.json` declaring metadata like license, version, and upstream tool provenance. These manifests are informational only (no executor reads them at runtime today) and are not required for new modules. You may choose to ignore these. See the [contributing guide](https://github.com/getwilds/wilds-wdl-library/blob/main/.github/CONTRIBUTING.md) for details if you'd like to add one.

## Available Modules

| Module | Tool | Container(s) | Description |
|--------|------|-------------|-------------|
| `ww-annotsv` | Structural Variant Annotator | `getwilds/annotsv:3.4.4` | Annotate structural variants with AnnotSV |
| `ww-annovar` | Variant Annotator | `getwilds/annovar:<ref_name>` | Annotate genetic variants with ANNOVAR (image tag is the reference build, e.g. hg38) |
| `ww-aws-sso` | AWS Operations | `getwilds/awscli:2.27.49` | AWS S3 operations with SSO and temporary credential support |
| `ww-bcftools` | Utilities for Variant Calls | `getwilds/bcftools:1.19` | Call and analyze variants with BCFtools |
| `ww-bedparse` | Bedparse Format Converter | `getwilds/bedparse:0.2.3` | Convert GTF annotation file to BED12 format using bedparse |
| `ww-bedtools` | Utilities for Genomic Intervals | `getwilds/bedtools:2.31.1` | Work with genomic intervals |
| `ww-bowtie` | Bowtie Short-Read Aligner | `getwilds/bowtie:1.3.1` | Build Bowtie index and align short reads to a reference genome |
| `ww-bowtie2` | Bowtie 2 Sequence Aligner | `getwilds/bowtie2:2.5.4` | Build Bowtie 2 index and align sequence reads to a reference genome |
| `ww-bwa` | BWA Aligner | `getwilds/bwa:0.7.17` | Alignment with the Burrows-Wheeler Aligner |
| `ww-cellranger` | Cell Ranger Gene Expression | See README | Run cellranger count on gene expression reads from one GEM well (Cell Ranger is not redistributable; build your own image or use an environment module) |
| `ww-clair3` | Clair3 Variant Caller | `getwilds/clair3:2.0.0` | Deep learning-based germline small variant calling from ONT, PacBio HiFi, and Illumina data |
| `ww-cnvkit` | CNVkit Copy Number Analysis | `getwilds/cnvkit:0.9.10` | Create CNVkit reference and run copy number analysis on tumor samples |
| `ww-colabfold` | Protein Structure Predictor | `getwilds/colabfold:1.5.5` | Predict protein structures with ColabFold (AlphaFold2 + MMseqs2) |
| `ww-consensus` | Consensus Variant Caller | `rocker/tidyverse:4.4.2` | Multi-caller consensus variant integration |
| `ww-deeptools` | deepTools Coverage and Visualization | `getwilds/deeptools:3.5.6` | Analyze and visualize high-throughput sequencing data including coverage tracks and heatmaps |
| `ww-deepvariant` | DeepVariant Variant Caller | `google/deepvariant:1.10.0` | Call germline variants from aligned reads using deep learning |
| `ww-delly` | Structural Variant Caller | `getwilds/delly:1.2.9` | Call structural variants with Delly |
| `ww-deseq2` | DESeq2 Differential Expression | `getwilds/deseq2:1.40.2` | Differential expression analysis using DESeq2 |
| `ww-diamond` | DIAMOND Protein Aligner | `getwilds/diamond:2.1.16` | Create DIAMOND database and align protein sequences using BLASTP |
| `ww-ena` | ENA Data Downloader | `getwilds/ena-tools:2.1.1` | Download sequencing data from the European Nucleotide Archive (ENA) |
| `ww-esmfold` | ESMFold Structure Predictor | `getwilds/esmfold:2.0.0` | Fast single-sequence protein structure prediction using the ESM-2 language model |
| `ww-fastp` | Fastp Quality Trimmer | `getwilds/fastp:1.1.0` | Quality filtering, adapter trimming, and QC reporting for FASTQ files |
| `ww-fastqc` | FastQC Quality Control | `getwilds/fastqc:0.12.1` | Run FastQC quality control analysis on FASTQ files |
| `ww-gatk` | GATK Variant Calling | `getwilds/gatk:4.6.1.0` | Variant calling and processing with GATK |
| `ww-gdc` | GDC Data Downloader | `getwilds/gdc-client:2.3.0` | Download files from GDC using manifest files or file UUIDs |
| `ww-gffread` | GFFRead Annotation Converter | `getwilds/gffread:0.12.7` | Normalize and convert GTF/GFF3 annotation files for use in RNA-seq pipelines |
| `ww-glimpse2` | GLIMPSE2 Imputation | `getwilds/glimpse2:2.0.1-infofix` | Low-coverage whole genome sequencing imputation including reference panel preparation and phasing |
| `ww-ichorcna` | Tumor Fraction Estimator | `getwilds/ichorcna:0.2.0` | Estimate tumor fraction with ichorCNA |
| `ww-jcast` | JCAST Alternative Splicing | `getwilds/jcast:0.3.5` | Translate alternative splicing events from rMATS output into protein sequences |
| `ww-manta` | Structural Variant Caller | `getwilds/manta:1.6.0` | Call structural variants with Manta |
| `ww-megahit` | MEGAHIT Metagenome Assembler | `getwilds/megahit:1.2.9` | De novo metagenome assembly using MEGAHIT |
| `ww-metal` | METAL GWAS Meta-Analysis | `getwilds/metal:2020-05-05` | Meta-analysis of GWAS summary statistics across studies using METAL |
| `ww-multiqc` | MultiQC Report Aggregator | `getwilds/multiqc:1.33` | Aggregate results from multiple bioinformatics tools into a single interactive HTML report |
| `ww-pairtree` | Cancer Phylogeny Reconstructor | `getwilds/pairtree:1.0.1` | Reconstruct cancer evolutionary trees from multi-sample bulk DNA sequencing data with Pairtree |
| `ww-prscsx` | PRS-CSx Polygenic Prediction | `getwilds/prscsx:1.1.0` | Cross-ancestry polygenic prediction from multi-population GWAS summary statistics and LD reference panels |
| `ww-rmats-turbo` | rMATS-turbo Splicing Analysis | `getwilds/rmats-turbo:4.3.0` | Detect and quantify differential alternative splicing events from RNA-seq data |
| `ww-rseqc` | RSeQC Quality Control | `getwilds/rseqc:5.0.4` | Run comprehensive quality control metrics on aligned RNA-seq data |
| `ww-salmon` | Salmon Transcript Quantifier | `getwilds/salmon:1.10.3` | Build Salmon index and quantify transcript expression from RNA-seq reads |
| `ww-samtools` | Utilities for SAM/BAM/CRAM Files | `getwilds/samtools:1.19` | Work with Sequence Alignment/Map (SAM) format files |
| `ww-seurat` | Seurat Single-Cell Analyzer | `getwilds/seurat:5.2.1` | Single-cell RNA-seq analysis including QC, normalization, dimensionality reduction, and clustering |
| `ww-shapemapper` | ShapeMapper RNA Structure | `getwilds/shapemapper:2.3` | Analyze RNA structure probing data and generate reactivity profiles |
| `ww-sjl` | Solar Jetlag Tile Processor | `getwilds/r-utils:0.1.0` | Calculate sunrise/sunset times for geographic tiles as part of the SJL model pipeline |
| `ww-smoove` | Structural Variant Caller | `getwilds/smoove:0.2.8` | Call structural variants with Smoove |
| `ww-sourmash` | Sourmash K-mer Sketch | `getwilds/sourmash:4.8.2` | Generate sourmash sketches from BAM or FASTA files for sequence comparison |
| `ww-spades` | SPAdes Genome Assembler | `getwilds/spades:4.2.0` | De novo metagenomic assembly using metaSPAdes |
| `ww-sra` | SRA Toolkit | `getwilds/sra-tools:3.1.1` | Download sequencing data from NCBI SRA |
| `ww-star` | STAR Aligner | `getwilds/star:2.7.6a` | RNA-seq alignment with two-pass methodology |
| `ww-starling` | STARLING Ensemble Generator | `getwilds/starling:2.0.0a3` | Generate structural ensembles for intrinsically disordered proteins |
| `ww-strelka` | Strelka Variant Caller | `getwilds/strelka:2.9.10` | Run Strelka germline and somatic variant calling |
| `ww-template` | WILDS WDL Template | `getwilds/bwa:0.7.17` | Canonical example module demonstrating WILDS WDL best practices; copy-paste starting point for new modules |
| `ww-testdata` | Test Data Downloader | Multiple | Download reference genomes and test datasets (uses awscli, samtools, bcftools, and others) |
| `ww-trimgalore` | Trim Galore Quality Trimmer | `getwilds/trim-galore:0.6.11` | Adapter and quality trimming for paired-end and single-end FASTQ files using Trim Galore |
| `ww-tritonnp` | TritonNP Nucleosome Positioning | `getwilds/python-utils:0.1.0` | Nucleosome positioning analysis from cfDNA using FFT-based fragment size analysis |
| `ww-umi-tools` | UMI-tools UMI Handler | `getwilds/umitools:1.1.6` | Deduplicate reads and handle Unique Molecular Identifiers (UMIs) in NGS data |
| `ww-varscan` | VarScan Variant Caller | `getwilds/varscan:2.4.6` | Run VarScan somatic and germline variant calling |
| `ww-viennarna` | ViennaRNA Structure Predictor | `getwilds/viennarna:2.7.2` | RNA secondary structure prediction and analysis including folding, suboptimal structures, and cofold |

## Using Modules

### **Importing Tasks**

Modules are designed to be imported into other workflows. There are two ways to reference a module, and the right choice depends on how you plan to run the workflow.

**Option 1: GitHub URL imports**

```wdl
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-star/ww-star.wdl" as star_tasks

workflow my_pipeline {
  call star_tasks.build_star_index {
    input: reference_fasta = my_fasta
  }
}
```

URL imports are convenient for plug-and-play usage:

- **No local cloning required**: Use modules directly without downloading the repository
- **Version control**: Pin to a specific commit or tag for reproducibility (prefer a commit SHA over `refs/heads/main`, which is a moving target)
- **Easy updates**: Switch between versions by changing the URL
- **Modular usage**: Import only the modules you need

The tradeoff is that the imported code is fetched from the network at runtime with no integrity check, and some executors (for example, AWS HealthOmics) block remote imports for exactly this reason. See [issue #364](https://github.com/getwilds/wilds-wdl-library/issues/364) for the discussion.

**Option 2: Relative path imports**

```wdl
import "../ww-star/ww-star.wdl" as star_tasks

workflow my_pipeline {
  call star_tasks.build_star_index {
    input: reference_fasta = my_fasta
  }
}
```

Relative imports keep the entire workflow self-contained and inspectable, with nothing fetched at runtime:

- **No runtime fetch**: Every line of code that runs travels with the workflow
- **Executor compatibility**: Works on executors that block remote imports, such as AWS HealthOmics
- **Supply-chain safety**: Removes the risk of pulling unverified code from a URL at execution time

The tradeoff is that the surrounding repository layout (`modules/` alongside `pipelines/`) must be present on disk, so you need a clone of the library (or a release bundle) rather than a single downloaded file. Relative paths resolve against the importing file's own location, so the path depends on where the importing file sits relative to the module.

> **Note:** Relative path imports are currently being piloted in the `ww-bwa-gatk` pipeline (see [issue #364](https://github.com/getwilds/wilds-wdl-library/issues/364)). The rest of the library still uses URL imports. Both approaches are valid; pick the one that matches your execution environment.

### **Running Test Workflows**

Each module can be executed independently for testing or demonstration with zero configuration:

```bash
# Navigate to module directory
cd modules/ww-star

# Run test workflow with your preferred executor (no inputs needed)
miniwdl run testrun.wdl
java -jar cromwell.jar run testrun.wdl
sprocket run testrun.wdl
```

The test workflows automatically download test data and use hardcoded settings optimized for testing.

If a module ships a `testrun_hpc.wdl`, that file is run on the monthly Fred Hutch HPC test, while CI/CD continues to use `testrun.wdl`. You can run it locally too if your environment supports it (e.g. a system with GPUs and the right environment modules). To do so, invoke it the same way as `testrun.wdl`, or pass `TARGET=hpc` to the Makefile to select it automatically.

## Testing and Validation

### **Automated Testing**
All modules are automatically tested through GitHub Actions:
- **Multi-executor testing**: Cromwell, miniWDL, and Sprocket
- **Real data validation**: Uses actual bioinformatics datasets
- **Output verification**: Comprehensive validation of all outputs

Modules that exceed GitHub Actions resource limits (e.g. `ww-esmfold`) are excluded from CI and validated instead on the Fred Hutch HPC on a monthly basis. See the [contributing guide](https://github.com/getwilds/wilds-wdl-library/blob/main/.github/CONTRIBUTING.md) for details.

## Integration with Pipelines

Modules serve as the foundation for WILDS pipelines, which demonstrate how to combine multiple modules into complete analysis workflows. See the `pipelines/` directory for examples of module integration.

## Contributing

### **Adding New Modules**
1. Fork the repository
2. Create a new module directory following the standard structure
3. Implement tasks and demonstration workflow
4. Add comprehensive tests and validation
5. Submit a pull request with detailed documentation

### **Improving Existing Modules**
- Bug fixes and improvements are always welcome
- New features should maintain backward compatibility
- All changes must pass the automated test suite

## Support and Feedback

For questions about modules or to report issues:
- Open an issue in the [WILDS WDL Library repository](https://github.com/getwilds/wilds-wdl-library/issues)
- Contact the Fred Hutch Office of the Chief Data Officer (OCDO) at wilds@fredhutch.org
- See the [contributing guidelines](https://github.com/getwilds/wilds-wdl-library/blob/main/.github/CONTRIBUTING.md) for detailed guidelines
