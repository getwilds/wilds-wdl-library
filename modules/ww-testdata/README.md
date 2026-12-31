# ww-testdata
[![Project Status: Experimental – Useable, some support, not open to feedback, unstable API.](https://getwilds.org/badges/badges/experimental.svg)](https://getwilds.org/badges/#experimental)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

WILDS WDL module for downloading reference and test data.

## Overview

The `ww-testdata` module provides standardized tasks for downloading reference genomes, annotations, and specialized datasets used across WILDS WDL workflows. This module serves as the foundation for consistent, reproducible test data management in the WILDS ecosystem.

## Purpose

Rather than maintaining large static test datasets, `ww-testdata` enables:
- **On-demand data retrieval**: Download only the data you need, when you need it
- **Standardized datasets**: Consistent reference data across all WILDS modules
- **Modular testing**: Each module can specify its exact data requirements
- **Reproducibility**: Versioned, trackable data sources with checksums
- **Efficiency**: Avoid downloading unnecessary test data for targeted module testing

## Module Structure

This module is part of the [WILDS WDL Library](https://github.com/getwilds/wilds-wdl-library) and contains:

- **Tasks**: `download_ref_data`, `merge_fastas_with_prefix`, `download_rrna_reference`, `download_fastq_data`, `download_test_transcriptome`, `interleave_fastq`, `download_cram_data`, `download_bam_data`, `inject_synthetic_umis`, `download_ichor_data`, `download_tritonnp_data`, `download_dbsnp_vcf`, `download_known_indels_vcf`, `download_gnomad_vcf`, `download_annotsv_vcf`, `generate_pasilla_counts`, `create_clean_amplicon_reference`, `create_gdc_manifest`, `download_shapemapper_data`, `download_test_cellranger_ref`, `download_10x_h5_data`, `download_10x_raw_h5_data`, `create_diamond_data`, `create_pairtree_vcfs`, `create_test_protein_fasta`, `create_test_alphafold3_json`, `create_test_idp_fasta`, `download_glimpse2_genetic_map`, `download_glimpse2_reference_panel`, `download_glimpse2_test_gl_vcf`, `download_glimpse2_truth_vcf`, `generate_sjl_data`, `generate_metal_gwas_data`, `download_jcast_test_data`, `download_prscsx_data`, `download_pao1_ref`, `generate_multisusie_data`, `download_gwaslab_test_data`, `convert_sumstats_to_gwaslab`, `simulate_gwas_from_pgen`
- **Test workflow**: `testrun.wdl` (demonstration workflow that executes all tasks)

## Usage

### As Imported Tasks

Import specific tasks into your workflows:

```wdl
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl" as testdata

workflow my_analysis {
  call testdata.download_ref_data {
    input:
      chromo = "chr22",
      version = "hg38",
      region = "1-20000000"  # Optional: limit to first 20Mb for faster downloads
  }

  call my_analysis_task {
    input:
      reference_fasta = download_ref_data.fasta,
      reference_gtf = download_ref_data.gtf
  }
}
```

### Test Workflow

### No Input Required

The `testrun.wdl` workflow requires no input parameters and automatically downloads a complete test dataset with hardcoded settings:

- **Chromosome**: chr1 only (for efficient testing)
- **Reference version**: hg38 (latest standard)
- **All test data types**: Reference genome, transcriptome, FASTQ, interleaved FASTQ, CRAM, BAM, ichorCNA files, VCF files (dbSNP, known indels, gnomAD, AnnotSV), Pasilla counts, ShapeMapper data, Cell Ranger reference, 10X filtered and raw H5 matrices, DIAMOND data, test protein FASTA, GLIMPSE2 imputation data, and JCAST rMATS test data

### Running the Test Workflow

```bash
# Using miniWDL
miniwdl run testrun.wdl

# Using Sprocket
sprocket run testrun.wdl

# Using Cromwell
java -jar cromwell.jar run testrun.wdl
```

### Common Integration Patterns

**RNA-seq alignment analysis**:
```wdl
call testdata.download_ref_data {
  input:
    chromo = "chr22",
    version = "hg38",
    region = "1-30000000"  # Optional: subset for faster testing
}
call star_tasks.build_star_index {
  input:
    reference_fasta = download_ref_data.fasta,
    reference_gtf = download_ref_data.gtf
}
```

**RNA-seq quantification analysis**:
```wdl
call testdata.download_test_transcriptome { }
call testdata.download_fastq_data { }
call salmon_tasks.build_index {
  input:
    transcriptome_fasta = download_test_transcriptome.transcriptome_fasta
}
call salmon_tasks.quantify {
  input:
    salmon_index_dir = build_index.salmon_index,
    fastq_r1 = download_fastq_data.r1_fastq,
    fastq_r2 = download_fastq_data.r2_fastq
}
```

**DESeq2 analysis with individual count files**:
```wdl
call testdata.generate_pasilla_counts {
  input:
    n_samples = 6,
    n_genes = 5000
}
call combine_count_matrices {
  input:
    gene_count_files = generate_pasilla_counts.individual_count_files,
    sample_names = generate_pasilla_counts.sample_names,
    sample_conditions = generate_pasilla_counts.sample_conditions
}
call deseq2_analysis {
  input:
    counts_matrix = combine_count_matrices.counts_matrix
}
```

**Copy number analysis**:
```wdl
call testdata.download_ichor_data { }
call ichor_tasks.run_ichor {
  input:
    gc_wig = download_ichor_data.wig_gc,
    map_wig = download_ichor_data.wig_map
}
```

**Variant calling with GATK best practices**:
```wdl
call testdata.download_dbsnp_vcf {
  input:
    region = "chr1:1-10000000",
    filter_name = "chr1"
}
call testdata.download_known_indels_vcf {
  input:
    region = "chr1:1-10000000",
    filter_name = "chr1"
}
call gatk_tasks.base_recalibrator {
  input:
    known_sites = [download_dbsnp_vcf.dbsnp_vcf, download_known_indels_vcf.known_indels_vcf]
}
```

**Variant annotation**:
```wdl
call testdata.download_annotsv_vcf { }
call annotsv_tasks.annotate_variants {
  input:
    test_vcf = download_annotsv_vcf.test_vcf
}
```

**CRAM processing workflows**:
```wdl
call testdata.download_cram_data {
  input:
    ref_fasta = download_ref_data.fasta
}
call my_cram_analysis {
  input:
    input_cram = download_cram_data.cram,
    input_crai = download_cram_data.crai
}
```

**BAM processing workflows**:
```wdl
call testdata.download_bam_data { }
call my_bam_analysis {
  input:
    input_bam = download_bam_data.bam,
    input_bai = download_bam_data.bai
}
```

**RNA structure analysis with ShapeMapper**:
```wdl
call testdata.download_shapemapper_data { }
call shapemapper_tasks.run_shapemapper {
  input:
    sample_name = "TPP_riboswitch",
    target_fa = download_shapemapper_data.target_fa,
    modified_r1 = download_shapemapper_data.modified_r1,
    modified_r2 = download_shapemapper_data.modified_r2,
    untreated_r1 = download_shapemapper_data.untreated_r1,
    untreated_r2 = download_shapemapper_data.untreated_r2,
    is_amplicon = true,
    min_depth = 1000
}
```

**Single-cell RNA-seq with Cell Ranger**:
```wdl
call testdata.download_test_cellranger_ref { }
call cellranger_tasks.run_count {
  input:
    r1_fastqs = my_r1_fastqs,
    r2_fastqs = my_r2_fastqs,
    ref_gex = download_test_cellranger_ref.ref_tar,
    sample_id = "my_sample"
}
```

**Protein sequence alignment with DIAMOND**:
```wdl
call testdata.create_diamond_data { }
call diamond_tasks.make_database {
  input:
    fasta = create_diamond_data.reference
}
call diamond_tasks.diamond_blastp {
  input:
    db = make_database.db,
    query = create_diamond_data.query
}
```

**Protein structure prediction with ColabFold**:
```wdl
call testdata.create_test_protein_fasta { }
call colabfold_tasks.colabfold_predict {
  input:
    fasta_file = create_test_protein_fasta.test_fasta,
    weights_tarball = download_weights.weights_tarball,
    output_prefix = "test_protein"
}
```

## Task Reference

### download_ref_data

Downloads a UCSC reference chromosome FASTA + GTF + BED + samtools index/dict for the requested assembly. For assemblies that ship per-chromosome FASTAs (hg19, hg38, mm10, etc.) the per-chromosome file is fetched directly. For assemblies that only ship a whole-genome FASTA at `bigZips/<version>.fa.gz` (e.g. dm6, sacCer3), the task transparently falls back to downloading the whole-genome file and extracting the requested chromosome via `samtools faidx`. For `hg38`, a matching GFF3 is also fetched from NCBI RefSeq, since UCSC doesn't publish one alongside its GTF.

**Inputs**:
- `chromo` (String): Chromosome to download (default: "chr1")
- `version` (String): Genome version (default: "hg38"). Any UCSC assembly under their goldenPath directory works; per-chromosome FASTAs are used when available with a whole-genome bigZips fallback otherwise.
- `region` (String, optional): Region coordinates to extract from chromosome in format '1-30000000'. If not specified, uses entire chromosome
- `output_name` (String, optional): Name for output files (default: uses chromo name)
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/samtools:1.11`)

**Note**: In the test workflow, `chromo` is hardcoded to "chr1", `version` to "hg38", and `region` to "1-10000000" for faster testing.

**Outputs**:
- `fasta` (File): Reference chromosome FASTA file (decompressed, filtered to region if specified)
- `fasta_index` (File): Samtools FASTA index (.fai)
- `dict` (File): Samtools FASTA dictionary file (.dict) for GATK compatibility
- `gtf` (File): Chromosome-specific gene annotations (filtered to region if specified)
- `gff3` (File, optional): Chromosome-specific gene annotations in GFF3 format, from NCBI RefSeq (only populated when `version` is "hg38")
- `bed` (File): BED file covering the entire chromosome or specified region

### merge_fastas_with_prefix

Builds a merged FASTA by concatenating two input FASTAs and prepending a configurable prefix to the contig names of the second one. Useful for assembling experimental + spike-in references where the spike-in contigs need a distinguishing name prefix (e.g. `hg38` on a dm6+hg38 PRO-seq merged reference, so downstream tools can split reads back out by prefix).

**Inputs**:
- `first_fasta` (File): FASTA whose contig names are kept as-is in the merged output
- `second_fasta` (File): FASTA whose contig names get the prefix prepended in the merged output
- `second_prefix` (String): String to prepend to every contig name in `second_fasta` (e.g. `"hg38"`)
- `output_name` (String): Output filename prefix (without the `.fa` extension)
- `cpu_cores` (Int, default=1): CPU allocation
- `memory_gb` (Int, default=2): Memory allocation in GB
- `docker_image` (String): Docker image to use for this task (default: `getwilds/samtools:1.11`)

**Outputs**:
- `merged_fasta` (File): Merged FASTA — first_fasta contigs unchanged, second_fasta contigs renamed with the prefix
- `merged_fasta_index` (File): samtools `.fai` index for the merged FASTA

### download_rrna_reference

Downloads the human 45S rRNA precursor (NCBI accession `NR_046235.3`, ~13 kb) from NCBI Entrez. Single-sequence FASTA suitable for building a small bowtie2 index for PRO-seq rRNA depletion (or any other workflow that needs to filter reads against rDNA).

**Inputs**:
- `output_name` (String, default="human_45S_rRNA"): Output filename prefix (without the `.fa` extension)
- `cpu_cores` (Int, default=1): CPU allocation
- `memory_gb` (Int, default=2): Memory allocation in GB
- `docker_image` (String): Docker image to use for this task (default: `getwilds/samtools:1.11`)

**Outputs**:
- `fasta` (File): Human 45S rRNA precursor FASTA

### download_fastq_data

Downloads small example FASTQ files for testing. Renames to Illumina naming convention with optional gzip compression.

**Inputs**:
- `prefix` (String): Sample prefix for output filenames (default: "testdata")
- `gzip_output` (Boolean): Compress output files with gzip (default: false)
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `r1_fastq` (File): R1 FASTQ file named `<prefix>_S1_L001_R1_001.fastq[.gz]`
- `r2_fastq` (File): R2 FASTQ file named `<prefix>_S1_L001_R2_001.fastq[.gz]`

**Example Usage**:
```wdl
call testdata.download_fastq_data { input:
  prefix = "my_sample",
  gzip_output = true
}
# Outputs: my_sample_S1_L001_R1_001.fastq.gz, my_sample_S1_L001_R2_001.fastq.gz
```

### download_test_transcriptome

Downloads protein-coding transcriptome from GENCODE for RNA-seq quantification testing (e.g., Salmon, Kallisto).

**Important Note**: This task uses GENCODE (Ensembl) annotations, while other ww-testdata tasks (`download_ref_data`) use NCBI RefSeq annotations. These annotation sources have different gene/transcript IDs and may differ in transcript models. For testing purposes, this provides functional validation of quantification tools. For production pipelines, ensure you maintain annotation consistency throughout your workflow (i.e., use the same annotation source for alignment, quantification, and downstream analysis).

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `transcriptome_fasta` (File): Protein-coding transcriptome FASTA file (~150MB uncompressed, ~20,000 transcripts from GENCODE release 47)

### create_gdc_manifest

Creates a test GDC manifest file containing small open-access files for testing the ww-gdc module. This task generates a properly formatted tab-separated manifest file with file UUIDs, filenames, MD5 checksums, file sizes, and release status.

**Inputs**:
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `manifest` (File): GDC manifest file containing 3 small open-access TCGA files (total ~210KB)

### download_shapemapper_data

Downloads the official ShapeMapper example data (TPP riboswitch) from the Weeks-UNC/shapemapper2 repository. This dataset contains RNA structure probing data suitable for testing ShapeMapper analysis workflows.

**Use Case**: When testing RNA structure analysis workflows with ShapeMapper, you need appropriate test data with actual chemical probing experiments. This task downloads the canonical TPP riboswitch example data that includes both modified (chemically treated) and untreated control samples.

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/samtools:1.11`)

**Outputs**:
- `target_fa` (File): Target RNA FASTA file (TPP riboswitch sequence, ~200 nucleotides)
- `modified_r1` (File): R1 FASTQ file from modified/treated sample (TPPplus, concatenated from split files)
- `modified_r2` (File): R2 FASTQ file from modified/treated sample (TPPplus, concatenated from split files)
- `untreated_r1` (File): R1 FASTQ file from untreated control sample (TPPminus, concatenated from split files)
- `untreated_r2` (File): R2 FASTQ file from untreated control sample (TPPminus, concatenated from split files)

**Data Source**: https://github.com/Weeks-UNC/shapemapper2/tree/master/example_data

### interleave_fastq

**Inputs**:
- `r1_fq` (File): R1 FASTQ file for paired-end sequencing
- `r2_fq` (File): R2 FASTQ file for paired-end sequencing
- `cpu_cores` (Int): CPU allocation (default: 2)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `inter_fastq` (File): Interleaved FASTQ file

### download_cram_data

**Inputs**:
- `ref_fasta` (File): Reference genome FASTA file to use for CRAM conversion
- `chromosome` (String): Chromosome to extract reads for (default: "chr1")
- `cpu_cores` (Int): CPU allocation (default: 2)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `cram` (File): Example CRAM alignment file filtered to the specified chromosome
- `crai` (File): CRAM index file

### download_bam_data

**Inputs**:
- `filename` (String): Filename to save the BAM file as (default: "NA12878_chr1.bam")
- `cpu_cores` (Int): CPU allocation (default: 2)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `bam` (File): Processed BAM alignment file (chr1 only, primary alignments, 10% subsampled)
- `bai` (File): BAM index file

### inject_synthetic_umis

Appends a deterministic synthetic 6-mer UMI to each read name in a BAM, mimicking the format produced by `fastp --umi` (`read_id<separator>UMI`). Both mates of a pair receive the same UMI so paired-end UMI dedup tools (e.g., `umi_tools dedup`) can run end-to-end against a BAM that has no real UMIs.

**Use Case**: Test data BAMs from public sources rarely carry UMIs in their read names. This task lets WILDS modules and pipelines that consume UMI-tagged BAMs (e.g., `ww-umi-tools`, the upcoming `ww-proseq` pipeline) run zero-config testruns without needing custom UMI-bearing test data.

**Inputs**:
- `input_bam` (File): BAM whose read names lack UMIs
- `input_bai` (File): Index for the input BAM
- `sample_name` (String): Sample name used for output file naming
- `umi_separator` (String): Character separating the read ID from the appended UMI in the read name (default: `":"`)
- `cpu_cores` (Int): CPU allocation (default: 2)
- `memory_gb` (Int): Memory allocation in GB (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `umi_bam` (File): Coordinate-sorted BAM with synthetic UMIs appended to read names
- `umi_bai` (File): Index for the UMI-tagged BAM

**Example Usage**:
```wdl
call testdata.download_bam_data { }
call testdata.inject_synthetic_umis { input:
  input_bam = download_bam_data.bam,
  input_bai = download_bam_data.bai,
  sample_name = "demo"
}
call umi_tools_tasks.dedup { input:
  input_bam = inject_synthetic_umis.umi_bam,
  input_bai = inject_synthetic_umis.umi_bai,
  sample_name = "demo",
  paired = true
}
```

### download_ichor_data

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/samtools:1.11`)

**Outputs**:
- `wig_gc` (File): GC content in 500kb bins
- `wig_map` (File): Mappability in 500kb bins
- `centromeres` (File): Centromere coordinates
- `panel_of_norm_rds` (File): Panel of normals for normalization

### download_tritonnp_data

Downloads reference and test data for TritonNP analysis, including a WGS test BAM, GC bias estimates, gene annotations, and the full hg19 reference genome.

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/samtools:1.11`)

**Outputs**:
- `annotation` (File): BED annotation file
- `plot_list` (File): Genes to plot
- `bam` (File): WGS test file
- `bam_index` (File): WGS test file index
- `bias` (File): GC bias
- `reference` (File): hg19 reference genome FASTA
- `reference_index` (File): Index for hg19 reference genome FASTA

### download_dbsnp_vcf

**Inputs**:
- `region` (String?): Chromosomal region to filter (e.g., "NC_000001.11:1-10000000")
- `filter_name` (String): Filename tag for output (default: "hg38")
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/bcftools:1.19`)

**Outputs**:
- `dbsnp_vcf` (File): Filtered and compressed dbSNP VCF file

### download_known_indels_vcf

**Inputs**:
- `region` (String?): Chromosomal region to filter (e.g., "chr1:1-10000000")
- `filter_name` (String): Filename tag for output (default: "hg38")
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/bcftools:1.19`)

**Outputs**:
- `known_indels_vcf` (File): Filtered and compressed known indels VCF file

### download_gnomad_vcf

**Inputs**:
- `region` (String?): Chromosomal region to filter (e.g., "chr1:1-10000000")
- `filter_name` (String): Filename tag for output (default: "hg38")
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/bcftools:1.19`)

**Outputs**:
- `gnomad_vcf` (File): Filtered and compressed gnomAD VCF file

### download_annotsv_vcf

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/samtools:1.11`)

**Outputs**:
- `test_vcf` (File): Example VCF file for testing structural variant annotation

### generate_pasilla_counts

Generates DESeq2 test count matrices using the Pasilla Bioconductor dataset. Uses [generate_pasilla_counts.R](../ww-deseq2/generate_pasilla_counts.R) from the `ww-deseq2` module (fetched via wget at runtime).

**Inputs**:
- `n_samples` (Int): Number of samples to include (default: 7, max: 7 for pasilla dataset)
- `n_genes` (Int): Approximate number of genes to include (default: 10000)
- `condition_name` (String): Name for the condition column in metadata (default: "condition")
- `output_prefix` (String): Prefix for output files (default: "pasilla")
- `memory_gb` (Int): Memory allocation in GB (default: 4)
- `cpu_cores` (Int): CPU allocation (default: 1)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/deseq2:1.40.2`)

**Outputs**:
- `individual_count_files` (Array[File]): Individual STAR-format count files for each sample (*.ReadsPerGene.out.tab)
- `sample_names` (Array[String]): Array of sample names corresponding to the count files
- `sample_conditions` (Array[String]): Array of experimental conditions for each sample
- `gene_info` (File): Gene annotation information including gene IDs

### create_clean_amplicon_reference

Extracts and cleans a reference sequence region for saturation mutagenesis analysis. This task is designed to prepare reference sequences for tools that require only standard nucleotides (A, C, G, T), such as GATK AnalyzeSaturationMutagenesis.

**Use Case**: When performing saturation mutagenesis or deep mutational scanning experiments on specific genomic regions (amplicons), tools like GATK's AnalyzeSaturationMutagenesis require reference sequences without ambiguous bases (N's or other IUPAC codes). This task extracts your target region and ensures it contains only A, C, G, T bases.

**Inputs**:
- `input_fasta` (File): Input reference FASTA file
- `region` (String?): Region to extract in format 'chr:start-end' (e.g., 'chr1:1000-2000'). If not specified, uses entire sequence.
- `output_name` (String): Name for the output reference (default: "amplicon")
- `replace_n_with` (String): Base to replace N's with (default: "A"). Use empty string to fail if N's are found.
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/samtools:1.11`)

**Outputs**:
- `clean_fasta` (File): Cleaned reference FASTA file with no ambiguous bases
- `clean_fasta_index` (File): Samtools index for the cleaned reference
- `clean_dict` (File): Samtools dictionary for the cleaned reference

**Example Usage**:
```wdl
# For saturation mutagenesis on a specific amplicon
call testdata.create_clean_amplicon_reference {
  input:
    input_fasta = "hg38_chr1.fa",
    region = "chr1:12345-67890",  # Your amplicon coordinates
    output_name = "my_amplicon",
    replace_n_with = "A"  # Replace any N's with A
}

call gatk.analyze_saturation_mutagenesis {
  input:
    reference_fasta = create_clean_amplicon_reference.clean_fasta,
    reference_fasta_index = create_clean_amplicon_reference.clean_fasta_index,
    reference_dict = create_clean_amplicon_reference.clean_dict
}
```

### download_test_cellranger_ref

Downloads a minimal Cell Ranger reference transcriptome for testing single-cell RNA-seq workflows. This reference contains only chromosomes 21 and 22, making it small enough for CI testing while still being functional.

**Use Case**: When testing Cell Ranger workflows, you need a properly formatted reference transcriptome. Full references are very large (>10GB), but this minimal reference (~728MB) is sufficient for validating workflow execution without excessive download times or storage requirements.

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 2)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `ref_tar` (File): Cell Ranger reference transcriptome tarball containing chromosomes 21 and 22

**Data Source**: Swiss Institute of Bioinformatics single-cell training materials (https://sib-swiss.github.io/single-cell-training-archived/)

**Example Usage**:
```wdl
call testdata.download_test_cellranger_ref { }
call cellranger_tasks.run_count {
  input:
    r1_fastqs = my_r1_fastqs,
    r2_fastqs = my_r2_fastqs,
    ref_gex = download_test_cellranger_ref.ref_tar,
    sample_id = "my_sample"
}
```

### download_10x_h5_data

Downloads a 10X Genomics example filtered feature-barcode matrix in HDF5 format (2,500 Wistar Rat PBMCs, Singleplex, Cell Ranger 9.0.0).

**Use Case**: When testing single-cell RNA-seq analysis tools (e.g., Seurat) that consume Cell Ranger HDF5 output, you need a real `.h5` matrix file. This task downloads the official 10X example dataset, which is small enough for CI testing while containing valid gene expression data.

**Inputs**:
- `sample_name` (String): Output filename prefix (default: "2500_Wistar_Rat_PBMCs_Singleplex")
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `h5_matrix` (File): Filtered feature-barcode matrix in HDF5 format (`<sample_name>_filtered_feature_bc_matrix.h5`)

**Data Source**: https://www.10xgenomics.com/datasets/2500-wistar-rat-pbmcs-singleplex-3p-gem-x-universal-protocol

**Example Usage**:
```wdl
call testdata.download_10x_h5_data { }
call seurat_tasks.seurat_analysis {
  input:
    h5_matrix = download_10x_h5_data.h5_matrix,
    sample_name = "rat_pbmcs"
}
```

### download_10x_raw_h5_data

Downloads a 10X Genomics example raw (unfiltered) feature-barcode matrix in HDF5 format (10k human PBMCs, v3 chemistry, Cell Ranger 3.0.0, ~168 MB).

**Use Case**: When testing ambient RNA removal tools (e.g., CellBender) that require the unfiltered Cell Ranger output, you need the raw matrix rather than the filtered one. The raw matrix includes all detected barcodes -- empty droplets and cells alike -- which is the input format these tools expect.

**Inputs**:
- `sample_name` (String): Output filename prefix (default: "pbmc_10k_v3")
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `raw_h5_matrix` (File): Raw feature-barcode matrix in HDF5 format (`<sample_name>_raw_feature_bc_matrix.h5`)

**Data Source**: https://www.10xgenomics.com/datasets/10-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-0-0

**Example Usage**:
```wdl
call testdata.download_10x_raw_h5_data { }
call cellbender_tasks.remove_background {
  input:
    input_h5 = download_10x_raw_h5_data.raw_h5_matrix,
    sample_name = "pbmc_10k_v3",
    expected_cells = 10000
}
```

### create_diamond_data

Downloads E. coli Swiss-Prot reference proteome and creates a small subset for testing DIAMOND protein alignment workflows.

**Use Case**: When testing DIAMOND protein sequence alignment workflows, you need both a reference database and query sequences. This task downloads the E. coli reference proteome from UniProt and creates a small subset of 10 sequences that can be used as a test query.

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `reference` (File): Full E. coli reference proteome FASTA file (ecoli_proteins.fasta, ~4,400 protein sequences)
- `query` (File): Subset of first 10 sequences (ecoli_subset.fasta) for use as test queries

**Example Usage**:
```wdl
# For testing DIAMOND protein alignment
call testdata.create_diamond_data { }
call diamond_tasks.make_database {
  input:
    fasta = create_diamond_data.reference
}
call diamond_tasks.diamond_blastp {
  input:
    db = make_database.db,
    query = create_diamond_data.query,
    align_id = "50",
    query_cover = "50"
}
```

### create_pairtree_vcfs

Creates two small synthetic single-sample SNV VCFs mimicking daughter cell lines with both shared and private mutations, for testing Pairtree's `vcf_to_ssm` conversion task. Hardcoded values avoid any network dependency.

**Use Case**: When testing Pairtree's VCF-to-SSM conversion (e.g. for a clonal cell-line lineage analysis), you need per-sample VCFs with AD/DP FORMAT fields. This task generates two single-sample VCFs sharing 2 SNVs (mimicking inheritance from a common ancestor) plus 1 private SNV each (mimicking post-divergence mutations).

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `sampleA_vcf` (File): Synthetic single-sample VCF for daughter line A (shares 2 SNVs with line B, has 1 private SNV)
- `sampleB_vcf` (File): Synthetic single-sample VCF for daughter line B (shares 2 SNVs with line A, has 1 private SNV)

**Example Usage**:
```wdl
# For testing Pairtree's VCF-to-SSM conversion
call testdata.create_pairtree_vcfs { }
call pairtree_tasks.vcf_to_ssm {
  input:
    vcfs = [create_pairtree_vcfs.sampleA_vcf, create_pairtree_vcfs.sampleB_vcf],
    sample_names = ["sampleA", "sampleB"]
}
```

### create_test_protein_fasta

Creates a minimal protein FASTA file with a short peptide for testing structure prediction tools. Uses the Trp-cage miniprotein, one of the smallest known folding proteins at just 20 amino acid residues.

**Use Case**: When testing protein structure prediction workflows (e.g., ColabFold), you need a small protein sequence that can fold quickly on CPU. The Trp-cage miniprotein is ideal for CI testing because it produces valid structure predictions in minimal time.

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `ubuntu:22.04`)

**Outputs**:
- `test_fasta` (File): FASTA file containing a short test protein sequence (Trp-cage miniprotein, 20 residues)

**Example Usage**:
```wdl
call testdata.create_test_protein_fasta { }
call colabfold_tasks.colabfold_predict {
  input:
    fasta_file = create_test_protein_fasta.test_fasta,
    weights_tarball = download_weights.weights_tarball,
    output_prefix = "test_protein"
}
```

### create_test_alphafold3_json

Creates a minimal AlphaFold 3 input JSON describing a single-chain protein job. Uses the Trp-cage miniprotein, one of the smallest known folding proteins at just 20 amino acid residues.

**Use Case**: AlphaFold 3 takes a JSON job description rather than a FASTA file. This task provides a small, valid input (`dialect: alphafold3`, `version: 4`, one seed, one protein chain) for testing AlphaFold 3 workflows such as `ww-alphafold3`.

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `ubuntu:22.04`)

**Outputs**:
- `test_json` (File): AlphaFold 3 input JSON describing a single-chain protein job (Trp-cage miniprotein, 20 residues)

**Example Usage**:
```wdl
call testdata.create_test_alphafold3_json { }
call alphafold3_tasks.alphafold3_predict {
  input:
    input_json = create_test_alphafold3_json.test_json,
    output_prefix = "test_protein",
    model_dir = model_dir,
    db_dir = db_dir
}
```

### create_test_idp_fasta

Creates a minimal multi-sequence protein FASTA file containing four short, well-characterized intrinsically disordered protein (IDP) regions for testing ensemble generation tools.

**Use Case**: When testing tools that model intrinsically disordered regions (e.g., ensemble generation), you need short, recognizable disordered sequences that run quickly. The included regions (p53 N-terminal transactivation domain, ASH1 IDR, NUPR1, and the p27Kip1 kinase inhibitory domain) are classic IDP examples suitable for CI testing.

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `ubuntu:22.04`)

**Outputs**:
- `test_fasta` (File): FASTA file containing four short intrinsically disordered protein sequences

### download_glimpse2_genetic_map

Downloads genetic map files for GLIMPSE2 imputation from the official GLIMPSE repository.

**Use Case**: GLIMPSE2 requires genetic map files for accurate imputation. This task downloads chromosome-specific genetic maps that define recombination rates across the genome.

**Inputs**:
- `chromosome` (String): Chromosome to download genetic map for (default: "chr1")
- `genome_build` (String): Genome build version, "b37" or "b38" (default: "b38")
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/awscli:2.27.49`)

**Outputs**:
- `genetic_map` (File): Compressed genetic map file for the specified chromosome

**Data Source**: https://github.com/odelaneau/GLIMPSE/tree/master/maps

### download_glimpse2_reference_panel

Downloads and prepares a 1000 Genomes reference panel subset for GLIMPSE2 testing. This task downloads phased data for a specified chromosome and filters to a region for efficient CI/CD testing.

**Use Case**: GLIMPSE2 imputation requires a phased reference panel. This task downloads the 1000 Genomes high-coverage phased panel, filters to biallelic SNPs, and creates a sites-only VCF for genotype likelihood calculation.

**Inputs**:
- `chromosome` (String): Chromosome to download (default: "chr1")
- `region` (String): Genomic region to extract (default: "chr1:1-2000000"). Must match the chromosome parameter.
- `exclude_samples` (String): Comma-separated list of samples to exclude, useful for leave-one-out validation (default: "NA12878")
- `cpu_cores` (Int): CPU allocation (default: 2)
- `memory_gb` (Int): Memory allocation (default: 8)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/bcftools:1.19`)

**Outputs**:
- `reference_vcf` (File): Reference panel BCF file for imputation
- `reference_vcf_index` (File): Index file for the reference panel
- `sites_vcf` (File): Sites-only VCF for genotype likelihood calculation
- `sites_vcf_index` (File): Index file for sites VCF

**Data Source**: 1000 Genomes high-coverage phased data (http://ftp.1000genomes.ebi.ac.uk/)

### download_glimpse2_test_gl_vcf

Downloads low-coverage sequencing data from 1000 Genomes and extracts a VCF with genotype likelihoods for GLIMPSE2 imputation testing. Uses NA12878 data from the 1000 Genomes Phase 3 low-coverage dataset.

**Use Case**: GLIMPSE2 can impute from VCF files containing genotype likelihoods (GL fields). This task downloads pre-computed genotype likelihoods from 1000 Genomes rather than generating them from BAM data, providing a simpler and more reliable test data source.

**Inputs**:
- `chromosome` (String): Chromosome to download (default: "chr1"). Note: Phase 3 data uses numeric chromosome names (1-22).
- `region` (String): Genomic region to extract (default: "chr1:1-2000000"). Must match the chromosome parameter.
- `sample_name` (String): Sample to extract from 1000 Genomes (default: "NA12878")
- `cpu_cores` (Int): CPU allocation (default: 2)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/bcftools:1.19`)

**Outputs**:
- `gl_vcf` (File): VCF file with genotype likelihoods (GL field) for imputation
- `gl_vcf_index` (File): Index file for the GL VCF

**Data Source**: 1000 Genomes Phase 3 low-coverage data (http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/)

**Example Usage**:
```wdl
# For testing GLIMPSE2 imputation on chr22
call testdata.download_glimpse2_test_gl_vcf {
  input:
    chromosome = "chr22",
    region = "chr22:20000000-21000000"
}

call glimpse2_tasks.glimpse2_phase {
  input:
    input_vcf = download_glimpse2_test_gl_vcf.gl_vcf,
    reference_chunk = my_reference_chunk
}
```

### download_jcast_test_data

Downloads example rMATS output files, Ensembl reference data, and a UniProt FASTA for JCAST alternative splicing proteomics testing. These files are downloaded from the official JCAST repository (pinned to the `v0.4.0` tag).

**Use Case**: When testing the ww-jcast module for alternative splicing proteomics, you need rMATS output files containing splice junction information, along with Ensembl-format GTF and genome FASTA files. JCAST specifically requires Ensembl GTF format (with `transcript_type` attribute), which differs from UCSC/RefSeq formats.

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/samtools:1.11`)

**Outputs**:
- `rmats_output` (File): Tarball containing rMATS output files (SE.MATS.JC.txt, MXE.MATS.JC.txt, RI.MATS.JC.txt, A3SS.MATS.JC.txt, A5SS.MATS.JC.txt)
- `gtf_file` (File): Ensembl GTF annotation file (human chromosome 15, GRCh38.89)
- `genome_fasta` (File): Ensembl genome FASTA file (human chromosome 15, GRCh38)
- `uniprot_fasta` (File): Swiss-Prot human FASTA with isoforms (chromosome 15 subset, UniProt release 2026_04). Pass it to `ww-jcast` as `uniprot_fasta` so JCAST does not query the UniProt API

**Data Source**: https://github.com/ed-lau/jcast/tree/v0.4.0/tests/data. UniProt data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), (c) The UniProt Consortium.

**Example Usage**:
```wdl
# For testing JCAST alternative splicing proteomics
# Note: Use the Ensembl GTF and FASTA from this task, not from download_ref_data
call testdata.download_jcast_test_data { }

call jcast_tasks.jcast {
  input:
    rmats_directory = download_jcast_test_data.rmats_output,
    gtf_file = download_jcast_test_data.gtf_file,
    genome_fasta = download_jcast_test_data.genome_fasta,
    uniprot_fasta = download_jcast_test_data.uniprot_fasta
}
```

### download_gwaslab_test_data

Downloads a small example GWAS summary statistics file from the GWASLab repository (pinned to a specific commit).

**Use Case**: When testing the ww-gwaslab module, you need GWAS summary statistics to run QC and plotting. This file is small (64 rows, genome build GRCh37/hg19) and intentionally messy, containing duplicated, multiallelic, and malformed variant records that exercise GWASLab's standardization and QC steps.

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/samtools:1.11`)

**Outputs**:
- `sumstats` (File): Tab-delimited GWAS summary statistics with columns SNPID, CHR, POS, EA, NEA, EAF, BETA, SE, CHISQ, Z, OR, OR_95L, OR_95U, P, MLOG10P, N, N_CONTROL, N_CASE, DIRECTION, NOTE

**Data Source**: https://github.com/Cloufield/gwaslab/tree/main/examples/0_sample_data/toy_data (GWASLab is GPL-3.0 licensed; the file is downloaded at runtime and not redistributed in this repository).

**Example Usage**:
```wdl
call testdata.download_gwaslab_test_data { }

call gwaslab_tasks.sumstats_qc {
  input:
    sumstats = download_gwaslab_test_data.sumstats,
    sample_name = "demo",
    genome_build = "19"
}
```

### download_prscsx_data

Downloads PRS-CSx test data: the upstream chromosome 22 example GWAS summary statistics (EUR and EAS) and bim file, plus 1000 Genomes EUR and EAS LD reference panels trimmed to chromosome 22.

**Use Case**: PRS-CSx needs multi-population summary statistics, a target bim file, and LD reference panels. The official panels are about 4.5 GB each and only ship as one tarball per population, so this task streams each tarball, keeps only the chromosome 22 block file, and repackages it with the same directory layout.

**Download size warning**: Each panel tarball must be streamed in full to reach chromosome 22, so a run transfers roughly 9 GB (nothing large is stored on disk, but expect several minutes to tens of minutes depending on bandwidth).

**Inputs**:
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/bcftools:1.19`)

**Outputs**:
- `eur_sumstats` (File): Example EUR GWAS summary statistics (chromosome 22, 1000 SNPs)
- `eas_sumstats` (File): Example EAS GWAS summary statistics (chromosome 22, 1000 SNPs)
- `bim_file` (File): Example target dataset PLINK bim file (chromosome 22, 1000 SNPs)
- `eur_ref_tarball` (File): EUR 1000 Genomes LD reference panel tarball with chromosome 22 only
- `eas_ref_tarball` (File): EAS 1000 Genomes LD reference panel tarball with chromosome 22 only
- `snpinfo_file` (File): 1000 Genomes PRS-CSx SNP information file filtered to chromosome 22

**Data Source**: Example files from https://github.com/getian107/PRScsx (pinned commit `bdf5f30`); LD panels from https://personal.broadinstitute.org/hhuang//public//PRS-CSx/Reference/1KG

**Example Usage**:
```wdl
call testdata.download_prscsx_data { }

call prscsx_tasks.prscsx {
  input:
    sample_name = "demo_trait",
    sumstats_files = [download_prscsx_data.eur_sumstats, download_prscsx_data.eas_sumstats],
    n_gwas = [200000, 100000],
    populations = ["EUR", "EAS"],
    bim_file = download_prscsx_data.bim_file,
    ref_tarballs = [download_prscsx_data.eur_ref_tarball, download_prscsx_data.eas_ref_tarball],
    snpinfo_file = download_prscsx_data.snpinfo_file,
    chromosomes = "22"
}
```

### convert_sumstats_to_gwaslab

Converts simple summary statistics tables into the GWASLab-style table used by `ww-gwaslab` and `ww-gwas-meta`, so that tool-specific example data (PRS-CSx, MultiSuSiE) can be used as input to the pipeline.

**Use Case**: The PRS-CSx and MultiSuSiE example data are `SNP`, `A1`, `A2`, `BETA`, plus `SE` or `P` tables with no chromosome or position. This task adds `CHR` and `POS` (from a PLINK bim file, or synthetic ascending positions if none is given), derives `SE` from `BETA` and `P` or `P` from `BETA` and `SE` when one is missing, and writes `SNPID`, `rsID`, `CHR`, `POS`, `EA`, `NEA`, `BETA`, `SE`, `P`. When deriving `SE`, rows with a `BETA` of exactly 0 are dropped because `SE` cannot be recovered. The conversion script (`convert_sumstats_to_gwaslab.py`) lives in `modules/ww-testdata/` and is downloaded by the task at runtime.

**Inputs**:
- `sumstats` (Array[File]): Summary statistics files with columns `SNP`, `A1`, `A2`, `BETA`, and at least one of `SE` or `P`
- `bim_file` (File?): Optional PLINK bim file giving `CHR` and `POS` by SNP ID; variants not in the bim file are dropped
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/gwaslab:4.2.1`, needs curl, pandas, and scipy)

**Outputs**:
- `gwaslab_sumstats` (Array[File]): One converted file per input, in the same order

**Example Usage**:
```wdl
call testdata.download_prscsx_data { }

call testdata.convert_sumstats_to_gwaslab {
  input:
    sumstats = [download_prscsx_data.eur_sumstats, download_prscsx_data.eas_sumstats],
    bim_file = download_prscsx_data.bim_file
}
```

### simulate_gwas_from_pgen

Simulates per-population GWAS summary statistics from the genotypes of a PLINK 2 fileset.

**Use Case**: LD-based steps such as clumping and fine-mapping need summary statistics that are consistent with the LD of a genotype reference panel, with variant IDs that match it. This task plants a few evenly spaced common variants (minor allele frequency of at least 0.2) with the same effect on a standardized quantitative phenotype, splits the samples into populations by taking every n-th sample, and runs a PLINK 2 linear regression (`--glm`) in each. Because the statistics come from the real genotypes, signals appear as clusters of variants in LD with the causal variant, as in a real GWAS. The simulation script (`simulate_gwas_from_pgen.sh`) lives in `modules/ww-testdata/` and is downloaded by the task at runtime.

**Inputs**:
- `pgen`, `pvar`, `psam` (File): PLINK 2 fileset to simulate from
- `n_populations` (Int): Number of populations to create, named `POP1`, `POP2`, ... (default: 2)
- `n_signals` (Int): Number of evenly spaced common variants given a real effect (default: 3)
- `effect_size` (Float): Effect of each copy of the counted allele at a signal variant on the phenotype before standardization (default: 0.3)
- `seed` (Int): Random seed for reproducibility (default: 42)
- `cpu_cores` (Int): CPU allocation (default: 2)
- `memory_gb` (Int): Memory allocation (default: 8)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/plink:2.0.0-b.1.6`, needs PLINK 2, bash, awk, and wget)

**Outputs**:
- `sumstats` (Array[File]): Per-population summary statistics (`SNPID`, `rsID`, `CHR`, `POS`, `EA`, `NEA`, `BETA`, `SE`, `P`), where `SNPID` and `rsID` are the pvar variant ID
- `min_sample_size` (Int): Number of samples in the smallest population (populations differ by at most one sample), for use as the GWAS sample size

**Example Usage**:
```wdl
call testdata.simulate_gwas_from_pgen {
  input:
    pgen = vcf_to_pgen.pgen,
    pvar = vcf_to_pgen.pvar,
    psam = vcf_to_pgen.psam
}
```

### download_glimpse2_truth_vcf

Downloads high-coverage truth genotypes from 1000 Genomes for GLIMPSE2 concordance validation. Uses the same high-coverage phased dataset as the reference panel but extracts only the validation sample.

**Use Case**: After imputation, you often want to evaluate accuracy by comparing imputed genotypes against high-confidence "truth" genotypes. This task downloads truth genotypes for a specific sample from the 1000 Genomes high-coverage dataset, which can be used with `glimpse2_concordance` to compute imputation accuracy metrics.

**Inputs**:
- `chromosome` (String): Chromosome to download (default: "chr1")
- `region` (String): Genomic region to extract (default: "chr1:1-2000000"). Must match the chromosome parameter.
- `sample_name` (String): Sample to extract as truth (default: "NA12878"). Must be in the high-coverage dataset.
- `cpu_cores` (Int): CPU allocation (default: 2)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/bcftools:1.19`)

**Outputs**:
- `truth_vcf` (File): Truth VCF file with high-confidence genotypes for concordance evaluation
- `truth_vcf_index` (File): Index file for the truth VCF

**Data Source**: 1000 Genomes high-coverage phased data (http://ftp.1000genomes.ebi.ac.uk/)

**Example Usage**:
```wdl
# For evaluating imputation accuracy
call testdata.download_glimpse2_truth_vcf {
  input:
    chromosome = "chr1",
    region = "chr1:1-10000000",
    sample_name = "NA12878"
}

call glimpse2_tasks.glimpse2_concordance {
  input:
    imputed_vcf = my_imputed_vcf,
    imputed_vcf_index = my_imputed_vcf_index,
    truth_vcf = download_glimpse2_truth_vcf.truth_vcf,
    truth_vcf_index = download_glimpse2_truth_vcf.truth_vcf_index,
    output_prefix = "imputation_accuracy"
}
```

### generate_sjl_data

Generates synthetic tile and border points data for testing the `ww-sjl` module and `ww-jetlag` pipeline. Rather than downloading real data, this task uses an inline R script to create small, well-formed data frames with matching timezone and latitude values that exercise the full SJL matching logic.

**Inputs**:
- `year` (Int): Year to embed in the synthetic data (default: 2022)
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/r-utils:0.1.0`)

**Outputs**:
- `tile_rds` (File): Synthetic tile RDS file with 5 geographic points across two timezones
- `border_points_csv` (File): Synthetic border points CSV with matching timezone/latitude entries and sunrise/sunset averages in seconds from midnight

### generate_metal_gwas_data

Generates small synthetic GWAS summary statistics files (one per study) for testing the `ww-metal` module. All studies share the same markers; every 25th marker carries a true effect (beta 0.3) and the rest are null, with per-study seeded noise so output is reproducible. Generated with an inline Python script (standard library only), so no downloads are needed.

**Inputs**:
- `num_studies` (Int): Number of synthetic studies (files) to generate (default: 3)
- `num_markers` (Int): Number of markers per study (default: 500)
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 2)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/python-utils:0.1.0`)

**Outputs**:
- `gwas_files` (Array[File]): Tab-delimited summary statistics files with columns `MarkerName`, `Allele1`, `Allele2`, `Freq1`, `Beta`, `SE`, `P`, `N`

### download_pao1_ref

Downloads the Pseudomonas aeruginosa PAO1 reference genome (FASTA + GTF + GFF3) from NCBI RefSeq (assembly GCF_000006765.1 / ASM676v1) for use in bacterial RNA-seq test runs. The downloaded GTF uses the classic NCBI bacterial layout (~5573 CDS rows, ~5697 gene rows, only ~106 exon rows for tRNAs/rRNAs), making it the canonical input for testing the `ww-gffread` `normalize_gtf` task. The GFF3 is the same annotation in GFF3 form, used for testing the `ww-gffread` `gff3_to_gtf` task.

**Inputs**:
- `output_prefix` (String): Prefix used for output filenames (default: "pao1")
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/samtools:1.11`)

**Outputs**:
- `fasta` (File): PAO1 reference genome FASTA (sequence: NC_002516.2)
- `fasta_index` (File): Samtools FASTA index (.fai)
- `dict` (File): Samtools FASTA dictionary file (.dict)
- `gtf` (File): NCBI RefSeq GTF annotation for PAO1
- `gff3` (File): NCBI RefSeq GFF3 annotation for PAO1

### generate_multisusie_data

Generates synthetic multi-ancestry GWAS summary statistics and LD matrices for three populations (POP1, POP2, POP3) for zero-config testing of `ww-multisusie`. Genotypes are simulated with AR(1) correlation between neighboring variants (LD blocks) and population-specific allele frequencies. Two causal variants are planted: `rs11` (shared across all three populations) and `rs31` (POP1 only). The outcome is scaled to variance 1 in every population, so `var_y` is 1.0 for all populations, and the GWAS sample size equals `n_samples`. The simulation script (`generate_multisusie_data.py`) lives in `modules/ww-multisusie/` and is downloaded by the task at runtime.

**Inputs**:
- `n_samples` (Int): Number of simulated individuals per population, also the GWAS sample size (default: 500)
- `n_variants` (Int): Number of simulated variants, at least 31 so both causal variants are included (default: 50)
- `seed` (Int): Random seed for reproducibility (default: 42)
- `cpu_cores` (Int): CPU allocation (default: 1)
- `memory_gb` (Int): Memory allocation (default: 4)
- `docker_image` (String): Docker image to use for this task (default: `getwilds/multisusie:1.0`)

**Outputs**:
- `population_names` (Array[String]): Names of the three simulated populations (POP1, POP2, POP3)
- `sumstats` (Array[File]): Per-population summary statistics files (`SNP`, `A1`, `A2`, `BETA`, `SE`), one per population
- `ld_matrices` (Array[File]): Per-population LD correlation matrices (tab-delimited, no header), one per population

**Data Source**: Simulated (no network access needed beyond downloading the script)

**Example Usage**:
```wdl
call testdata.generate_multisusie_data { }
call multisusie_tasks.multisusie_rss {
  input:
    sample_name = "demo_locus",
    population_names = generate_multisusie_data.population_names,
    sumstats = generate_multisusie_data.sumstats,
    ld_matrices = generate_multisusie_data.ld_matrices,
    population_sizes = [500, 500, 500],
    var_y = [1.0, 1.0, 1.0],
    mac_threshold = 0
}
```

## Data Sources

All reference data is downloaded from authoritative public repositories:

- **UCSC Genome Browser**: Reference genomes and annotations
- **GENCODE**: Human transcriptome annotations and sequences
- **GATK Test Data**: Example FASTQ, CRAM, and BAM files
- **ichorCNA Repository**: Copy number analysis references
- **AnnotSV Repository**: Structural variant test data
- **NCBI dbSNP**: Latest dbSNP variant database
- **EBI 1000 Genomes FTP**: Mills and 1000G gold standard known indels
- **GATK Resource Bundle**: gnomAD population frequencies
- **GLIMPSE Repository**: Genetic maps for imputation (https://github.com/odelaneau/GLIMPSE)
- **1000 Genomes High-Coverage**: Phased reference panels for GLIMPSE2 imputation
- **1000 Genomes Phase 3**: Low-coverage sequencing data with genotype likelihoods for imputation testing
- **Bioconductor pasilla package**: Example RNA-seq count data for DESeq2 testing
- **ShapeMapper Repository**: TPP riboswitch RNA structure probing example data
- **Swiss Institute of Bioinformatics**: Minimal Cell Ranger reference (chr21/22) for single-cell testing
- **UniProt**: E. coli K-12 reference proteome for DIAMOND protein alignment testing
- **JCAST Repository**: rMATS output test files for alternative splicing proteomics testing
- **NCBI RefSeq**: Pseudomonas aeruginosa PAO1 reference assembly (GCF_000006765.1) for bacterial RNA-seq testing
- **10X Genomics**: 2,500 Wistar Rat PBMC example HDF5 matrix for single-cell analysis testing
- **Simulated**: Synthetic multi-ancestry summary statistics and LD matrices for MultiSuSiE testing (generated, not downloaded)

Data integrity is maintained through the use of stable URLs and version-pinned resources.

## Requirements

### Runtime Dependencies
- **Containers**: `getwilds/samtools:1.11`, `getwilds/awscli:2.27.49`, `getwilds/bcftools:1.19`, `getwilds/deseq2:1.40.2`, `getwilds/r-utils:0.1.0`, `getwilds/multisusie:1.0`
- **Tools**: samtools (for FASTA indexing and BAM processing), bcftools (for VCF processing), curl, aws CLI, R with DESeq2 and pasilla packages
- **Network**: Internet access required for data downloads

### Resource Requirements
- **CPU**: 1-2 cores (configurable)
- **Memory**: 2-4 GB (configurable)
- **Storage**: Varies by dataset (chr22: ~50MB, chr1: ~250MB)

## Integration with WILDS Ecosystem

This module is specifically designed to support other WILDS modules:

- **ww-star**: RNA-seq alignment (requires reference FASTA + GTF)
- **ww-salmon**: RNA-seq quantification (requires transcriptome FASTA)
- **ww-bwa**: DNA alignment (requires reference FASTA)
- **ww-deseq2**: Differential expression analysis (uses individual count files from `generate_pasilla_counts`)
- **ww-ichorcna**: Copy number analysis (requires ichorCNA reference files)
- **ww-annotsv**: Structural variant annotation (requires test VCF)
- **ww-shapemapper**: RNA structure analysis (uses TPP riboswitch example data from `download_shapemapper_data`)
- **ww-cellranger**: Single-cell RNA-seq analysis (uses minimal reference from `download_test_cellranger_ref`)
- **ww-diamond**: Protein sequence alignment (uses E. coli proteome from `create_diamond_data`)
- **ww-pairtree**: Cancer phylogeny reconstruction (uses synthetic daughter-line VCFs from `create_pairtree_vcfs`)
- **ww-colabfold**: Protein structure prediction (uses Trp-cage miniprotein from `create_test_protein_fasta`)
- **ww-alphafold3**: Biomolecular structure prediction (uses an AlphaFold 3 input JSON for the Trp-cage miniprotein from `create_test_alphafold3_json`)
- **ww-annovar**: Variant annotation (uses gnomAD VCF from `download_gnomad_vcf`)
- **ww-glimpse2**: Genotype imputation (uses genetic maps, reference panels, and GL VCFs from GLIMPSE2 tasks)
- **ww-consensus**: Consensus variant calling (uses gnomAD VCF from `download_gnomad_vcf`)
- **ww-sjl / ww-jetlag**: Solar Jetlag tile processing (uses synthetic tile and border points from `generate_sjl_data`)
- **ww-metal**: GWAS meta-analysis (uses synthetic summary statistics from `generate_metal_gwas_data`)
- **ww-jcast**: Alternative splicing proteomics (uses rMATS test data from `download_jcast_test_data`)
- **ww-umi-tools**: UMI-aware deduplication (uses synthetic UMI-tagged BAMs from `inject_synthetic_umis` for zero-config testing)
- **ww-seurat**: Single-cell RNA-seq analysis (uses 10X filtered H5 matrix from `download_10x_h5_data`)
- **ww-cellbender**: Ambient RNA removal from scRNA-seq data (uses 10X raw H5 matrix from `download_10x_raw_h5_data`)
- **ww-multisusie**: Multi-ancestry fine-mapping (uses synthetic summary statistics and LD matrices from `generate_multisusie_data` for zero-config testing)
- **Variant calling workflows**: GATK best practices (requires dbSNP, known indels, gnomAD)

By centralizing test data downloads, `ww-testdata` enables:
- Consistent data across all WILDS workflows
- Efficient GitHub Actions testing (download only needed data)
- Simplified module development and testing
- Clear documentation of data dependencies
- Built-in validation to ensure data integrity
- Realistic testing scenarios that mirror production workflows

## Module Development

This module is automatically tested as part of the WILDS WDL Library CI/CD pipeline using:
- Multiple WDL executors (Cromwell, miniWDL, Sprocket)
- Network connectivity validation
- Cross-platform compatibility testing
- Automated output validation

## Support

For questions specific to this module or to contribute improvements, please see the [WILDS WDL Library repository](https://github.com/getwilds/wilds-wdl-library).

For questions, bugs, and/or feature requests, reach out to the Fred Hutch Office of the Chief Data Officer (OCDO) at wilds@fredhutch.org, or open an issue on the [WILDS WDL Library issue tracker](https://github.com/getwilds/wilds-wdl-library/issues).

## Contributing

If you would like to contribute to this WILDS WDL module, please see our [contributing guidelines](https://github.com/getwilds/wilds-wdl-library/blob/main/.github/CONTRIBUTING.md) for more details.

## License

Distributed under the MIT License. See `LICENSE` for details.
