## WILDS WDL module for GWASLab.
## Standardizes, quality-controls, and visualizes genome-wide association study (GWAS)
## summary statistics using GWASLab (https://cloufield.github.io/gwaslab/).
## Designed to be used either standalone or as a component in larger GWAS workflows.

version 1.0

#### TASK DEFINITIONS ####

task sumstats_qc {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Loads GWAS summary statistics into GWASLab, standardizes column names and variant IDs, runs basic quality control (ID, chromosome, position, allele, and statistic sanity checks, indel normalization, sorting), and writes the cleaned summary statistics"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-gwaslab/ww-gwaslab.wdl"
    outputs: {
        qc_sumstats: "Cleaned summary statistics in GWASLab format (tab-delimited, gzip-compressed) with an added STATUS column",
        qc_log: "GWASLab processing log describing every QC step and the number of variants affected"
    }
    topic: "genomics,gwas"
    species: "human"
    operation: "quality_control"
    input_sample_required: "sumstats:gwas_summary_statistics:textual_format"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "qc_sumstats:gwas_summary_statistics:textual_format,qc_log:log:textual_format"
    output_reference: "none"
  }

  parameter_meta {
    sumstats: "GWAS summary statistics file (delimited text, optionally gzip-compressed) with a header row"
    sample_name: "Name identifier for the summary statistics, used as the output file prefix"
    genome_build: "Genome build of the summary statistics: 19 (GRCh37/hg19), 38 (GRCh38/hg38), or 99 (unknown)"
    snpid_col: "Name of the variant ID column in the input file"
    chrom_col: "Name of the chromosome column in the input file"
    pos_col: "Name of the base-pair position column in the input file"
    ea_col: "Name of the effect allele column in the input file"
    nea_col: "Name of the non-effect allele column in the input file"
    beta_col: "Name of the effect size (beta) column in the input file"
    se_col: "Name of the standard error column in the input file"
    p_col: "Name of the P-value column in the input file"
    rsid_col: "Name of the rsID column in the input file (leave unset if not present)"
    eaf_col: "Name of the effect allele frequency column in the input file (leave unset if not present)"
    n_col: "Name of the sample size column in the input file (leave unset if not present)"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File sumstats
    String sample_name
    String genome_build = "99"
    String snpid_col = "SNPID"
    String chrom_col = "CHR"
    String pos_col = "POS"
    String ea_col = "EA"
    String nea_col = "NEA"
    String beta_col = "BETA"
    String se_col = "SE"
    String p_col = "P"
    String? rsid_col
    String? eaf_col
    String? n_col
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/gwaslab:4.2.1"
  }

  command <<<
    set -eo pipefail

    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -so gwaslab_qc.py \
      "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwaslab-module/modules/ww-gwaslab/gwaslab_qc.py"

    python gwaslab_qc.py \
      --sumstats "~{sumstats}" \
      --output-prefix "~{sample_name}.qc" \
      --genome-build "~{genome_build}" \
      --snpid-col "~{snpid_col}" \
      --chrom-col "~{chrom_col}" \
      --pos-col "~{pos_col}" \
      --ea-col "~{ea_col}" \
      --nea-col "~{nea_col}" \
      --beta-col "~{beta_col}" \
      --se-col "~{se_col}" \
      --p-col "~{p_col}" \
      --rsid-col "~{default="" rsid_col}" \
      --eaf-col "~{default="" eaf_col}" \
      --n-col "~{default="" n_col}"
  >>>

  output {
    File qc_sumstats = "~{sample_name}.qc.gwaslab.tsv.gz"
    File qc_log = "~{sample_name}.qc.gwaslab.log"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task plot_manhattan_qq {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Generates a Manhattan plot, a QQ plot, or a combined Manhattan and QQ plot from GWASLab-format summary statistics"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-gwaslab/ww-gwaslab.wdl"
    outputs: {
        plot: "PNG image of the requested Manhattan and/or QQ plot"
    }
    topic: "genomics,gwas"
    species: "human"
    operation: "visualisation"
    input_sample_required: "sumstats:gwas_summary_statistics:textual_format"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "plot:plot:png"
    output_reference: "none"
  }

  parameter_meta {
    sumstats: "Summary statistics in GWASLab format, such as the qc_sumstats output of sumstats_qc (tab-delimited, optionally gzip-compressed)"
    sample_name: "Name identifier for the summary statistics, used as the output file prefix"
    genome_build: "Genome build of the summary statistics: 19 (GRCh37/hg19), 38 (GRCh38/hg38), or 99 (unknown)"
    plot_mode: "Plot type: mqq (Manhattan and QQ side by side), m (Manhattan only), or qq (QQ only)"
    significance_level: "Genome-wide significance P-value threshold drawn on the Manhattan plot, as a string (e.g. 5e-8)"
    dpi: "Resolution of the output image in dots per inch"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File sumstats
    String sample_name
    String genome_build = "99"
    String plot_mode = "mqq"
    String significance_level = "5e-8"
    Int dpi = 150
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/gwaslab:4.2.1"
  }

  command <<<
    set -eo pipefail

    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -so gwaslab_plot.py \
      "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwaslab-module/modules/ww-gwaslab/gwaslab_plot.py"

    # Use a non-interactive matplotlib backend since there is no display
    MPLBACKEND=Agg python gwaslab_plot.py \
      --sumstats "~{sumstats}" \
      --output-prefix "~{sample_name}" \
      --genome-build "~{genome_build}" \
      --plot-mode "~{plot_mode}" \
      --significance-level "~{significance_level}" \
      --dpi ~{dpi}
  >>>

  output {
    File plot = "~{sample_name}.~{plot_mode}.png"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task export_sumstats {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Converts GWASLab-format summary statistics (such as the qc_sumstats output of sumstats_qc) for one or more populations into SNP, A1, A2, BETA, SE tables, the input format of PRS-CSx and MultiSuSiE. Optionally restricts all populations to the same allele-aligned variants in the same order, as MultiSuSiE requires"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-gwaslab/ww-gwaslab.wdl"
    outputs: {
        formatted_sumstats: "Per-population tab-delimited tables with columns SNP, A1, A2, BETA, SE, in the same order as the input populations, ready for the sumstats_files input of ww-prscsx or the sumstats input of ww-multisusie",
        shared_variants: "Only when align_populations is true: the variants shared by all populations (SNP column, CHR, POS, EA, NEA) in the row order of the output tables, useful for subsetting LD matrices to the same variants"
    }
    topic: "genomics,gwas"
    species: "human"
    operation: "format_conversion"
    input_sample_required: "sumstats:gwas_summary_statistics:textual_format"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "formatted_sumstats:gwas_summary_statistics:tabular_format,shared_variants:variant_list:tabular_format"
    output_reference: "none"
  }

  parameter_meta {
    sumstats: "GWASLab-format summary statistics, one per population (such as the qc_sumstats outputs of sumstats_qc)"
    population_names: "Population names, in the same order as sumstats (used to name the output files)"
    snp_column: "GWASLab column to write as the SNP column: rsID or SNPID"
    align_populations: "If true, keep only variants shared by all populations, aligned and identically ordered (for MultiSuSiE)"
    region: "Optional region as CHR:START-END (inclusive); if set, all populations are restricted to variants inside it before any alignment"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    Array[File] sumstats
    Array[String] population_names
    String snp_column = "rsID"
    Boolean align_populations = false
    String? region
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/gwaslab:4.2.1"
  }

  command <<<
    set -eo pipefail

    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -so gwaslab_export.py \
      "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwaslab-module/modules/ww-gwaslab/gwaslab_export.py"

    python gwaslab_export.py \
      --sumstats ~{sep=" " sumstats} \
      --population-names ~{sep=" " population_names} \
      --snp-column "~{snp_column}" \
      ~{true="--align-populations" false="" align_populations} \
      ~{if defined(region) then "--region " + region else ""}
  >>>

  output {
    Array[File] formatted_sumstats = read_lines("formatted_sumstats_manifest.txt")
    File? shared_variants = "shared_variants.tsv"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}
