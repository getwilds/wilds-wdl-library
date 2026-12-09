## WILDS WDL module for METAL, a tool for meta-analysis of genome-wide association study (GWAS) summary statistics.
## Designed to be a modular component within the WILDS ecosystem that can be used
## independently or integrated with other WILDS workflows.

version 1.0

task meta_analysis {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Combine GWAS summary statistics from multiple studies using METAL (inverse-variance weighted or sample-size weighted meta-analysis)"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-metal/ww-metal.wdl"
    outputs: {
        meta_results: "Tab-delimited meta-analysis results with one row per marker",
        meta_results_info: "METAL info file describing the input files and settings used for the meta-analysis",
        metal_log: "METAL standard output log, including the number of markers processed and genomic control lambda values"
    }
    topic: "genomics,dna_polymorphism,statistics_and_probability"
    species: "human,eukaryote"
    operation: "analysis"
    input_sample_required: "input_files:sequence_variations:tsv"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "meta_results:sequence_variations:tsv,meta_results_info:textual_format:txt"
    output_reference: "none"
  }

  parameter_meta {
    input_files: "GWAS summary statistics files, one per study (plain text or gzipped, with a header row)"
    output_prefix: "Prefix for output files; METAL appends '1' and the .tbl suffix (e.g. <prefix>1.tbl)"
    scheme: "Meta-analysis scheme: STDERR (inverse-variance weighted effect sizes) or SAMPLESIZE (sample-size weighted p-values)"
    separator: "Column separator in the input files (TAB, WHITESPACE, COMMA, SPACE, or SEMICOLON)"
    marker_column: "Header of the column holding marker identifiers"
    allele1_column: "Header of the column holding the effect allele"
    allele2_column: "Header of the column holding the other allele"
    effect_column: "Header of the column holding effect sizes (required for the STDERR scheme)"
    stderr_column: "Header of the column holding standard errors (required for the STDERR scheme)"
    pvalue_column: "Header of the column holding p-values"
    weight_column: "Header of the column holding per-marker sample sizes (required for the SAMPLESIZE scheme)"
    freq_column: "Header of the column holding the effect allele frequency; if set, METAL reports the average and min/max frequency"
    genomic_control: "Apply genomic control correction to each input study before meta-analysis"
    heterogeneity: "Also compute heterogeneity statistics (Cochran's Q test and I-squared)"
    cpu_cores: "Number of CPU cores allocated for the task (METAL is single-threaded)"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    Array[File] input_files
    String output_prefix = "metal_results"
    String scheme = "STDERR"
    String separator = "TAB"
    String marker_column = "MarkerName"
    String allele1_column = "Allele1"
    String allele2_column = "Allele2"
    String effect_column = "Beta"
    String stderr_column = "SE"
    String pvalue_column = "P"
    String? weight_column
    String? freq_column
    Boolean genomic_control = false
    Boolean heterogeneity = true
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/metal:2020-05-05"
  }

  command <<<
    set -eo pipefail

    # METAL is driven by a script of commands, so build one from the task inputs
    {
      echo "SCHEME ~{scheme}"
      echo "SEPARATOR ~{separator}"
      echo "MARKERLABEL ~{marker_column}"
      echo "ALLELELABELS ~{allele1_column} ~{allele2_column}"
      echo "EFFECTLABEL ~{effect_column}"
      echo "STDERRLABEL ~{stderr_column}"
      echo "PVALUELABEL ~{pvalue_column}"
      ~{if defined(weight_column) then 'echo "WEIGHTLABEL ~{weight_column}"' else ""}
      ~{if defined(freq_column) then 'echo "FREQLABEL ~{freq_column}"' else ""}
      ~{if defined(freq_column) then 'echo "AVERAGEFREQ ON"' else ""}
      ~{if defined(freq_column) then 'echo "MINMAXFREQ ON"' else ""}
      ~{if genomic_control then 'echo "GENOMICCONTROL ON"' else ""}
      for input_file in ~{sep=" " input_files}; do
        echo "PROCESS ${input_file}"
      done
      echo "OUTFILE ~{output_prefix} .tbl"
      ~{if heterogeneity then 'echo "ANALYZE HETEROGENEITY"' else 'echo "ANALYZE"'}
      echo "QUIT"
    } > metal_script.txt

    cat metal_script.txt
    metal metal_script.txt 2>&1 | tee metal.log
  >>>

  output {
    File meta_results = "~{output_prefix}1.tbl"
    File meta_results_info = "~{output_prefix}1.tbl.info"
    File metal_log = "metal.log"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}
