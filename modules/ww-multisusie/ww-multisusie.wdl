## WILDS WDL module for MultiSuSiE multi-ancestry statistical fine-mapping.
## Wraps the MultiSuSiE Python package (multisusie_rss) to compute posterior inclusion
## probabilities and credible sets from per-population GWAS summary statistics and LD matrices.
## Designed to be a modular component within the WILDS ecosystem that can be used
## independently or integrated with other WILDS workflows.

version 1.0

#### TASK DEFINITIONS ####

task multisusie_rss {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Runs MultiSuSiE multi-ancestry fine-mapping from per-population GWAS summary statistics and LD matrices"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-multisusie/ww-multisusie.wdl"
    outputs: {
        pip: "Tab-delimited table of posterior inclusion probabilities plus per-population posterior effect sizes and standard deviations for every variant",
        credible_sets: "Tab-delimited table of credible sets passing the purity filter, with purity, coverage, size and member variant IDs"
    }
  }

  parameter_meta {
    sample_name: "Name prefix for output files (e.g., the locus or trait being fine-mapped)"
    population_names: "Names of the populations/ancestries, in the same order as sumstats, ld_matrices, population_sizes and var_y"
    sumstats: "One tab-delimited summary statistics file per population with a header line and columns SNP, BETA, SE (A1 and A2 optional). All files must list the same variants in the same order"
    ld_matrices: "One tab-delimited LD correlation matrix per population (no header, P x P, same variant order as sumstats)"
    population_sizes: "GWAS sample size for each population"
    var_y: "Sample variance of the outcome in each population"
    rho: "Cross-population effect size correlation (scalar applied to all population pairs)"
    max_causal_variants: "Maximum number of causal variants (L)"
    coverage: "Minimum coverage of each credible set"
    min_abs_corr: "Minimum absolute correlation between variants in a credible set (purity filter)"
    mac_threshold: "Variants with minor allele count below this value in a population are censored in that population"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    String sample_name
    Array[String] population_names
    Array[File] sumstats
    Array[File] ld_matrices
    Array[Int] population_sizes
    Array[Float] var_y
    Float rho = 0.75
    Int max_causal_variants = 10
    Float coverage = 0.95
    Float min_abs_corr = 0.5
    Float mac_threshold = 20
    Int cpu_cores = 2
    Int memory_gb = 8
    String docker_image = "getwilds/multisusie:1.0"
  }

  command <<<
    set -eo pipefail

    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -so multisusie_rss.py \
      "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-multisusie-module/modules/ww-multisusie/multisusie_rss.py"

    python multisusie_rss.py \
      --population-names ~{sep=" " population_names} \
      --sumstats ~{sep=" " sumstats} \
      --ld-matrices ~{sep=" " ld_matrices} \
      --population-sizes ~{sep=" " population_sizes} \
      --var-y ~{sep=" " var_y} \
      --prefix "~{sample_name}" \
      --rho ~{rho} \
      --max-causal-variants ~{max_causal_variants} \
      --coverage ~{coverage} \
      --min-abs-corr ~{min_abs_corr} \
      --mac-threshold ~{mac_threshold}
  >>>

  output {
    File pip = "~{sample_name}.pip.tsv"
    File credible_sets = "~{sample_name}.credible_sets.tsv"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}
