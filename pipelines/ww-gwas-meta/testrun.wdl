version 1.0

import "../../modules/ww-testdata/ww-testdata.wdl" as ww_testdata
import "./ww-gwas-meta.wdl" as gwas_meta_workflow

struct PopulationInfo {
    String name
    File sumstats
    Int n_gwas
    String? snpid_col
    String? rsid_col
    String? chrom_col
    String? pos_col
    String? ea_col
    String? nea_col
    String? beta_col
    String? se_col
    String? p_col
    String? eaf_col
    String? n_col
    File? ld_matrix
    Float? var_y
}

workflow gwas_meta_example {
  # Auto-download a small GWAS summary statistics file with intentionally messy records
  call ww_testdata.download_gwaslab_test_data { }

  # The example file is reused as two populations. The PRS-CSx and MultiSuSiE legs are not
  # exercised here because they need an LD reference and LD matrices, so this run covers
  # per-population QC, plots, and the cross-population alignment of summary statistics,
  # and METAL meta-analysis (see the ww-prscsx and ww-multisusie testruns for those tools)
  PopulationInfo population_one = object {
    name: "POP1",
    sumstats: download_gwaslab_test_data.sumstats,
    n_gwas: 160000,
    eaf_col: "EAF",
    n_col: "N"
  }

  PopulationInfo population_two = object {
    name: "POP2",
    sumstats: download_gwaslab_test_data.sumstats,
    n_gwas: 160000,
    eaf_col: "EAF",
    n_col: "N"
  }

  call gwas_meta_workflow.gwas_meta { input:
      populations = [population_one, population_two],
      sample_name = "demo_trait",
      genome_build = "19",
      cpu_cores = 1,
      memory_gb = 4
  }

  output {
    Array[File] qc_sumstats = gwas_meta.qc_sumstats
    Array[File] qc_logs = gwas_meta.qc_logs
    Array[File] mqq_plots = gwas_meta.mqq_plots
    Array[File] aligned_sumstats = gwas_meta.aligned_sumstats
    File? shared_variants = gwas_meta.shared_variants
    File? metal_results = gwas_meta.metal_results
    File? metal_log = gwas_meta.metal_log
  }
}
