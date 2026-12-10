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
  # Run 1: QC, METAL, and PRS-CSx on the PRS-CSx example data (chromosome 22, EUR and EAS).
  # The example statistics are converted to GWASLab format using the example bim file.
  call ww_testdata.download_prscsx_data { }

  call ww_testdata.convert_sumstats_to_gwaslab as convert_prscsx_sumstats { input:
      sumstats = [download_prscsx_data.eur_sumstats, download_prscsx_data.eas_sumstats],
      bim_file = download_prscsx_data.bim_file
  }

  PopulationInfo eur = object {
    name: "EUR",
    sumstats: convert_prscsx_sumstats.gwaslab_sumstats[0],
    n_gwas: 200000,
    snpid_col: "SNPID",
    rsid_col: "rsID"
  }

  PopulationInfo eas = object {
    name: "EAS",
    sumstats: convert_prscsx_sumstats.gwaslab_sumstats[1],
    n_gwas: 100000,
    snpid_col: "SNPID",
    rsid_col: "rsID"
  }

  call gwas_meta_workflow.gwas_meta as prscsx_run { input:
      populations = [eur, eas],
      sample_name = "demo_prscsx",
      genome_build = "19",
      prscsx_snp_column = "rsID",
      bim_file = download_prscsx_data.bim_file,
      ref_tarballs = [download_prscsx_data.eur_ref_tarball, download_prscsx_data.eas_ref_tarball],
      snpinfo_file = download_prscsx_data.snpinfo_file,
      ref_panel = "1kg",
      prscsx_chromosomes = "22",
      prscsx_phi = 0.01,
      prscsx_n_iter = 100,
      prscsx_n_burnin = 50,
      prscsx_seed = 42,
      prscsx_cpu_cores = 2,
      prscsx_memory_gb = 8,
      cpu_cores = 1,
      memory_gb = 4
  }

  # Run 2: QC, METAL, and MultiSuSiE on synthetic multi-ancestry data (3 populations, 50 variants).
  # The synthetic variants are assigned ascending positions in the same order as the LD matrices,
  # so the aligned variants (sorted by position during QC) line up with the LD rows.
  call ww_testdata.generate_multisusie_data { }

  call ww_testdata.convert_sumstats_to_gwaslab as convert_multisusie_sumstats { input:
      sumstats = generate_multisusie_data.sumstats
  }

  PopulationInfo pop_one = object {
    name: "POP1",
    sumstats: convert_multisusie_sumstats.gwaslab_sumstats[0],
    n_gwas: 500,
    snpid_col: "SNPID",
    rsid_col: "rsID",
    ld_matrix: generate_multisusie_data.ld_matrices[0],
    var_y: 1.0
  }

  PopulationInfo pop_two = object {
    name: "POP2",
    sumstats: convert_multisusie_sumstats.gwaslab_sumstats[1],
    n_gwas: 500,
    snpid_col: "SNPID",
    rsid_col: "rsID",
    ld_matrix: generate_multisusie_data.ld_matrices[1],
    var_y: 1.0
  }

  PopulationInfo pop_three = object {
    name: "POP3",
    sumstats: convert_multisusie_sumstats.gwaslab_sumstats[2],
    n_gwas: 500,
    snpid_col: "SNPID",
    rsid_col: "rsID",
    ld_matrix: generate_multisusie_data.ld_matrices[2],
    var_y: 1.0
  }

  call gwas_meta_workflow.gwas_meta as multisusie_run { input:
      populations = [pop_one, pop_two, pop_three],
      sample_name = "demo_locus",
      genome_build = "99",
      multisusie_snp_column = "rsID",
      multisusie_mac_threshold = 0,
      cpu_cores = 1,
      memory_gb = 4,
      multisusie_cpu_cores = 2,
      multisusie_memory_gb = 8
  }

  output {
    Array[File] prscsx_run_qc_sumstats = prscsx_run.qc_sumstats
    Array[File] prscsx_run_mqq_plots = prscsx_run.mqq_plots
    File? prscsx_run_metal_results = prscsx_run.metal_results
    Array[File]? prscsx_run_prscsx_posterior_effects = prscsx_run.prscsx_posterior_effects
    File? prscsx_run_prscsx_output_tarball = prscsx_run.prscsx_output_tarball
    Array[File] multisusie_run_aligned_sumstats = multisusie_run.aligned_sumstats
    File? multisusie_run_shared_variants = multisusie_run.shared_variants
    File? multisusie_run_metal_results = multisusie_run.metal_results
    File? multisusie_run_multisusie_pip = multisusie_run.multisusie_pip
    File? multisusie_run_multisusie_credible_sets = multisusie_run.multisusie_credible_sets
  }
}
