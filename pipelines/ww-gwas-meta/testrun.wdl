version 1.0

import "../../modules/ww-testdata/ww-testdata.wdl" as ww_testdata
import "../../modules/ww-plink2/ww-plink2.wdl" as ww_plink2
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
    File? ld_pgen
    File? ld_pvar
    File? ld_psam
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

  # Run 2: the full locus workflow on a 1000 Genomes reference panel (chromosome 1, first 2 Mb).
  # Statistics with three planted signals are simulated from the panel's own genotypes, so the
  # variant IDs match the panel and the statistics are consistent with its LD. The pipeline runs QC and METAL, clumps the METAL results against the
  # panel, defines a locus around each index variant, computes per-population LD matrices from the
  # panel (the same panel stands in for both populations), and fine-maps each locus with MultiSuSiE.
  call ww_testdata.download_glimpse2_reference_panel as download_clump_panel { input:
      chromosome = "chr1",
      region = "chr1:1-2000000",
      exclude_samples = "NA12878"
  }

  call ww_plink2.vcf_to_pgen { input:
      vcf = download_clump_panel.reference_vcf,
      output_prefix = "clump_panel"
  }

  call ww_testdata.simulate_gwas_from_pgen { input:
      pgen = vcf_to_pgen.pgen,
      pvar = vcf_to_pgen.pvar,
      psam = vcf_to_pgen.psam
  }

  PopulationInfo locus_pop_one = object {
    name: "POP1",
    sumstats: simulate_gwas_from_pgen.sumstats[0],
    n_gwas: simulate_gwas_from_pgen.min_sample_size,
    snpid_col: "SNPID",
    rsid_col: "rsID",
    ld_pgen: vcf_to_pgen.pgen,
    ld_pvar: vcf_to_pgen.pvar,
    ld_psam: vcf_to_pgen.psam,
    var_y: 1.0
  }

  PopulationInfo locus_pop_two = object {
    name: "POP2",
    sumstats: simulate_gwas_from_pgen.sumstats[1],
    n_gwas: simulate_gwas_from_pgen.min_sample_size,
    snpid_col: "SNPID",
    rsid_col: "rsID",
    ld_pgen: vcf_to_pgen.pgen,
    ld_pvar: vcf_to_pgen.pvar,
    ld_psam: vcf_to_pgen.psam,
    var_y: 1.0
  }

  call gwas_meta_workflow.gwas_meta as locus_run { input:
      populations = [locus_pop_one, locus_pop_two],
      sample_name = "demo_locus",
      genome_build = "38",
      clump_pgen = vcf_to_pgen.pgen,
      clump_pvar = vcf_to_pgen.pvar,
      clump_psam = vcf_to_pgen.psam,
      locus_window_kb = 20,
      multisusie_mac_threshold = 0,
      cpu_cores = 1,
      memory_gb = 4
  }

  output {
    Array[File] prscsx_run_qc_sumstats = prscsx_run.qc_sumstats
    Array[File] prscsx_run_mqq_plots = prscsx_run.mqq_plots
    File? prscsx_run_metal_results = prscsx_run.metal_results
    Array[File]? prscsx_run_prscsx_posterior_effects = prscsx_run.prscsx_posterior_effects
    File? prscsx_run_prscsx_output_tarball = prscsx_run.prscsx_output_tarball
    File? locus_run_metal_results = locus_run.metal_results
    File? locus_run_clumps = locus_run.clumps
    Array[String]? locus_run_loci = locus_run.loci
    Array[File]? locus_run_multisusie_pip = locus_run.multisusie_pip
    Array[File]? locus_run_multisusie_credible_sets = locus_run.multisusie_credible_sets
  }
}
