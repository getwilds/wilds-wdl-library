version 1.0

import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwas-meta-pipeline/modules/ww-gwaslab/ww-gwaslab.wdl" as gwaslab_tasks
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwas-meta-pipeline/modules/ww-prscsx/ww-prscsx.wdl" as prscsx_tasks
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwas-meta-pipeline/modules/ww-multisusie/ww-multisusie.wdl" as multisusie_tasks
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwas-meta-pipeline/modules/ww-metal/ww-metal.wdl" as metal_tasks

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

workflow gwas_meta {
  meta {
    author: [
        {
            name: "Taylor Firman",
            email: "tfirman@fredhutch.org"
        },
        {
            name: "Emma Bishop",
            email: "ebishop@fredhutch.org"
        },
        {
            name: "Nasa Sinnott-Armstrong",
            email: "nasa@fredhutch.org"
        },
        {
            name: "Stephanie Gogarten",
            email: "sgogarte@fredhutch.org"
        },
        {
            name: "Oona Shigeno Risse-Adams",
            email: "orissead@fredhutch.org"
        }
    ]
    description: "WDL workflow for multi-ancestry GWAS summary statistics: per-population QC and plots with GWASLab, then METAL meta-analysis across populations, cross-ancestry polygenic prediction with PRS-CSx, and fine-mapping with MultiSuSiE"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/pipelines/ww-gwas-meta/ww-gwas-meta.wdl"
    outputs: {
        qc_sumstats: "Cleaned summary statistics in GWASLab format for each population",
        qc_logs: "GWASLab QC logs for each population",
        mqq_plots: "Manhattan and QQ plots for each population",
        aligned_sumstats: "Per-population SNP, A1, A2, BETA, SE tables restricted to variants shared by all populations, identically ordered (MultiSuSiE input)",
        metal_results: "METAL meta-analysis results across all populations (only when run_metal is true)",
        metal_results_info: "METAL info file describing the meta-analysis columns and settings (only when run_metal is true)",
        metal_log: "METAL log including genomic control lambda values (only when run_metal is true)",
        shared_variants: "Variants shared by all populations in the row order of aligned_sumstats, for subsetting LD matrices",
        prscsx_sumstats: "Per-population SNP, A1, A2, BETA, SE tables passed to PRS-CSx (only when the PRS-CSx inputs are provided)",
        prscsx_posterior_effects: "PRS-CSx posterior SNP effect size files (only when the PRS-CSx inputs are provided)",
        prscsx_output_tarball: "Tarball of the complete PRS-CSx output directory (only when the PRS-CSx inputs are provided)",
        multisusie_pip: "MultiSuSiE posterior inclusion probabilities and per-population effects (only when every population has an LD matrix)",
        multisusie_credible_sets: "MultiSuSiE credible sets (only when every population has an LD matrix)"
    }
  }

  parameter_meta {
    populations: "One entry per population with name, sumstats, n_gwas, optional column names, and optional ld_matrix and var_y for MultiSuSiE"
    sample_name: "Name for this analysis (trait or locus), used as the prefix for PRS-CSx and MultiSuSiE outputs"
    genome_build: "Genome build of the summary statistics: 19, 38, or 99 (unknown)"
    run_metal: "Run a METAL fixed-effect meta-analysis across all populations"
    metal_snp_column: "GWASLab column used as the marker ID for METAL: rsID or SNPID"
    metal_genomic_control: "Apply genomic control correction to each population before METAL meta-analysis"
    prscsx_snp_column: "GWASLab column used as the SNP column for PRS-CSx: rsID (requires rsid_col) or SNPID"
    multisusie_snp_column: "GWASLab column used as the variant ID for MultiSuSiE: rsID or SNPID"
    bim_file: "PLINK .bim file of the target dataset for PRS-CSx (PRS-CSx runs only when this, ref_tarballs, and snpinfo_file are all provided)"
    ref_tarballs: "PRS-CSx LD reference tarballs, one per population, in the same order as populations"
    snpinfo_file: "PRS-CSx SNP information file matching the LD reference"
    ref_panel: "PRS-CSx reference panel: 1kg or ukbb"
    prscsx_chromosomes: "Comma-separated chromosomes for PRS-CSx (all autosomes if unset, which is slow)"
    prscsx_phi: "PRS-CSx global shrinkage parameter (learned from the data if unset)"
    prscsx_n_iter: "Total PRS-CSx MCMC iterations (set together with prscsx_n_burnin)"
    prscsx_n_burnin: "PRS-CSx MCMC burn-in iterations (set together with prscsx_n_iter)"
    prscsx_write_meta: "Also write meta-analyzed posterior effects across populations"
    prscsx_seed: "Random seed for PRS-CSx"
    multisusie_rho: "Cross-population effect size correlation for MultiSuSiE"
    multisusie_max_causal_variants: "Maximum number of causal variants (L) for MultiSuSiE"
    multisusie_mac_threshold: "MultiSuSiE minor allele count threshold below which variants are censored"
    cpu_cores: "CPU cores for the GWASLab tasks"
    memory_gb: "Memory in GB for the GWASLab tasks"
    prscsx_cpu_cores: "CPU cores for PRS-CSx"
    prscsx_memory_gb: "Memory in GB for PRS-CSx"
    multisusie_cpu_cores: "CPU cores for MultiSuSiE"
    multisusie_memory_gb: "Memory in GB for MultiSuSiE"
  }

  input {
    Array[PopulationInfo] populations
    String sample_name = "gwas_meta"
    String genome_build = "99"
    Boolean run_metal = true
    String metal_snp_column = "SNPID"
    Boolean metal_genomic_control = false
    String prscsx_snp_column = "rsID"
    String multisusie_snp_column = "SNPID"
    File? bim_file
    Array[File]? ref_tarballs
    File? snpinfo_file
    String ref_panel = "1kg"
    String? prscsx_chromosomes
    Float? prscsx_phi
    Int? prscsx_n_iter
    Int? prscsx_n_burnin
    Boolean prscsx_write_meta = true
    Int? prscsx_seed
    Float multisusie_rho = 0.75
    Int multisusie_max_causal_variants = 10
    Float multisusie_mac_threshold = 20
    Int cpu_cores = 1
    Int memory_gb = 4
    Int prscsx_cpu_cores = 4
    Int prscsx_memory_gb = 16
    Int multisusie_cpu_cores = 2
    Int multisusie_memory_gb = 8
  }

  # Per-population QC and plots
  scatter (population in populations) {
    String population_name = population.name
    Int population_size = population.n_gwas
    File? population_ld_matrix = population.ld_matrix
    Float population_var_y = select_first([population.var_y, 1.0])

    call gwaslab_tasks.sumstats_qc { input:
        sumstats = population.sumstats,
        sample_name = population.name,
        genome_build = genome_build,
        snpid_col = select_first([population.snpid_col, "SNPID"]),
        chrom_col = select_first([population.chrom_col, "CHR"]),
        pos_col = select_first([population.pos_col, "POS"]),
        ea_col = select_first([population.ea_col, "EA"]),
        nea_col = select_first([population.nea_col, "NEA"]),
        beta_col = select_first([population.beta_col, "BETA"]),
        se_col = select_first([population.se_col, "SE"]),
        p_col = select_first([population.p_col, "P"]),
        rsid_col = population.rsid_col,
        eaf_col = population.eaf_col,
        n_col = population.n_col,
        cpu_cores = cpu_cores,
        memory_gb = memory_gb
    }

    call gwaslab_tasks.plot_manhattan_qq { input:
        sumstats = sumstats_qc.qc_sumstats,
        sample_name = population.name,
        genome_build = genome_build,
        cpu_cores = cpu_cores,
        memory_gb = memory_gb
    }
  }

  # Variants shared by all populations, allele-aligned and identically ordered (MultiSuSiE input)
  call gwaslab_tasks.export_sumstats as export_aligned { input:
      sumstats = sumstats_qc.qc_sumstats,
      population_names = population_name,
      snp_column = multisusie_snp_column,
      align_populations = true,
      cpu_cores = cpu_cores,
      memory_gb = memory_gb
  }

  # METAL meta-analysis across populations. Variants are matched by marker ID and alleles are
  # flipped automatically, so variants missing from some populations are still analyzed.
  if (run_metal) {
    call gwaslab_tasks.export_sumstats as export_metal { input:
        sumstats = sumstats_qc.qc_sumstats,
        population_names = population_name,
        snp_column = metal_snp_column,
        align_populations = false,
        cpu_cores = cpu_cores,
        memory_gb = memory_gb
    }

    call metal_tasks.meta_analysis { input:
        input_files = export_metal.formatted_sumstats,
        output_prefix = sample_name,
        scheme = "STDERR",
        marker_column = "SNP",
        allele1_column = "A1",
        allele2_column = "A2",
        effect_column = "BETA",
        stderr_column = "SE",
        genomic_control = metal_genomic_control,
        heterogeneity = true
    }
  }

  # PRS-CSx runs only when its reference inputs are provided
  Boolean run_prscsx = defined(bim_file) && defined(ref_tarballs) && defined(snpinfo_file)

  if (run_prscsx) {
    call gwaslab_tasks.export_sumstats as export_independent { input:
        sumstats = sumstats_qc.qc_sumstats,
        population_names = population_name,
        snp_column = prscsx_snp_column,
        align_populations = false,
        cpu_cores = cpu_cores,
        memory_gb = memory_gb
    }

    call prscsx_tasks.prscsx { input:
        sample_name = sample_name,
        sumstats_files = export_independent.formatted_sumstats,
        n_gwas = population_size,
        populations = population_name,
        bim_file = select_first([bim_file]),
        ref_tarballs = select_first([ref_tarballs]),
        snpinfo_file = select_first([snpinfo_file]),
        ref_panel = ref_panel,
        chromosomes = prscsx_chromosomes,
        phi = prscsx_phi,
        n_iter = prscsx_n_iter,
        n_burnin = prscsx_n_burnin,
        write_meta = prscsx_write_meta,
        seed = prscsx_seed,
        cpu_cores = prscsx_cpu_cores,
        memory_gb = prscsx_memory_gb
    }
  }

  # MultiSuSiE runs only when every population has an LD matrix. The matrices must have one
  # row and column per variant in shared_variants, in the same order. Because shared_variants
  # is only known after QC, a first run without LD matrices produces it, and a second run
  # with matching LD matrices performs the fine-mapping.
  Boolean run_multisusie = length(select_all(population_ld_matrix)) == length(populations)

  if (run_multisusie) {
    call multisusie_tasks.multisusie_rss { input:
        sample_name = sample_name,
        population_names = population_name,
        sumstats = export_aligned.formatted_sumstats,
        ld_matrices = select_all(population_ld_matrix),
        population_sizes = population_size,
        var_y = population_var_y,
        rho = multisusie_rho,
        max_causal_variants = multisusie_max_causal_variants,
        mac_threshold = multisusie_mac_threshold,
        cpu_cores = multisusie_cpu_cores,
        memory_gb = multisusie_memory_gb
    }
  }

  output {
    Array[File] qc_sumstats = sumstats_qc.qc_sumstats
    Array[File] qc_logs = sumstats_qc.qc_log
    Array[File] mqq_plots = plot_manhattan_qq.plot
    Array[File] aligned_sumstats = export_aligned.formatted_sumstats
    File? metal_results = meta_analysis.meta_results
    File? metal_results_info = meta_analysis.meta_results_info
    File? metal_log = meta_analysis.metal_log
    File? shared_variants = export_aligned.shared_variants
    Array[File]? prscsx_sumstats = export_independent.formatted_sumstats
    Array[File]? prscsx_posterior_effects = prscsx.posterior_effects
    File? prscsx_output_tarball = prscsx.output_directory_tarball
    File? multisusie_pip = multisusie_rss.pip
    File? multisusie_credible_sets = multisusie_rss.credible_sets
  }
}
