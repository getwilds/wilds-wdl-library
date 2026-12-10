version 1.0

import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwas-meta-pipeline/modules/ww-gwaslab/ww-gwaslab.wdl" as gwaslab_tasks
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwas-meta-pipeline/modules/ww-prscsx/ww-prscsx.wdl" as prscsx_tasks
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwas-meta-pipeline/modules/ww-multisusie/ww-multisusie.wdl" as multisusie_tasks
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwas-meta-pipeline/modules/ww-metal/ww-metal.wdl" as metal_tasks
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwas-meta-pipeline/modules/ww-plink2/ww-plink2.wdl" as plink2_tasks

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
    description: "WDL workflow for multi-ancestry GWAS summary statistics: per-population QC and plots with GWASLab, then METAL meta-analysis across populations and PLINK 2 clumping of the results into loci, cross-ancestry polygenic prediction with PRS-CSx, and fine-mapping with MultiSuSiE"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/pipelines/ww-gwas-meta/ww-gwas-meta.wdl"
    outputs: {
        qc_sumstats: "Cleaned summary statistics in GWASLab format for each population",
        qc_logs: "GWASLab QC logs for each population",
        mqq_plots: "Manhattan and QQ plots for each population",
        metal_results: "METAL meta-analysis results across all populations (only when run_metal is true)",
        metal_results_info: "METAL info file describing the meta-analysis columns and settings (only when run_metal is true)",
        metal_log: "METAL log including genomic control lambda values (only when run_metal is true)",
        clumps: "PLINK 2 clump report of independent index variants from the METAL results (only when run_metal is true and a clumping reference panel is provided)",
        loci: "Loci (CHR:START-END) defined around the clumped index variants (only when MultiSuSiE runs)",
        prscsx_sumstats: "Per-population SNP, A1, A2, BETA, SE tables passed to PRS-CSx (only when the PRS-CSx inputs are provided)",
        prscsx_posterior_effects: "PRS-CSx posterior SNP effect size files (only when the PRS-CSx inputs are provided)",
        prscsx_output_tarball: "Tarball of the complete PRS-CSx output directory (only when the PRS-CSx inputs are provided)",
        multisusie_pip: "MultiSuSiE posterior inclusion probabilities and per-population effects, one file per locus in the order of loci (only when MultiSuSiE runs)",
        multisusie_credible_sets: "MultiSuSiE credible sets, one file per locus in the order of loci (only when MultiSuSiE runs)"
    }
  }

  parameter_meta {
    populations: "One entry per population with name, sumstats, n_gwas, optional column names, and optional ld_pgen, ld_pvar, ld_psam (LD reference panel) and var_y for MultiSuSiE"
    sample_name: "Name for this analysis (trait or locus), used as the prefix for PRS-CSx and MultiSuSiE outputs"
    genome_build: "Genome build of the summary statistics: 19, 38, or 99 (unknown)"
    run_metal: "Run a METAL fixed-effect meta-analysis across all populations"
    metal_snp_column: "GWASLab column used as the marker ID for METAL: rsID or SNPID"
    metal_genomic_control: "Apply genomic control correction to each population before METAL meta-analysis"
    clump_pgen: "PLINK 2 genotype file of a reference panel for clumping the METAL results (clumping runs only when clump_pgen, clump_pvar, and clump_psam are all provided)"
    clump_pvar: "PLINK 2 variant file of the clumping reference panel; variant IDs must match the METAL marker IDs (see metal_snp_column)"
    clump_psam: "PLINK 2 sample file of the clumping reference panel"
    clump_p1: "Clumping index variant p-value ceiling (5e-8 is genome-wide significance)"
    clump_p2: "Clumping secondary p-value threshold for variants that may join a clump"
    clump_r2: "Clumping LD r^2 threshold for joining a clump"
    clump_kb: "Clumping radius in kilobases"
    locus_window_kb: "Radius in kilobases around each clumped index variant that defines a locus for MultiSuSiE; overlapping windows are merged"
    prscsx_snp_column: "GWASLab column used as the SNP column for PRS-CSx: rsID (requires rsid_col) or SNPID"
    multisusie_snp_column: "GWASLab column used as the variant ID for MultiSuSiE: rsID or SNPID; must match the variant IDs of every population's LD reference panel"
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
    ld_zero_monomorphic: "Give variants with no variation in an LD reference panel zero correlation with all other variants instead of failing"
    ld_cpu_cores: "CPU cores for each LD matrix calculation"
    ld_memory_gb: "Memory in GB for each LD matrix calculation"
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
    File? clump_pgen
    File? clump_pvar
    File? clump_psam
    String clump_p1 = "5e-8"
    String clump_p2 = "0.01"
    Float clump_r2 = 0.5
    Int clump_kb = 250
    Int locus_window_kb = 250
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
    Boolean ld_zero_monomorphic = true
    Int ld_cpu_cores = 2
    Int ld_memory_gb = 8
    Int multisusie_cpu_cores = 2
    Int multisusie_memory_gb = 8
  }

  # Per-population QC and plots
  scatter (population in populations) {
    String population_name = population.name
    Int population_size = population.n_gwas
    File? population_ld_pgen = population.ld_pgen
    File? population_ld_pvar = population.ld_pvar
    File? population_ld_psam = population.ld_psam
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

  # Clump the METAL results into independent loci, which needs a genotype reference panel whose
  # variant IDs match the METAL marker IDs. METAL names its columns MarkerName and P-value.
  Boolean run_clump = run_metal && defined(clump_pgen) && defined(clump_pvar) && defined(clump_psam)

  if (run_clump) {
    call plink2_tasks.clump { input:
        pgen = select_first([clump_pgen]),
        pvar = select_first([clump_pvar]),
        psam = select_first([clump_psam]),
        assoc_results = [select_first([meta_analysis.meta_results])],
        output_prefix = sample_name,
        p1 = clump_p1,
        p2 = clump_p2,
        r2 = clump_r2,
        kb = clump_kb,
        id_field = "MarkerName",
        p_field = "P-value"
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

  # MultiSuSiE fine-maps each locus around the clumped index variants. It runs only when clumping
  # ran and every population has an LD reference panel (ld_pgen, ld_pvar, ld_psam). For each locus
  # the populations are restricted to the same allele-aligned variants, and a per-population LD
  # matrix is computed for exactly those variants.
  Boolean run_multisusie = run_clump && length(select_all(population_ld_pgen)) == length(populations) && length(select_all(population_ld_pvar)) == length(populations) && length(select_all(population_ld_psam)) == length(populations)

  if (run_multisusie) {
    Array[File] ld_pgens = select_all(population_ld_pgen)
    Array[File] ld_pvars = select_all(population_ld_pvar)
    Array[File] ld_psams = select_all(population_ld_psam)

    call plink2_tasks.clumps_to_loci { input:
        clumps = select_first([clump.clumps]),
        window_kb = locus_window_kb
    }

    scatter (locus in clumps_to_loci.loci) {
      String locus_name = sub(sub(locus, ":", "_"), "-", "_")

      call gwaslab_tasks.export_sumstats as export_locus { input:
          sumstats = sumstats_qc.qc_sumstats,
          population_names = population_name,
          snp_column = multisusie_snp_column,
          align_populations = true,
          region = locus,
          cpu_cores = cpu_cores,
          memory_gb = memory_gb
      }

      scatter (population_index in range(length(populations))) {
        call plink2_tasks.ld_matrix { input:
            pgen = ld_pgens[population_index],
            pvar = ld_pvars[population_index],
            psam = ld_psams[population_index],
            variants_file = select_first([export_locus.shared_variants]),
            output_prefix = locus_name + "_" + population_name[population_index],
            zero_monomorphic = ld_zero_monomorphic,
            cpu_cores = ld_cpu_cores,
            memory_gb = ld_memory_gb
        }
      }

      call multisusie_tasks.multisusie_rss { input:
          sample_name = sample_name + "_" + locus_name,
          population_names = population_name,
          sumstats = export_locus.formatted_sumstats,
          ld_matrices = ld_matrix.ld_matrix,
          population_sizes = population_size,
          var_y = population_var_y,
          rho = multisusie_rho,
          max_causal_variants = multisusie_max_causal_variants,
          mac_threshold = multisusie_mac_threshold,
          cpu_cores = multisusie_cpu_cores,
          memory_gb = multisusie_memory_gb
      }
    }
  }

  output {
    Array[File] qc_sumstats = sumstats_qc.qc_sumstats
    Array[File] qc_logs = sumstats_qc.qc_log
    Array[File] mqq_plots = plot_manhattan_qq.plot
    File? metal_results = meta_analysis.meta_results
    File? metal_results_info = meta_analysis.meta_results_info
    File? metal_log = meta_analysis.metal_log
    File? clumps = clump.clumps
    Array[String]? loci = clumps_to_loci.loci
    Array[File]? prscsx_sumstats = export_independent.formatted_sumstats
    Array[File]? prscsx_posterior_effects = prscsx.posterior_effects
    File? prscsx_output_tarball = prscsx.output_directory_tarball
    Array[File]? multisusie_pip = multisusie_rss.pip
    Array[File]? multisusie_credible_sets = multisusie_rss.credible_sets
  }
}
