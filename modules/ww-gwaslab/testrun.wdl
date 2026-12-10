version 1.0

# Import module in question as well as the testdata module for automatic demo functionality
import "./ww-gwaslab.wdl" as ww_gwaslab
import "../ww-testdata/ww-testdata.wdl" as ww_testdata

#### TEST WORKFLOW DEFINITION ####
# Define test workflow to demonstrate module functionality

workflow gwaslab_example {
  # Auto-download test data for testing purposes
  call ww_testdata.download_gwaslab_test_data { }

  # Standardize and quality-control the summary statistics
  call ww_gwaslab.sumstats_qc { input:
      sumstats = download_gwaslab_test_data.sumstats,
      sample_name = "demo_sumstats",
      genome_build = "19",
      eaf_col = "EAF",
      n_col = "N",
      cpu_cores = 1,
      memory_gb = 4
  }

  # Visualize the cleaned summary statistics
  call ww_gwaslab.plot_manhattan_qq { input:
      sumstats = sumstats_qc.qc_sumstats,
      sample_name = "demo_sumstats",
      genome_build = "19",
      cpu_cores = 1,
      memory_gb = 4
  }

  # Export the cleaned statistics in the common SNP, A1, A2, BETA, SE format. The example
  # data has no rsID column, so the coordinate-based SNPID is used here; real PRS-CSx runs
  # should map rsid_col in sumstats_qc and keep the default snp_column of rsID.
  call ww_gwaslab.export_sumstats as export_independent { input:
      sumstats = [sumstats_qc.qc_sumstats, sumstats_qc.qc_sumstats],
      population_names = ["POP1", "POP2"],
      snp_column = "SNPID",
      align_populations = false,
      cpu_cores = 1,
      memory_gb = 4
  }

  call ww_gwaslab.export_sumstats as export_aligned { input:
      sumstats = [sumstats_qc.qc_sumstats, sumstats_qc.qc_sumstats],
      population_names = ["POP1", "POP2"],
      snp_column = "SNPID",
      align_populations = true,
      cpu_cores = 1,
      memory_gb = 4
  }

  # Restrict both populations to a small region before aligning, as the ww-gwas-meta pipeline does per locus
  call ww_gwaslab.export_sumstats as export_region { input:
      sumstats = [sumstats_qc.qc_sumstats, sumstats_qc.qc_sumstats],
      population_names = ["POP1", "POP2"],
      snp_column = "SNPID",
      align_populations = true,
      region = "1:1-3",
      cpu_cores = 1,
      memory_gb = 4
  }

  output {
    File qc_sumstats = sumstats_qc.qc_sumstats
    File qc_log = sumstats_qc.qc_log
    File mqq_plot = plot_manhattan_qq.plot
    Array[File] independent_sumstats = export_independent.formatted_sumstats
    Array[File] aligned_sumstats = export_aligned.formatted_sumstats
    File? shared_variants = export_aligned.shared_variants
    Array[File] region_sumstats = export_region.formatted_sumstats
  }
}
