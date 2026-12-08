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

  output {
    File qc_sumstats = sumstats_qc.qc_sumstats
    File qc_log = sumstats_qc.qc_log
    File mqq_plot = plot_manhattan_qq.plot
  }
}
