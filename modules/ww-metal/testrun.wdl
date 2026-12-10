version 1.0

# Import module in question as well as the testdata module for automatic demo functionality
import "./ww-metal.wdl" as ww_metal
import "../ww-testdata/ww-testdata.wdl" as ww_testdata

#### TEST WORKFLOW DEFINITION ####
# Define test workflow to demonstrate module functionality

workflow metal_example {
  # Generate synthetic GWAS summary statistics for three studies
  call ww_testdata.generate_metal_gwas_data as generate_gwas_data { }

  # Inverse-variance weighted meta-analysis across all studies
  call ww_metal.meta_analysis { input:
      input_files = generate_gwas_data.gwas_files,
      output_prefix = "demo_meta",
      scheme = "STDERR",
      freq_column = "Freq1",
      genomic_control = true,
      heterogeneity = true,
      cpu_cores = 1,
      memory_gb = 4
  }

  output {
    File meta_results = meta_analysis.meta_results
    File meta_results_info = meta_analysis.meta_results_info
    File metal_log = meta_analysis.metal_log
  }
}
