version 1.0

# Import module in question as well as the testdata module for automatic demo functionality
import "./ww-prscsx.wdl" as ww_prscsx
import "../ww-testdata/ww-testdata.wdl" as ww_testdata

#### TEST WORKFLOW DEFINITION ####
# Runs PRS-CSx on chromosome 22 with example EUR and EAS GWAS summary statistics

workflow prscsx_example {
  # Auto-download test data (chromosome 22 only, see ww-testdata for download size notes)
  call ww_testdata.download_prscsx_data as download_demo_data { }

  call ww_prscsx.prscsx { input:
      sample_name = "demo_trait",
      sumstats_files = [download_demo_data.eur_sumstats, download_demo_data.eas_sumstats],
      n_gwas = [200000, 100000],
      populations = ["EUR", "EAS"],
      bim_file = download_demo_data.bim_file,
      ref_tarballs = [download_demo_data.eur_ref_tarball, download_demo_data.eas_ref_tarball],
      snpinfo_file = download_demo_data.snpinfo_file,
      ref_panel = "1kg",
      chromosomes = "22",
      phi = 0.01,
      n_iter = 100,
      n_burnin = 50,
      thin = 5,
      write_meta = true,
      seed = 42,
      cpu_cores = 2,
      memory_gb = 8
  }

  output {
    Array[File] posterior_effects = prscsx.posterior_effects
    File output_directory_tarball = prscsx.output_directory_tarball
  }
}
