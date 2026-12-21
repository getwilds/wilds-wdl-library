version 1.0

# Import module in question as well as the testdata module for automatic demo functionality
import "./ww-multisusie.wdl" as ww_multisusie
import "../ww-testdata/ww-testdata.wdl" as ww_testdata

#### TEST WORKFLOW DEFINITION ####
# Define test workflow to demonstrate module functionality

workflow multisusie_example {
  # Auto-generate synthetic multi-ancestry summary statistics and LD matrices
  call ww_testdata.generate_multisusie_data as generate_demo_data { }

  # The synthetic outcome has variance 1 in each of the 3 populations,
  # and each population has the same sample size as the simulation (default 500)
  call ww_multisusie.multisusie_rss { input:
      sample_name = "demo_locus",
      population_names = generate_demo_data.population_names,
      sumstats = generate_demo_data.sumstats,
      ld_matrices = generate_demo_data.ld_matrices,
      population_sizes = [500, 500, 500],
      var_y = [1.0, 1.0, 1.0],
      mac_threshold = 0,
      cpu_cores = 2,
      memory_gb = 8
  }

  output {
    File pip = multisusie_rss.pip
    File credible_sets = multisusie_rss.credible_sets
  }
}
