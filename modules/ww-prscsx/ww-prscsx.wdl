## WILDS WDL module for PRS-CSx.
## Cross-ancestry polygenic prediction that integrates GWAS summary statistics and
## external LD reference panels from multiple populations using coupled continuous
## shrinkage (CS) priors.
## Designed to be a modular component within the WILDS ecosystem that can be used
## independently or integrated with other WILDS workflows.

version 1.0

task prscsx {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Infers posterior SNP effect sizes from multi-population GWAS summary statistics and LD reference panels using PRS-CSx"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-prscsx/ww-prscsx.wdl"
    outputs: {
        posterior_effects: "Posterior SNP effect size files (one per population per chromosome, plus META files when write_meta is true)",
        output_directory_tarball: "Tarball of the complete PRS-CSx output directory, including any posterior sample files"
    }
    topic: "genomics,statistics_and_probability,human_genetics"
    species: "human"
    operation: "polygenic_risk_score_calculation"
    input_sample_required: "sumstats_files:gwas_summary_statistics:tabular_format,bim_file:genotype_data:plink_bim"
    input_sample_optional: "none"
    input_reference_required: "ref_tarballs:ld_reference_panel:tar_format,snpinfo_file:snp_information:tabular_format"
    input_reference_optional: "none"
    output_sample: "posterior_effects:snp_effect_sizes:tabular_format,output_directory_tarball:report:tar_format"
    output_reference: "none"
  }

  parameter_meta {
    sample_name: "Prefix for output file names (passed to PRS-CSx as --out_name)"
    sumstats_files: "GWAS summary statistics files, one per discovery population (columns: SNP, A1, A2, BETA/OR, SE or P)"
    n_gwas: "GWAS sample sizes, in the same order as sumstats_files"
    populations: "Population labels, in the same order as sumstats_files (AFR, AMR, EAS, EUR, or SAS)"
    bim_file: "PLINK .bim file of the target (validation/testing) dataset, used to define the available SNPs"
    ref_tarballs: "LD reference panel tarballs, one per population (e.g. ldblk_1kg_eur.tar.gz), each containing an ldblk_<panel>_<pop>/ directory"
    snpinfo_file: "PRS-CSx SNP information file (snpinfo_mult_1kg_hm3 or snpinfo_mult_ukbb_hm3)"
    ref_panel: "Which reference panel the LD tarballs and SNP information file come from: 1kg or ukbb"
    chromosomes: "Comma-separated chromosomes to model (e.g. 22 or 1,3,5). If unset, all 22 autosomes are run, which is slow"
    phi: "Global shrinkage parameter. If unset, phi is learned from the data (auto)"
    a: "Parameter a in the gamma-gamma prior"
    b: "Parameter b in the gamma-gamma prior"
    n_iter: "Total number of MCMC iterations. Must be set together with n_burnin. If unset, 1000 x number of populations"
    n_burnin: "Number of MCMC burn-in iterations. Must be set together with n_iter. If unset, 500 x number of populations"
    thin: "Thinning factor of the Markov chain"
    write_meta: "If true, also write inverse-variance-weighted meta-analyzed posterior effect sizes across populations"
    write_pst: "If true and write_meta is true, also write all thinned posterior samples of the meta-analyzed effect sizes"
    seed: "Non-negative integer to seed the random number generator for reproducible results"
    cpu_cores: "Number of CPU cores allocated for the task (also used to limit numpy/scipy threads)"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    String sample_name
    Array[File] sumstats_files
    Array[Int] n_gwas
    Array[String] populations
    File bim_file
    Array[File] ref_tarballs
    File snpinfo_file
    String ref_panel = "1kg"
    String? chromosomes
    Float? phi
    Int a = 1
    Float b = 0.5
    Int? n_iter
    Int? n_burnin
    Int thin = 5
    Boolean write_meta = false
    Boolean write_pst = false
    Int? seed
    Int cpu_cores = 4
    Int memory_gb = 16
    String docker_image = "getwilds/prscsx:1.1.0"
  }

  command <<<
    set -eo pipefail

    # Limit numpy/scipy threading to the CPUs allocated to this task
    export MKL_NUM_THREADS=~{cpu_cores}
    export NUMEXPR_NUM_THREADS=~{cpu_cores}
    export OMP_NUM_THREADS=~{cpu_cores}

    # PRS-CSx expects a single reference directory containing the SNP information file
    # and one ldblk_<panel>_<pop>/ directory per population
    mkdir -p ref_dir
    for tarball in ~{sep=" " ref_tarballs}; do
      tar -xzf "${tarball}" -C ref_dir
    done
    cp "~{snpinfo_file}" "ref_dir/snpinfo_mult_~{ref_panel}_hm3"

    # PRS-CSx takes the bim file as a prefix, so give it a predictable name
    cp "~{bim_file}" target.bim

    mkdir -p prscsx_out

    PRScsx.py \
      --ref_dir=ref_dir \
      --bim_prefix=target \
      --sst_file=~{sep="," sumstats_files} \
      --n_gwas=~{sep="," n_gwas} \
      --pop=~{sep="," populations} \
      --out_dir=prscsx_out \
      --out_name=~{sample_name} \
      --a=~{a} \
      --b=~{b} \
      --thin=~{thin} \
      --meta=~{true="True" false="False" write_meta} \
      --write_pst=~{true="True" false="False" write_pst} \
      ~{"--chrom=" + chromosomes} \
      ~{"--phi=" + phi} \
      ~{"--n_iter=" + n_iter} \
      ~{"--n_burnin=" + n_burnin} \
      ~{"--seed=" + seed}

    tar -czf "~{sample_name}.prscsx_output.tar.gz" prscsx_out
  >>>

  output {
    Array[File] posterior_effects = glob("prscsx_out/*_pst_eff_*.txt")
    File output_directory_tarball = "~{sample_name}.prscsx_output.tar.gz"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}
