version 1.0

# Import module in question as well as the testdata module for automatic demo functionality
import "./ww-plink2.wdl" as ww_plink2
import "../ww-testdata/ww-testdata.wdl" as ww_testdata

#### TEST HELPER TASK ####
# The 1000 Genomes test panel has no phenotypes, so generate a synthetic quantitative
# phenotype (reproducible, seeded) purely to exercise the glm and clump tasks.
task generate_phenotype {
  meta {
    author: "WILDS Team"
    email: "wilds@fredhutch.org"
    description: "Generate a synthetic quantitative phenotype file for every sample in a psam file (testing only)"
    outputs: {
        pheno_file: "Phenotype file with #IID and PHENO1 columns"
    }
  }

  parameter_meta {
    psam: "PLINK 2 sample information file"
    docker_image: "Docker image to use for this task"
  }

  input {
    File psam
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    awk 'BEGIN { srand(42); print "#IID\tPHENO1" }
         !/^#/ { print $1 "\t" rand() * 10 }' "~{psam}" > pheno.txt
  >>>

  output {
    File pheno_file = "pheno.txt"
  }

  runtime {
    docker: docker_image
    cpu: 1
    memory: "2 GB"
  }
}

# The ld_matrix task takes a variant list (ID, CHR, POS, effect allele, other allele). Build one from the
# first variants of a pvar file, using REF as the effect allele for every second variant so that the
# effect-allele handling is exercised.
task generate_variant_list {
  meta {
    author: "WILDS Team"
    email: "wilds@fredhutch.org"
    description: "Generate a variant list for the ld_matrix task from a pvar file (testing only)"
    outputs: {
        variants_file: "Tab-delimited variant list with a header row"
    }
  }

  parameter_meta {
    pvar: "PLINK 2 variant information file"
    n_variants: "Number of variants to include"
    docker_image: "Docker image to use for this task"
  }

  input {
    File pvar
    Int n_variants = 200
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    printf 'ID\tCHR\tPOS\tEA\tNEA\n' > variants.tsv
    awk -F'\t' -v limit=~{n_variants} '
      /^#/ { next }
      {
        n++
        if (n > limit) exit
        if (n % 2 == 0) print $3 "\t" $1 "\t" $2 "\t" $4 "\t" $5
        else print $3 "\t" $1 "\t" $2 "\t" $5 "\t" $4
      }
    ' "~{pvar}" >> variants.tsv
  >>>

  output {
    File variants_file = "variants.tsv"
  }

  runtime {
    docker: docker_image
    cpu: 1
    memory: "2 GB"
  }
}

#### TEST WORKFLOW DEFINITION ####
# Exercises every task in the module on a small 1000 Genomes region

workflow plink2_example {
  # Small region of chr1 keeps the download and test runtime short
  String test_chromosome = "chr1"
  String test_region = "chr1:1-2000000"

  # Auto-download a multi-sample 1000 Genomes panel (biallelic SNPs, GT only)
  call ww_testdata.download_glimpse2_reference_panel as download_panel {
    input:
      chromosome = test_chromosome,
      region = test_region,
      exclude_samples = "NA12878"
  }

  # Convert BCF to PLINK 2 binary format
  call ww_plink2.vcf_to_pgen { input:
      vcf = download_panel.reference_vcf,
      output_prefix = "panel"
  }

  # Variant and sample QC
  call ww_plink2.qc_filter { input:
      pgen = vcf_to_pgen.pgen,
      pvar = vcf_to_pgen.pvar,
      psam = vcf_to_pgen.psam,
      output_prefix = "panel.qc"
  }

  # Allele frequency, missingness, and HWE reports
  call ww_plink2.summary_stats { input:
      pgen = qc_filter.out_pgen,
      pvar = qc_filter.out_pvar,
      psam = qc_filter.out_psam,
      output_prefix = "panel.qc"
  }

  # LD pruning followed by PCA on the pruned variant set
  call ww_plink2.ld_prune { input:
      pgen = qc_filter.out_pgen,
      pvar = qc_filter.out_pvar,
      psam = qc_filter.out_psam,
      output_prefix = "panel.qc"
  }

  call ww_plink2.pca { input:
      pgen = qc_filter.out_pgen,
      pvar = qc_filter.out_pvar,
      psam = qc_filter.out_psam,
      extract_variants = ld_prune.prune_in,
      output_prefix = "panel.qc",
      num_pcs = 5
  }

  # Association test with the top PCs as covariates, then clump the results.
  # The phenotype is random noise, so the clump report is expected to be empty or
  # near-empty; this exercises the task wiring, not biology. Thresholds are
  # loosened so the clump step has index variants to work with.
  call generate_phenotype { input:
      psam = qc_filter.out_psam
  }

  call ww_plink2.glm { input:
      pgen = qc_filter.out_pgen,
      pvar = qc_filter.out_pvar,
      psam = qc_filter.out_psam,
      pheno_file = generate_phenotype.pheno_file,
      pheno_name = "PHENO1",
      covar_file = pca.eigenvec,
      covar_names = "PC1,PC2",
      output_prefix = "panel.qc"
  }

  call ww_plink2.clump { input:
      pgen = qc_filter.out_pgen,
      pvar = qc_filter.out_pvar,
      psam = qc_filter.out_psam,
      assoc_results = glm.results,
      output_prefix = "panel.qc",
      p1 = "0.01",
      p2 = "0.05"
  }

  # Turn the clump report into loci (empty for the random phenotype, which is expected)
  call ww_plink2.clumps_to_loci { input:
      clumps = clump.clumps,
      window_kb = 250
  }

  # LD matrix for a list of variants, with correlations coded to the listed effect alleles
  call generate_variant_list { input:
      pvar = qc_filter.out_pvar
  }

  call ww_plink2.ld_matrix { input:
      pgen = qc_filter.out_pgen,
      pvar = qc_filter.out_pvar,
      psam = qc_filter.out_psam,
      variants_file = generate_variant_list.variants_file,
      output_prefix = "panel.qc"
  }

  output {
    Array[File] glm_results = glm.results
    File clumps = clump.clumps
    Array[String] loci = clumps_to_loci.loci
    File ld_matrix_file = ld_matrix.ld_matrix
    File ld_variant_ids = ld_matrix.variant_ids
    File pgen = vcf_to_pgen.pgen
    File pvar = vcf_to_pgen.pvar
    File psam = vcf_to_pgen.psam
    File qc_pgen = qc_filter.out_pgen
    File qc_pvar = qc_filter.out_pvar
    File qc_psam = qc_filter.out_psam
    File afreq = summary_stats.afreq
    File vmiss = summary_stats.vmiss
    File smiss = summary_stats.smiss
    File hardy = summary_stats.hardy
    File prune_in = ld_prune.prune_in
    File eigenvec = pca.eigenvec
    File eigenval = pca.eigenval
  }
}
