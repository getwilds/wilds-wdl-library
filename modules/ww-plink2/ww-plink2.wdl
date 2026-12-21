## WILDS WDL module for PLINK 2.
## PLINK 2 is a comprehensive toolset for whole-genome association and population
## genetics analysis. This module provides tasks for converting VCF/BCF data to the
## PLINK 2 binary format, sample/variant quality control, summary statistics,
## LD pruning, principal component analysis, association testing, clumping, conversion of
## clumps to loci, and LD matrices.

version 1.0

task vcf_to_pgen {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Convert a VCF/VCF.gz/BCF file to the PLINK 2 binary fileset format (pgen/pvar/psam)"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-plink2/ww-plink2.wdl"
    outputs: {
        pgen: "PLINK 2 binary genotype file",
        pvar: "PLINK 2 variant information file",
        psam: "PLINK 2 sample information file",
        log: "PLINK 2 log file"
    }
    topic: "genomics,population_genetics"
    species: "human,eukaryote"
    operation: "format_conversion"
    input_sample_required: "vcf:sequence_variations:vcf|bcf"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "pgen:sequence_variations:binary_format,pvar:sequence_variations:tabular,psam:sample_annotation:tabular"
    output_reference: "none"
  }

  parameter_meta {
    vcf: "Input variant file in VCF, bgzipped VCF, or BCF format (detected by file extension)"
    output_prefix: "Prefix for output files"
    set_missing_var_ids: "Assign IDs of the form chr:pos:ref:alt to variants with missing IDs"
    max_alleles: "Maximum number of alleles per variant; variants exceeding this are dropped"
    double_id: "Use the VCF sample ID as both family ID and individual ID (only needed when sample IDs contain no underscores)"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File vcf
    String output_prefix
    Boolean set_missing_var_ids = true
    Int max_alleles = 2
    Boolean double_id = false
    Int cpu_cores = 2
    Int memory_gb = 8
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    if [[ "~{vcf}" == *.bcf ]]; then
      INPUT_FLAG="--bcf"
    else
      INPUT_FLAG="--vcf"
    fi

    plink2 \
      ${INPUT_FLAG} "~{vcf}" \
      --max-alleles ~{max_alleles} \
      ~{if set_missing_var_ids then "--set-missing-var-ids '@:#:$r:$a'" else ""} \
      ~{if double_id then "--double-id" else ""} \
      --make-pgen \
      --threads ~{cpu_cores} \
      --memory ~{memory_gb * 1000} \
      --out "~{output_prefix}"
  >>>

  output {
    File pgen = "~{output_prefix}.pgen"
    File pvar = "~{output_prefix}.pvar"
    File psam = "~{output_prefix}.psam"
    File log = "~{output_prefix}.log"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task qc_filter {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Apply variant and sample quality control filters (MAF, missingness, Hardy-Weinberg) to a PLINK 2 fileset"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-plink2/ww-plink2.wdl"
    outputs: {
        out_pgen: "Filtered PLINK 2 binary genotype file",
        out_pvar: "Filtered PLINK 2 variant information file",
        out_psam: "Filtered PLINK 2 sample information file",
        log: "PLINK 2 log file"
    }
    topic: "genomics,population_genetics"
    species: "human,eukaryote"
    operation: "filtering"
    input_sample_required: "pgen:sequence_variations:binary_format,pvar:sequence_variations:tabular,psam:sample_annotation:tabular"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "out_pgen:sequence_variations:binary_format,out_pvar:sequence_variations:tabular,out_psam:sample_annotation:tabular"
    output_reference: "none"
  }

  parameter_meta {
    pgen: "PLINK 2 binary genotype file"
    pvar: "PLINK 2 variant information file"
    psam: "PLINK 2 sample information file"
    output_prefix: "Prefix for output files"
    maf: "Minimum minor allele frequency; variants below this are removed"
    geno: "Maximum per-variant missing call rate; variants above this are removed"
    mind: "Maximum per-sample missing call rate; samples above this are removed"
    hwe: "Hardy-Weinberg exact test p-value threshold; variants below this are removed (0 disables)"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File pgen
    File pvar
    File psam
    String output_prefix
    Float maf = 0.01
    Float geno = 0.05
    Float mind = 0.05
    Float hwe = 0.000001
    Int cpu_cores = 2
    Int memory_gb = 8
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    # Stage inputs under a shared prefix so plink2 can find all three files
    mkdir -p input
    ln -s "~{pgen}" input/data.pgen
    ln -s "~{pvar}" input/data.pvar
    ln -s "~{psam}" input/data.psam

    plink2 \
      --pfile input/data \
      --maf ~{maf} \
      --geno ~{geno} \
      --mind ~{mind} \
      ~{if hwe > 0 then "--hwe " + hwe else ""} \
      --make-pgen \
      --threads ~{cpu_cores} \
      --memory ~{memory_gb * 1000} \
      --out "~{output_prefix}"
  >>>

  output {
    File out_pgen = "~{output_prefix}.pgen"
    File out_pvar = "~{output_prefix}.pvar"
    File out_psam = "~{output_prefix}.psam"
    File log = "~{output_prefix}.log"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task summary_stats {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Compute allele frequencies, per-variant and per-sample missingness, and Hardy-Weinberg statistics for a PLINK 2 fileset"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-plink2/ww-plink2.wdl"
    outputs: {
        afreq: "Allele frequency report",
        vmiss: "Per-variant missingness report",
        smiss: "Per-sample missingness report",
        hardy: "Hardy-Weinberg equilibrium report",
        log: "PLINK 2 log file"
    }
    topic: "genomics,population_genetics"
    species: "human,eukaryote"
    operation: "statistical_calculation"
    input_sample_required: "pgen:sequence_variations:binary_format,pvar:sequence_variations:tabular,psam:sample_annotation:tabular"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "afreq:allele_frequencies:tabular,vmiss:statistical_estimate_score:tabular,smiss:statistical_estimate_score:tabular,hardy:statistical_estimate_score:tabular"
    output_reference: "none"
  }

  parameter_meta {
    pgen: "PLINK 2 binary genotype file"
    pvar: "PLINK 2 variant information file"
    psam: "PLINK 2 sample information file"
    output_prefix: "Prefix for output files"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File pgen
    File pvar
    File psam
    String output_prefix
    Int cpu_cores = 2
    Int memory_gb = 8
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    mkdir -p input
    ln -s "~{pgen}" input/data.pgen
    ln -s "~{pvar}" input/data.pvar
    ln -s "~{psam}" input/data.psam

    plink2 \
      --pfile input/data \
      --freq \
      --missing \
      --hardy \
      --threads ~{cpu_cores} \
      --memory ~{memory_gb * 1000} \
      --out "~{output_prefix}"
  >>>

  output {
    File afreq = "~{output_prefix}.afreq"
    File vmiss = "~{output_prefix}.vmiss"
    File smiss = "~{output_prefix}.smiss"
    File hardy = "~{output_prefix}.hardy"
    File log = "~{output_prefix}.log"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task ld_prune {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Identify a set of approximately independent variants using windowed pairwise LD pruning"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-plink2/ww-plink2.wdl"
    outputs: {
        prune_in: "List of variant IDs retained after pruning",
        prune_out: "List of variant IDs removed by pruning",
        log: "PLINK 2 log file"
    }
    topic: "genomics,population_genetics"
    species: "human,eukaryote"
    operation: "linkage_disequilibrium_analysis"
    input_sample_required: "pgen:sequence_variations:binary_format,pvar:sequence_variations:tabular,psam:sample_annotation:tabular"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "prune_in:sequence_variations:textual_format,prune_out:sequence_variations:textual_format"
    output_reference: "none"
  }

  parameter_meta {
    pgen: "PLINK 2 binary genotype file"
    pvar: "PLINK 2 variant information file"
    psam: "PLINK 2 sample information file"
    output_prefix: "Prefix for output files"
    window_size: "Sliding window size in variant count (or use a kb suffix, e.g. 50kb)"
    step_size: "Number of variants to shift the window at each step"
    r2_threshold: "Pairwise r^2 threshold above which one variant of the pair is pruned"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File pgen
    File pvar
    File psam
    String output_prefix
    String window_size = "50"
    Int step_size = 5
    Float r2_threshold = 0.2
    Int cpu_cores = 2
    Int memory_gb = 8
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    mkdir -p input
    ln -s "~{pgen}" input/data.pgen
    ln -s "~{pvar}" input/data.pvar
    ln -s "~{psam}" input/data.psam

    plink2 \
      --pfile input/data \
      --indep-pairwise ~{window_size} ~{step_size} ~{r2_threshold} \
      --threads ~{cpu_cores} \
      --memory ~{memory_gb * 1000} \
      --out "~{output_prefix}"
  >>>

  output {
    File prune_in = "~{output_prefix}.prune.in"
    File prune_out = "~{output_prefix}.prune.out"
    File log = "~{output_prefix}.log"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task pca {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Compute principal components of the sample genotype matrix, optionally restricted to a variant list such as an LD-pruned set"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-plink2/ww-plink2.wdl"
    outputs: {
        eigenvec: "Principal component scores for each sample",
        eigenval: "Eigenvalues for each principal component",
        log: "PLINK 2 log file"
    }
    topic: "genomics,population_genetics"
    species: "human,eukaryote"
    operation: "principal_component_analysis"
    input_sample_required: "pgen:sequence_variations:binary_format,pvar:sequence_variations:tabular,psam:sample_annotation:tabular"
    input_sample_optional: "extract_variants:sequence_variations:textual_format"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "eigenvec:sequence_variations:tabular,eigenval:statistical_estimate_score:textual_format"
    output_reference: "none"
  }

  parameter_meta {
    pgen: "PLINK 2 binary genotype file"
    pvar: "PLINK 2 variant information file"
    psam: "PLINK 2 sample information file"
    output_prefix: "Prefix for output files"
    extract_variants: "Optional file of variant IDs to restrict the analysis to (e.g. prune.in from ld_prune)"
    num_pcs: "Number of principal components to compute"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File pgen
    File pvar
    File psam
    String output_prefix
    File? extract_variants
    Int num_pcs = 10
    Int cpu_cores = 2
    Int memory_gb = 8
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    mkdir -p input
    ln -s "~{pgen}" input/data.pgen
    ln -s "~{pvar}" input/data.pvar
    ln -s "~{psam}" input/data.psam

    plink2 \
      --pfile input/data \
      ~{if defined(extract_variants) then "--extract " + extract_variants else ""} \
      --pca ~{num_pcs} \
      --threads ~{cpu_cores} \
      --memory ~{memory_gb * 1000} \
      --out "~{output_prefix}"
  >>>

  output {
    File eigenvec = "~{output_prefix}.eigenvec"
    File eigenval = "~{output_prefix}.eigenval"
    File log = "~{output_prefix}.log"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task glm {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Run per-variant association tests (linear or logistic regression, chosen automatically from the phenotype type) with PLINK 2 --glm"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-plink2/ww-plink2.wdl"
    outputs: {
        results: "Association result file(s), one per phenotype (*.glm.linear or *.glm.logistic.hybrid)",
        log: "PLINK 2 log file"
    }
    topic: "genomics,population_genetics"
    species: "human,eukaryote"
    operation: "genome_wide_association_study"
    input_sample_required: "pgen:sequence_variations:binary_format,pvar:sequence_variations:tabular,psam:sample_annotation:tabular,pheno_file:phenotype:tabular"
    input_sample_optional: "covar_file:sample_annotation:tabular"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "results:statistical_estimate_score:tabular"
    output_reference: "none"
  }

  parameter_meta {
    pgen: "PLINK 2 binary genotype file"
    pvar: "PLINK 2 variant information file"
    psam: "PLINK 2 sample information file"
    pheno_file: "Phenotype file with a header line starting with #IID (or #FID IID)"
    pheno_name: "Comma-separated phenotype column name(s) to test"
    covar_file: "Optional covariate file (e.g. the eigenvec output of the pca task)"
    covar_names: "Comma-separated covariate column names to use from covar_file (all columns if omitted)"
    output_prefix: "Prefix for output files"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File pgen
    File pvar
    File psam
    File pheno_file
    String pheno_name
    File? covar_file
    String? covar_names
    String output_prefix
    Int cpu_cores = 2
    Int memory_gb = 8
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    mkdir -p input
    ln -s "~{pgen}" input/data.pgen
    ln -s "~{pvar}" input/data.pvar
    ln -s "~{psam}" input/data.psam

    plink2 \
      --pfile input/data \
      --pheno "~{pheno_file}" \
      --pheno-name "~{pheno_name}" \
      ~{if defined(covar_file) then "--covar " + covar_file else ""} \
      ~{if defined(covar_names) then "--covar-name " + covar_names else ""} \
      --glm hide-covar ~{if defined(covar_file) then "" else "allow-no-covars"} \
      --threads ~{cpu_cores} \
      --memory ~{memory_gb * 1000} \
      --out "~{output_prefix}"
  >>>

  output {
    Array[File] results = glob("~{output_prefix}.*.glm.*")
    File log = "~{output_prefix}.log"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task clump {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Organize association results into LD-based clumps around index variants using PLINK 2 --clump"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-plink2/ww-plink2.wdl"
    outputs: {
        clumps: "Clump report with one row per index variant (header-only if no variant passes the index p-value threshold)",
        log: "PLINK 2 log file"
    }
    topic: "genomics,population_genetics"
    species: "human,eukaryote"
    operation: "linkage_disequilibrium_analysis"
    input_sample_required: "pgen:sequence_variations:binary_format,pvar:sequence_variations:tabular,psam:sample_annotation:tabular,assoc_results:statistical_estimate_score:tabular"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "clumps:statistical_estimate_score:tabular"
    output_reference: "none"
  }

  parameter_meta {
    pgen: "PLINK 2 binary genotype file (used to compute LD between variants)"
    pvar: "PLINK 2 variant information file"
    psam: "PLINK 2 sample information file"
    assoc_results: "One or more association result files, e.g. the results output of the glm task"
    output_prefix: "Prefix for output files"
    p1: "Index variant p-value ceiling, as text (e.g. 5e-8); a String because WDL writes small Float values such as 5e-8 as 0.000000"
    p2: "Secondary p-value threshold for variants that may join a clump, as text (e.g. 0.01)"
    r2: "LD r^2 threshold for joining a clump"
    kb: "Clump radius in kilobases"
    id_field: "Name of the variant ID column in the association files"
    p_field: "Name of the p-value column in the association files"
    test: "Value of the TEST column to keep when that column exists (e.g. ADD)"
    allow_overlap: "Allow non-index variants to join multiple clumps"
    unphased: "Use unphased instead of phased r^2"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File pgen
    File pvar
    File psam
    Array[File] assoc_results
    String output_prefix
    String p1 = "0.0001"
    String p2 = "0.01"
    Float r2 = 0.5
    Int kb = 250
    String id_field = "ID"
    String p_field = "P"
    String test = "ADD"
    Boolean allow_overlap = false
    Boolean unphased = false
    Int cpu_cores = 2
    Int memory_gb = 8
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    mkdir -p input
    ln -s "~{pgen}" input/data.pgen
    ln -s "~{pvar}" input/data.pvar
    ln -s "~{psam}" input/data.psam

    plink2 \
      --pfile input/data \
      --clump ~{sep=" " assoc_results} \
      --clump-p1 ~{p1} \
      --clump-p2 ~{p2} \
      --clump-r2 ~{r2} \
      --clump-kb ~{kb} \
      --clump-id-field "~{id_field}" \
      --clump-p-field "~{p_field}" \
      --clump-test "~{test}" \
      ~{if allow_overlap then "--clump-allow-overlap" else ""} \
      ~{if unphased then "--clump-unphased" else ""} \
      --threads ~{cpu_cores} \
      --memory ~{memory_gb * 1000} \
      --out "~{output_prefix}"

    # PLINK 2 may skip writing the report when no index variants are found;
    # emit an empty file so the output is always present
    if [ ! -f "~{output_prefix}.clumps" ]; then
      touch "~{output_prefix}.clumps"
    fi
  >>>

  output {
    File clumps = "~{output_prefix}.clumps"
    File log = "~{output_prefix}.log"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task clumps_to_loci {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Convert the index variants of a PLINK 2 clump report into genomic loci (a fixed window around each index variant, with overlapping windows merged), for example to fine-map each locus separately"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-plink2/ww-plink2.wdl"
    outputs: {
        loci: "Loci as CHR:START-END strings (chromosome without a chr prefix, inclusive positions), sorted by position; empty if the clump report has no index variants",
        loci_file: "The same loci, one per line"
    }
    topic: "genomics,population_genetics"
    species: "human,eukaryote"
    operation: "linkage_disequilibrium_analysis"
    input_sample_required: "clumps:statistical_estimate_score:tabular"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "loci_file:genome_region:textual_format"
    output_reference: "none"
  }

  parameter_meta {
    clumps: "Clump report from the clump task (header with #CHROM and POS columns)"
    window_kb: "Window radius in kilobases around each index variant; overlapping windows are merged into one locus"
    docker_image: "Docker image to use for this task (needs awk and sort)"
  }

  input {
    File clumps
    Int window_kb = 250
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    # Window around each index variant (start clipped at 1), sorted by chromosome then start,
    # then overlapping windows on the same chromosome are merged
    awk -v window=~{window_kb * 1000} '
      NR == 1 {
        for (i = 1; i <= NF; i++) {
          if ($i == "#CHROM" || $i == "CHROM") chrom_col = i
          if ($i == "POS") pos_col = i
        }
        if (chrom_col == 0 || pos_col == 0) {
          print "ERROR: could not find #CHROM and POS columns in the clump report" > "/dev/stderr"
          exit 1
        }
        next
      }
      {
        chrom = $chrom_col
        sub(/^chr/, "", chrom)
        start = $pos_col - window
        if (start < 1) start = 1
        print chrom "\t" start "\t" $pos_col + window
      }
    ' "~{clumps}" \
      | sort -k1,1 -k2,2n \
      | awk -F'\t' '
          {
            if ($1 == chrom && $2 <= end) {
              if ($3 > end) end = $3
            } else {
              if (chrom != "") print chrom ":" start "-" end
              chrom = $1
              start = $2
              end = $3
            }
          }
          END { if (chrom != "") print chrom ":" start "-" end }
        ' > loci.txt

    echo "Loci found: $(wc -l < loci.txt)"
    cat loci.txt
  >>>

  output {
    Array[String] loci = read_lines("loci.txt")
    File loci_file = "loci.txt"
  }

  runtime {
    docker: docker_image
    cpu: 1
    memory: "2 GB"
  }
}

task ld_matrix {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Compute a square LD correlation matrix (signed r) for a list of variants from a PLINK 2 reference panel, with correlations coded relative to the given effect alleles and rows in the order of the variant list. Fails if any variant is missing from the panel or if an effect allele is neither REF nor ALT. Variants with no variation in the panel have an undefined correlation, which fails the task unless zero_monomorphic is true"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-plink2/ww-plink2.wdl"
    outputs: {
        ld_matrix: "Tab-delimited square matrix of signed correlations with no header, rows and columns in the order of variants_file",
        variant_ids: "Variant IDs in matrix row and column order",
        log: "PLINK 2 log file"
    }
    topic: "genomics,population_genetics"
    species: "human,eukaryote"
    operation: "linkage_disequilibrium_analysis"
    input_sample_required: "pgen:sequence_variations:binary_format,pvar:sequence_variations:tabular,psam:sample_annotation:tabular,variants_file:sequence_variations:tabular"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "ld_matrix:statistical_estimate_score:tabular,variant_ids:sequence_variations:textual_format"
    output_reference: "none"
  }

  parameter_meta {
    pgen: "PLINK 2 binary genotype file of the reference panel"
    pvar: "PLINK 2 variant information file of the reference panel; variant IDs must match those in variants_file"
    psam: "PLINK 2 sample information file of the reference panel"
    variants_file: "Tab-delimited file with a header row and the columns variant ID, CHR, POS, effect allele, other allele (such as the shared_variants output of ww-gwaslab export_sumstats); the ID and effect allele columns are used, and the row order sets the matrix order"
    output_prefix: "Prefix for output files"
    zero_monomorphic: "If true, set the undefined correlations of variants with no variation in the panel to 0 (1 on the diagonal) and report how many there were; if false, fail when any exist"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File pgen
    File pvar
    File psam
    File variants_file
    String output_prefix
    Boolean zero_monomorphic = false
    Int cpu_cores = 2
    Int memory_gb = 8
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    mkdir -p input
    ln -s "~{pgen}" input/data.pgen
    ln -s "~{pvar}" input/data.pvar
    ln -s "~{psam}" input/data.psam

    # Variant IDs in the requested order, and the effect allele of each
    awk -F'\t' 'NR > 1 { print $1 }' "~{variants_file}" > requested_ids.txt
    awk -F'\t' 'NR > 1 { print $1 "\t" $4 }' "~{variants_file}" > effect_alleles.txt

    # Every variant must be in the panel with the effect allele as its REF or ALT. This is checked
    # first because --ref-allele force would otherwise overwrite REF with an unrelated allele
    awk -F'\t' '
      FNR == NR { effect[$1] = $2; next }
      /^#/ { next }
      ($3 in effect) {
        found[$3] = 1
        if (effect[$3] != $4 && effect[$3] != $5) {
          if (++n_bad <= 5) print "ERROR: effect allele " effect[$3] " of " $3 " is neither REF (" $4 ") nor ALT (" $5 ")" > "/dev/stderr"
        }
      }
      END {
        for (id in effect) if (!(id in found)) { if (++n_missing <= 5) print "ERROR: variant " id " is not in the reference panel" > "/dev/stderr" }
        if (n_bad > 0 || n_missing > 0) {
          print "ERROR: " n_bad+0 " variants with a mismatched effect allele and " n_missing+0 " variants missing from the panel (first 5 of each shown)" > "/dev/stderr"
          exit 1
        }
      }
    ' effect_alleles.txt input/data.pvar

    # PLINK 2 cannot change REF alleles in the same run as --r-unphased, so first write the requested
    # variants with REF set to the effect allele, then compute r relative to REF ('ref-based')
    plink2 \
      --pfile input/data \
      --extract requested_ids.txt \
      --ref-allele force effect_alleles.txt 2 1 \
      --make-pgen \
      --threads ~{cpu_cores} \
      --memory ~{memory_gb * 1000} \
      --out ld_input

    plink2 \
      --pfile ld_input \
      --r-unphased square ref-based \
      --threads ~{cpu_cores} \
      --memory ~{memory_gb * 1000} \
      --out "~{output_prefix}"

    # PLINK 2 writes the matrix in panel order, which must match the requested order
    if ! cmp -s requested_ids.txt "~{output_prefix}.unphased.vcor1.vars"; then
      echo "ERROR: the panel order of the variants differs from the order of variants_file" >&2
      exit 1
    fi

    # Variants with no variation in the panel have an undefined correlation (nan) in their row and column
    if grep -qi "nan" "~{output_prefix}.unphased.vcor1"; then
      if [ "~{zero_monomorphic}" = "true" ]; then
        awk -F'\t' 'BEGIN { OFS = "\t" }
          {
            for (col = 1; col <= NF; col++) {
              if (tolower($col) == "nan") {
                if (col == NR) n_monomorphic++
                $col = (col == NR) ? 1 : 0
              }
            }
            print
          }
          END { print n_monomorphic + 0 " variants with no variation in the panel set to zero correlation with all others" > "/dev/stderr" }
        ' "~{output_prefix}.unphased.vcor1" > filled_matrix.tsv
        mv filled_matrix.tsv "~{output_prefix}.unphased.vcor1"
      else
        echo "ERROR: the LD matrix contains missing values, from variants with no variation in the panel (set zero_monomorphic to true to give them zero correlation)" >&2
        exit 1
      fi
    fi

    mv "~{output_prefix}.unphased.vcor1" "~{output_prefix}.ld.tsv"
    mv "~{output_prefix}.unphased.vcor1.vars" "~{output_prefix}.variant_ids.txt"
  >>>

  output {
    File ld_matrix = "~{output_prefix}.ld.tsv"
    File variant_ids = "~{output_prefix}.variant_ids.txt"
    File log = "~{output_prefix}.log"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}
