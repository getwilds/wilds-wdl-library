## WILDS WDL module for downloading reference data for testing purposes.
## Designed to be a modular component within the WILDS ecosystem that can be used
## independently or integrated with other WILDS workflows.

version 1.0

task download_ref_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads chromosome or whole-genome FASTA + GTF + BED + samtools index/dict from a UCSC assembly. For hg38, also fetches a matching GFF3 from NCBI (UCSC doesn't publish one)."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        fasta: "Reference genome FASTA file",
        fasta_index: "Index file for the reference FASTA",
        dict: "Dictionary file for the reference FASTA",
        gtf: "GTF file containing gene annotations for the specified chromosome",
        gff3: "GFF3 file containing gene annotations for the specified chromosome (only populated when version is hg38)",
        bed: "BED file covering the entire chromosome"
    }
  }

  parameter_meta {
    chromo: "Chromosome to download (e.g., chr1, chr2, etc.)"
    version: "UCSC reference genome version (e.g., hg38, mm10, dm6, sacCer3)"
    region: "Optional region coordinates to extract from chromosome in format '1-30000000'. If not specified, uses entire chromosome."
    output_name: "Optional name for output files (default: uses chromo name)"
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    String chromo = "chr1"
    String version = "hg38"
    String? region
    String? output_name
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/samtools:1.11"
  }

  String final_output_name = select_first([output_name, chromo])

  command <<<
    set -euo pipefail

    # Try the per-chromosome FASTA first (available for hg19/hg38/mm10/etc.).
    # Fall back to the whole-genome bigZips FASTA for assemblies that don't ship
    # per-chromosome files (e.g. dm6, sacCer3) — extract the requested chromosome
    # via samtools faidx after downloading.
    # The probe retries timeouts and 5xx errors (wget does not retry a 404), so a flaky
    # server does not trigger the much larger whole-genome fallback; only a 404 does.
    # If the probe itself hits the hard time limit (exit 124), fail instead of falling back.
    PROBE_RC=0
    timeout 120 wget -nv --no-check-certificate --spider --tries=3 --waitretry=5 --timeout=30 --retry-connrefused \
      "http://hgdownload.soe.ucsc.edu/goldenPath/~{version}/chromosomes/~{chromo}.fa.gz" || PROBE_RC=$?
    if [ "$PROBE_RC" -eq 124 ]; then
      echo "ERROR: probe for ~{version}/~{chromo} timed out; not falling back to the whole-genome download" >&2
      exit 1
    fi
    if [ "$PROBE_RC" -eq 0 ]; then
      timeout 900 wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -nv --no-check-certificate -O "~{chromo}.fa.gz" "http://hgdownload.soe.ucsc.edu/goldenPath/~{version}/chromosomes/~{chromo}.fa.gz"
      gunzip "~{chromo}.fa.gz"
      mv "~{chromo}.fa" temp.fa
    else
      echo "No per-chromosome FASTA for ~{version}/~{chromo}; falling back to whole-genome bigZips download"
      timeout 900 wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -nv --no-check-certificate -O "~{version}.fa.gz" "http://hgdownload.soe.ucsc.edu/goldenPath/~{version}/bigZips/~{version}.fa.gz"
      gunzip "~{version}.fa.gz"
      samtools faidx "~{version}.fa"
      samtools faidx "~{version}.fa" "~{chromo}" > temp.fa
      rm "~{version}.fa" "~{version}.fa.fai"
    fi

    # Subset to specified region if provided
    REGION="~{if defined(region) then region else ""}"
    if [ -n "$REGION" ]; then
      samtools faidx temp.fa
      samtools faidx temp.fa "~{chromo}:$REGION" | sed "s/>~{chromo}:$REGION/>~{chromo}/" > "~{final_output_name}.fa"
      rm temp.fa temp.fa.fai
    else
      mv temp.fa "~{final_output_name}.fa"
    fi

    # Create FASTA index file (.fai) for bcftools and other tools
    samtools faidx "~{final_output_name}.fa"

    # Create FASTA dictionary file (.dict) for GATK and other tools
    samtools dict "~{final_output_name}.fa" > "~{final_output_name}.dict"

    # Download GTF file
    timeout 900 wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -nv --no-check-certificate -O "~{version}.ncbiRefSeq.gtf.gz" "http://hgdownload.soe.ucsc.edu/goldenPath/~{version}/bigZips/genes/~{version}.ncbiRefSeq.gtf.gz"
    gunzip "~{version}.ncbiRefSeq.gtf.gz"
    # Extract only chromosome annotations
    grep "^~{chromo}[[:space:]]" "~{version}.ncbiRefSeq.gtf" > temp.gtf
    rm "~{version}.ncbiRefSeq.gtf"

    # If region is specified, filter GTF to only include genes in that region
    if [ -n "$REGION" ]; then
      # Extract start and end positions from region (format: 1-30000000)
      REGION_START=$(echo "$REGION" | cut -d'-' -f1)
      REGION_END=$(echo "$REGION" | cut -d'-' -f2)
      # Filter GTF to only include features within the region
      awk -v start="$REGION_START" -v end="$REGION_END" '$4 <= end && $5 >= start' temp.gtf > "~{final_output_name}.gtf"
      rm temp.gtf
    else
      mv temp.gtf "~{final_output_name}.gtf"
    fi

    # Create a BED file covering the entire chromosome/region
    # Get length from the FASTA file
    CHR_LENGTH=$(($(grep -v "^>" "~{final_output_name}.fa" | tr -d '\n' | wc -c)))
    echo -e "~{chromo}\t0\t${CHR_LENGTH}" > "~{final_output_name}.bed"

    # UCSC doesn't publish a GFF3 alongside its GTF, so for hg38 fetch the
    # matching annotation from NCBI instead (coordinates match UCSC's hg38
    # base-for-base, since both trace back to GRCh38). NCBI's GFF3 uses
    # RefSeq accessions (e.g. NC_000001.11) rather than UCSC chromosome
    # names, so map the standard chromosome names before filtering.
    # Note: --no-check-certificate is used for all downloads in this task because the getwilds/samtools:1.11
    # container's CA bundle is older than the intermediate CA that NCBI's FTP
    # endpoint presents, so strict TLS verification fails (see download_pao1_ref).
    if [ "~{version}" = "hg38" ]; then
      declare -A CHR_ACCESSIONS=(
        [chr1]="NC_000001.11" [chr2]="NC_000002.12" [chr3]="NC_000003.12"
        [chr4]="NC_000004.12" [chr5]="NC_000005.10" [chr6]="NC_000006.12"
        [chr7]="NC_000007.14" [chr8]="NC_000008.11" [chr9]="NC_000009.12"
        [chr10]="NC_000010.11" [chr11]="NC_000011.10" [chr12]="NC_000012.12"
        [chr13]="NC_000013.11" [chr14]="NC_000014.9" [chr15]="NC_000015.10"
        [chr16]="NC_000016.10" [chr17]="NC_000017.11" [chr18]="NC_000018.10"
        [chr19]="NC_000019.10" [chr20]="NC_000020.11" [chr21]="NC_000021.9"
        [chr22]="NC_000022.11" [chrX]="NC_000023.11" [chrY]="NC_000024.10"
        [chrM]="NC_012920.1"
      )
      ACCESSION="${CHR_ACCESSIONS[~{chromo}]:-}"
      if [ -n "$ACCESSION" ]; then
        BASE_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14"
        timeout 900 wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -nv --no-check-certificate -O "GRCh38.gff3.gz" "${BASE_URL}/GCF_000001405.40_GRCh38.p14_genomic.gff.gz"
        gunzip "GRCh38.gff3.gz"
        # Extract only this chromosome's annotations (by RefSeq accession),
        # renaming column 1 from the RefSeq accession to the UCSC chromosome
        # name so it matches the FASTA's sequence header (~{chromo}) above.
        awk -F'\t' -v OFS='\t' -v acc="$ACCESSION" -v chr="~{chromo}" \
          '$1 == acc { $1 = chr; print }' "GRCh38.gff3" > temp.gff3
        rm "GRCh38.gff3"

        if [ -n "$REGION" ]; then
          awk -F'\t' -v start="$REGION_START" -v end="$REGION_END" \
            '$4 <= end && $5 >= start' temp.gff3 > "~{final_output_name}.gff3"
          rm temp.gff3
        else
          mv temp.gff3 "~{final_output_name}.gff3"
        fi
      fi
    fi
  >>>

  output {
    File fasta = "~{final_output_name}.fa"
    File fasta_index = "~{final_output_name}.fa.fai"
    File dict = "~{final_output_name}.dict"
    File gtf = "~{final_output_name}.gtf"
    File? gff3 = "~{final_output_name}.gff3"
    File bed = "~{final_output_name}.bed"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task merge_fastas_with_prefix {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Concatenates two FASTAs, prepending a configurable prefix to the second one's contig names. Used to assemble experimental + spike-in references with a distinguishing prefix on the spike-in contigs."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        merged_fasta: "Merged FASTA: first_fasta contigs unchanged, second_fasta contigs renamed with the prefix",
        merged_fasta_index: "samtools .fai index for the merged FASTA"
    }
  }

  parameter_meta {
    first_fasta: "FASTA whose contig names are kept as-is in the merged output"
    second_fasta: "FASTA whose contig names get the prefix prepended in the merged output"
    second_prefix: "String to prepend to every contig name in second_fasta (e.g. 'hg38')"
    output_name: "Output filename prefix (without the .fa extension)"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File first_fasta
    File second_fasta
    String second_prefix
    String output_name
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/samtools:1.11"
  }

  command <<<
    set -eo pipefail

    cat "~{first_fasta}" > "~{output_name}.fa"
    sed "s/^>/>~{second_prefix}/" "~{second_fasta}" >> "~{output_name}.fa"

    samtools faidx "~{output_name}.fa"
  >>>

  output {
    File merged_fasta = "~{output_name}.fa"
    File merged_fasta_index = "~{output_name}.fa.fai"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_rrna_reference {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads the human 45S rRNA precursor (NR_046235.3, ~13 kb) from NCBI Entrez. Single-sequence FASTA suitable for building a small bowtie2 index for PRO-seq rRNA depletion."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        fasta: "Human 45S rRNA precursor FASTA"
    }
  }

  parameter_meta {
    output_name: "Output filename prefix (without the .fa extension)"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    String output_name = "human_45S_rRNA"
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/samtools:1.11"
  }

  command <<<
    set -eo pipefail

    # NR_046235.3: Homo sapiens RNA, 45S pre-ribosomal N5 (RNA45SN5)
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "~{output_name}.fa" \
      "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NR_046235.3&rettype=fasta&retmode=text"

    # Sanity check: the fetch must produce a non-empty FASTA with at least one record.
    if ! grep -q "^>" "~{output_name}.fa"; then
      echo "ERROR: NCBI efetch did not return a valid FASTA" >&2
      exit 1
    fi
  >>>

  output {
    File fasta = "~{output_name}.fa"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_fastq_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads small example FASTQ files for WILDS WDL test runs. Renames to Illumina naming convention with optional gzip compression."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        r1_fastq: "R1 fastq file downloaded for the sample in question",
        r2_fastq: "R2 fastq file downloaded for the sample in question"
    }
  }

  parameter_meta {
    prefix: "Sample prefix for output filenames (default: 'testdata')"
    gzip_output: "Compress output files with gzip (default: false)"
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Boolean gzip_output = false
    String prefix = "testdata"
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/awscli:2.27.49"
  }

  # Determine output filenames based on prefix and gzip setting
  String gz_ext = if gzip_output then ".gz" else ""
  String r1_base = "~{prefix}_S1_L001_R1_001.fastq"
  String r2_base = "~{prefix}_S1_L001_R2_001.fastq"
  String r1_output = "~{r1_base}~{gz_ext}"
  String r2_output = "~{r2_base}~{gz_ext}"

  command <<<
    set -eo pipefail

    # Download example FASTQ files from GATK test data bucket
    aws s3 cp --no-sign-request s3://gatk-test-data/wgs_fastq/NA12878_20k/H06HDADXX130110.1.ATCACGAT.20k_reads_1.fastq "~{r1_base}"
    aws s3 cp --no-sign-request s3://gatk-test-data/wgs_fastq/NA12878_20k/H06HDADXX130110.1.ATCACGAT.20k_reads_2.fastq "~{r2_base}"

    # Optionally gzip the output FASTQ files
    if [ "~{gzip_output}" == "true" ]; then
      gzip "~{r1_base}"
      gzip "~{r2_base}"
    fi
  >>>

  output {
    File r1_fastq = r1_output
    File r2_fastq = r2_output
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task interleave_fastq {
  meta {
    author: "Emma Bishop"
    email: "ebishop@fredhutch.org"
    description: "Interleaves a set of R1 and R2 FASTQ files"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        inter_fastq: "Interleaved FASTQ"
    }
  }

  parameter_meta {
    r1_fq: "Forward (R1) FASTQ file"
    r2_fq: "Reverse (R2) FASTQ file"
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    File r1_fq
    File r2_fq
    Int cpu_cores = 2
    Int memory_gb = 4
    String docker_image = "getwilds/awscli:2.27.49"
  }

  command <<<
    # Read in both files in groups of four lines each
    paste <(gunzip -c ~{r1_fq} | paste - - - -) <(gunzip -c ~{r2_fq} | paste - - - -) | \
    # Interleave lines from each file, modifying quality score characters and including "+" lines
    awk -v OFS="\n" -v FS="\t" '{gsub(/#/, "!", $4); gsub(/#/, "!", $8); print($1,$2,"+",$4,$5,$6,"+",$8)}' | \
    gzip > interleaved.fastq.gz
  >>>

  output {
    File inter_fastq = "interleaved.fastq.gz"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_cram_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads small example CRAM files for WILDS WDL test runs"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        cram: "CRAM file downloaded for the sample in question",
        crai: "Index file for the CRAM file"
    }
  }

  parameter_meta {
    ref_fasta: "Reference genome FASTA file to use for CRAM conversion"
    chromosome: "Chromosome to extract from the BAM file (default: chr1)"
    output_name: "Optional name for output CRAM file (default: NA12878_{chromosome})"
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    File ref_fasta
    String chromosome = "chr1"
    String? output_name
    Int cpu_cores = 2
    Int memory_gb = 4
    String docker_image = "getwilds/awscli:2.27.49"
  }

  String final_name = select_first([output_name, "NA12878_~{chromosome}"])

  command <<<
    set -euo pipefail

    # Download the small BAM file from GATK test data bucket using AWS CLI
    # This approach works in all environments (Docker, Apptainer, local) unlike samtools S3 streaming
    # Suboptimal approach, but necessary to ensure functionality across environments
    aws s3 cp --no-sign-request \
      s3://gatk-test-data/wgs_bam/NA12878_24RG_hg38/NA12878_24RG_small.hg38.bam \
      NA12878_full.bam
    aws s3 cp --no-sign-request \
      s3://gatk-test-data/wgs_bam/NA12878_24RG_hg38/NA12878_24RG_small.hg38.bai \
      NA12878_full.bam.bai
    touch NA12878_full.bam.bai

    # Extract specified chromosome and subsample to reduce size (using lower subsample rate for CRAM)
    samtools view -@ ~{cpu_cores} -h -b NA12878_full.bam ~{chromosome} | \
    samtools view -@ ~{cpu_cores} -s 0.05 -b - > NA12878.bam
    samtools index -@ ~{cpu_cores} NA12878.bam

    # Copy reference to working directory so samtools can create/read its .fai index
    # (input files are mounted read-only in Sprocket and other container executors)
    cp "~{ref_fasta}" ref.fa
    samtools faidx ref.fa

    # Look up chromosome length from the FASTA index
    CHROM_LEN=$(awk -v chr="~{chromosome}" '$1==chr {print $2}' ref.fa.fai)

    # Only keep primary alignments for the specified chromosome (no supplementary alignments)
    samtools view -@ ~{cpu_cores} -h -f 0x2 NA12878.bam ~{chromosome} | \
      awk -v chr="~{chromosome}" '/^@/ || ($7 == "=" || $7 == chr)' | \
      sed 's/\tSA:Z:[^\t]*//' | \
      sed '/^@SQ/d' | \
      sed "1a@SQ\tSN:~{chromosome}\tLN:${CHROM_LEN}" | \
      samtools view -@ ~{cpu_cores} -b > NA12878_~{chromosome}.bam

    # Index the new BAM file
    samtools index -@ ~{cpu_cores} NA12878_~{chromosome}.bam

    # Convert BAM to CRAM using the local reference copy
    samtools view -@ ~{cpu_cores} -C -T ref.fa -o ~{final_name}.cram NA12878_~{chromosome}.bam
    samtools index -@ ~{cpu_cores} ~{final_name}.cram

    # Clean up intermediate files
    rm NA12878_full.bam NA12878_full.bam.bai NA12878.bam NA12878.bam.bai NA12878_~{chromosome}.bam NA12878_~{chromosome}.bam.bai
  >>>

  output {
    File cram = "~{final_name}.cram"
    File crai = "~{final_name}.cram.crai"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_bam_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads small example BAM files for WILDS WDL test runs"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        bam: "BAM file downloaded for the sample in question",
        bai: "Index file for the BAM file"
    }
  }

  parameter_meta {
    filename: "Filename to save the BAM file as"
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    String filename = "NA12878_chr1.bam"
    Int cpu_cores = 2
    Int memory_gb = 4
    String docker_image = "getwilds/awscli:2.27.49"
  }

  command <<<
    set -euo pipefail

    # Download the small BAM file from GATK test data bucket using AWS CLI
    # This approach works in all environments (Docker, Apptainer, local) unlike samtools S3 streaming
    # Suboptimal approach, but necessary to ensure functionality across environments
    aws s3 cp --no-sign-request \
      s3://gatk-test-data/wgs_bam/NA12878_24RG_hg38/NA12878_24RG_small.hg38.bam \
      NA12878_full.bam
    aws s3 cp --no-sign-request \
      s3://gatk-test-data/wgs_bam/NA12878_24RG_hg38/NA12878_24RG_small.hg38.bai \
      NA12878_full.bam.bai
    touch NA12878_full.bam.bai

    # Extract chr1 and subsample to reduce size
    samtools view -@ ~{cpu_cores} -h -b NA12878_full.bam chr1 | \
    samtools view -@ ~{cpu_cores} -s 0.1 -b - > NA12878.bam
    samtools index -@ ~{cpu_cores} NA12878.bam

    # Only keep primary alignments from chr1 (no supplementary alignments)
    samtools view -@ ~{cpu_cores} -h -f 0x2 NA12878.bam chr1 | \
      awk '/^@/ || ($7 == "=" || $7 == "chr1")' | \
      sed 's/\tSA:Z:[^\t]*//' | \
      sed '/^@SQ/d' | \
      sed '1a@SQ\tSN:chr1\tLN:248956422' | \
      samtools view -@ ~{cpu_cores} -b > "~{filename}"

    # Index the new BAM file
    samtools index -@ ~{cpu_cores} "~{filename}"

    # Clean up intermediate files
    rm NA12878_full.bam NA12878_full.bam.bai NA12878.bam NA12878.bam.bai
  >>>

  output {
    File bam = "~{filename}"
    File bai = "~{filename}.bai"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task inject_synthetic_umis {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Appends a deterministic synthetic 6-mer UMI to each read name in a BAM, mimicking the format produced by fastp --umi. Mates of a pair share a UMI so paired-end UMI dedup tools can run end-to-end without real UMI data."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        umi_bam: "Coordinate-sorted BAM with synthetic UMIs appended to read names",
        umi_bai: "Index for the UMI-tagged BAM"
    }
  }

  parameter_meta {
    input_bam: "BAM whose read names lack UMIs"
    input_bai: "Index for the input BAM"
    sample_name: "Sample name used for output file naming"
    umi_separator: "Character separating the read ID from the appended UMI in the read name"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File input_bam
    File input_bai
    String sample_name
    String umi_separator = ":"
    Int cpu_cores = 2
    Int memory_gb = 4
    String docker_image = "getwilds/awscli:2.27.49"
  }

  command <<<
    set -eo pipefail

    # Stream the BAM as SAM and append a deterministic synthetic 6-mer UMI to each read name.
    # The UMI is derived from the read name itself, so paired mates (which share a name)
    # automatically receive the same UMI -- a requirement for paired-end UMI dedup tools.
    samtools view -h "~{input_bam}" | awk -v sep="~{umi_separator}" 'BEGIN{OFS="\t"}
      # Pass SAM header lines through unchanged
      /^@/ {print; next}
      {
        n = $1
        bases = "ACGT"
        umi = ""
        # Build a 6-base UMI by walking the last 6 characters of the read name in reverse.
        # Each character is mapped to a base in {A,C,G,T} via its position in "ACGT";
        # non-base characters fall back to the loop index so the mapping stays deterministic.
        for (i = 1; i <= 6; i++) {
          c = substr(n, length(n) - i + 1, 1)
          idx = index(bases, c)
          if (idx == 0) idx = i
          umi = umi substr(bases, ((idx - 1) % 4) + 1, 1)
        }
        # Append the UMI to the read name using the configured separator (e.g. "READID:ACGTAC"),
        # matching the format that fastp --umi produces so downstream tools work unchanged.
        $1 = n sep umi
        print
      }' | samtools sort -@ ~{cpu_cores} -o "~{sample_name}.umi.bam" -
    samtools index -@ ~{cpu_cores} "~{sample_name}.umi.bam"
  >>>

  output {
    File umi_bam = "~{sample_name}.umi.bam"
    File umi_bai = "~{sample_name}.umi.bam.bai"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_ichor_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads reference data for ichorCNA analysis on hg38"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        wig_gc: "GC content WIG file for hg38",
        wig_map: "Mapping quality WIG file for hg38",
        centromeres: "Centromere locations for hg38",
        panel_of_norm_rds: "Panel of normals RDS file for hg38"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/samtools:1.11"
  }

  command <<<
    set -euo pipefail

    # Download ichorCNA reference data files
    # These files are used for normalization and centromere locations in ichorCNA analysis
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O gc_hg38_500kb.wig https://raw.githubusercontent.com/broadinstitute/ichorCNA/refs/heads/master/inst/extdata/gc_hg38_500kb.wig
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O map_hg38_500kb.wig https://raw.githubusercontent.com/broadinstitute/ichorCNA/refs/heads/master/inst/extdata/map_hg38_500kb.wig
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O GRCh38.GCA_000001405.2_centromere_acen.txt https://raw.githubusercontent.com/broadinstitute/ichorCNA/refs/heads/master/inst/extdata/GRCh38.GCA_000001405.2_centromere_acen.txt
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O HD_ULP_PoN_500kb_median_normAutosome_mapScoreFiltered_median.rds https://github.com/broadinstitute/ichorCNA/raw/refs/heads/master/inst/extdata/HD_ULP_PoN_500kb_median_normAutosome_mapScoreFiltered_median.rds
  >>>

  output {
    File wig_gc = "gc_hg38_500kb.wig"
    File wig_map = "map_hg38_500kb.wig"
    File centromeres = "GRCh38.GCA_000001405.2_centromere_acen.txt"
    File panel_of_norm_rds = "HD_ULP_PoN_500kb_median_normAutosome_mapScoreFiltered_median.rds"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_tritonnp_data {
  meta {
    author: "Chris Lo"
    email: "clo2@fredhutch.org"
    description: "Downloads test data for TritonNP analysis"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        annotation: "BED annotation file",
        plot_list: "Genes to plot",
        bam: "WGS test file",
        bam_index: "WGS test file index",
        bias: "GC bias",
        reference: "hg19 reference genome fasta",
        reference_index: "Index for hg19 reference genome fasta"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/samtools:1.11"
  }

  command <<<
    set -euo pipefail

    # Download TritonNP reference data files
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O AR.bed https://github.com/caalo/TritonNP/raw/refs/heads/main/reference_data/AR.bed
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O plot_genes.txt https://github.com/caalo/TritonNP/raw/refs/heads/main/reference_data/plot_genes.txt
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O NA12878.bam https://github.com/caalo/TritonNP/raw/refs/heads/main/test_data/NA12878.bam
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O NA12878.bai https://github.com/caalo/TritonNP/raw/refs/heads/main/test_data/NA12878.bai
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O NA12878.GC_bias.txt https://github.com/caalo/TritonNP/raw/refs/heads/main/test_data/NA12878.GC_bias.txt
    #Download the entire hg19 reference genome
    timeout 900 wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused hgdownload.cse.ucsc.edu/goldenPath/hg19/bigZips/chromFa.tar.gz
    tar -zxvf chromFa.tar.gz
    cat chr*.fa > hg19.fa
    samtools faidx hg19.fa

  >>>

  output {
    File annotation = "AR.bed"
    File plot_list = "plot_genes.txt"
    File bam = "NA12878.bam"
    File bam_index = "NA12878.bai"
    File bias = "NA12878.GC_bias.txt"
    File reference = "hg19.fa"
    File reference_index = "hg19.fa.fai"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_dbsnp_vcf {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads dbSNP VCF files for GATK workflows"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        dbsnp_vcf: "dbSNP VCF file (filtered down if region specified)",
        dbsnp_vcf_index: "Index file for the dbSNP VCF"
    }
  }

  parameter_meta {
    region: "Chromosomal region to filter the dbSNP vcf down to, e.g. NC_000001.11:1-10000000"
    filter_name: "Filename tag to save the dbSNP vcf with"
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    String? region
    String filter_name = "hg38"
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/bcftools:1.19"
  }

  command <<<
    set -euo pipefail

    # Create a full mapping file
    cat > chr_mapping.txt << EOF
    NC_000001.11 chr1
    NC_000002.12 chr2
    NC_000003.12 chr3
    NC_000004.12 chr4
    NC_000005.10 chr5
    NC_000006.12 chr6
    NC_000007.14 chr7
    NC_000008.11 chr8
    NC_000009.12 chr9
    NC_000010.11 chr10
    NC_000011.10 chr11
    NC_000012.12 chr12
    NC_000013.11 chr13
    NC_000014.9 chr14
    NC_000015.10 chr15
    NC_000016.10 chr16
    NC_000017.11 chr17
    NC_000018.10 chr18
    NC_000019.10 chr19
    NC_000020.11 chr20
    NC_000021.9 chr21
    NC_000022.11 chr22
    NC_000023.11 chrX
    NC_000024.10 chrY
    NC_012920.1 chrMT
    EOF

    # Download filtered dbSNP vcf from NCBI and rename chromosomes
    timeout 900 bcftools view ~{if defined(region) then "-r " + region else ""} \
      https://ftp.ncbi.nlm.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz | \
    bcftools annotate --rename-chrs chr_mapping.txt \
      -O z -o "dbsnp.~{filter_name}.vcf.gz"

    # Index the filtered VCF
    bcftools index --tbi "dbsnp.~{filter_name}.vcf.gz"
  >>>

  output {
    File dbsnp_vcf = "dbsnp.~{filter_name}.vcf.gz"
    File dbsnp_vcf_index = "dbsnp.~{filter_name}.vcf.gz.tbi"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_known_indels_vcf {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads known indel VCF files for GATK workflows"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        known_indels_vcf: "Known indels VCF file (filtered down if region specified)",
        known_indels_vcf_index: "Index file for the known indels VCF"
    }
  }

  parameter_meta {
    region: "Chromosomal region to filter the known indels vcf down to, e.g. chr1:1-10000000"
    filter_name: "Filename tag to save the known indels vcf with"
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    String? region
    String filter_name = "hg38"
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/bcftools:1.19"
  }

  command <<<
    set -eo pipefail

    # Download filtered known indels vcf from 1000 Genomes EBI FTP
    # Note: The original Google Cloud Storage URL (genomics-public-data) now inaccessible
    timeout 900 bcftools view ~{if defined(region) then "-r " + region else ""} \
    https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/other_mapping_resources/Mills_and_1000G_gold_standard.indels.b38.primary_assembly.vcf.gz \
    -O z -o "mills_1000g_known_indels.~{filter_name}.vcf.gz"

    # Index the filtered VCF
    bcftools index --tbi "mills_1000g_known_indels.~{filter_name}.vcf.gz"
  >>>

  output {
    File known_indels_vcf = "mills_1000g_known_indels.~{filter_name}.vcf.gz"
    File known_indels_vcf_index = "mills_1000g_known_indels.~{filter_name}.vcf.gz.tbi"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_gnomad_vcf {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads gnomad VCF files for GATK workflows"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        gnomad_vcf: "Gnomad VCF file (filtered down if region specified)",
        gnomad_vcf_index: "Index file for the gnomad VCF"
    }
  }

  parameter_meta {
    region: "Chromosomal region to filter the gnomad vcf down to, e.g. chr1:1-10000000"
    filter_name: "Filename tag to save the gnomad vcf with"
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    String? region
    String filter_name = "hg38"
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/bcftools:1.19"
  }

  command <<<
    set -eo pipefail

    # Download filtered gnomad vcf from GATK
    timeout 900 bcftools view ~{if defined(region) then "-r " + region else ""} \
    https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz \
    -O z -o "gnomad_af_only.~{filter_name}.vcf.gz"

    # Index the filtered VCF
    bcftools index --tbi "gnomad_af_only.~{filter_name}.vcf.gz"
  >>>

  output {
    File gnomad_vcf = "gnomad_af_only.~{filter_name}.vcf.gz"
    File gnomad_vcf_index = "gnomad_af_only.~{filter_name}.vcf.gz.tbi"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_annotsv_vcf {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads test VCF files for structural variant annotation workflows"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        test_vcf: "Test VCF file for AnnotSV"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/samtools:1.11"
  }

  command <<<
    set -euo pipefail

    # Download AnnotSV test VCF file
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O annotsv_test.vcf https://raw.githubusercontent.com/lgmgeo/AnnotSV/refs/heads/master/share/doc/AnnotSV/Example/test2.vcf
  >>>

  output {
    File test_vcf = "annotsv_test.vcf"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task generate_pasilla_counts {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Generate DESeq2 test count matrices and metadata using the pasilla Bioconductor dataset raw files"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        individual_count_files: "Array of individual count files for each sample from Pasilla dataset",
        sample_names: "Array of sample names corresponding to the count files",
        sample_conditions: "Array of sample conditions corresponding to the count files",
        gene_info: "Gene annotation information including gene symbols and descriptions"
    }
  }

  parameter_meta {
    n_samples: "Number of samples to include (default: 7, max: 7 for pasilla dataset)"
    n_genes: "Approximate number of genes to include (will select top expressed genes)"
    condition_name: "Name for the condition column in metadata"
    output_prefix: "Prefix for output files"
    memory_gb: "Memory allocated for the task in GB"
    cpu_cores: "Number of CPU cores allocated for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int n_samples = 7
    Int n_genes = 10000
    String condition_name = "condition"
    String output_prefix = "pasilla"
    Int memory_gb = 4
    Int cpu_cores = 1
    String docker_image = "getwilds/deseq2:1.40.2"
  }

  command <<<
    set -eo pipefail

    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -so generate_pasilla_counts.R \
      "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-deseq2/generate_pasilla_counts.R"

    Rscript generate_pasilla_counts.R \
      --nsamples ~{n_samples} \
      --ngenes ~{n_genes} \
      --condition "~{condition_name}" \
      --prefix "~{output_prefix}"

    echo "Pasilla test data generation completed successfully"
  >>>

  output {
    Array[File] individual_count_files = glob("*.ReadsPerGene.out.tab")
    Array[String] sample_names = read_lines("~{output_prefix}_sample_names.txt")
    Array[String] sample_conditions = read_lines("~{output_prefix}_sample_conditions.txt")
    File gene_info = "~{output_prefix}_gene_info.txt"
  }

  runtime {
    docker: docker_image
    memory: "~{memory_gb} GB"
    cpu: cpu_cores
  }
}

task download_test_transcriptome {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Download a small test transcriptome for RNA-seq quantification testing. NOTE: This uses GENCODE (Ensembl) annotations."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        transcriptome_fasta: "Small test transcriptome FASTA file containing protein-coding transcripts"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/awscli:2.27.49"
  }

  command <<<
    set -eo pipefail

    # Download protein-coding transcriptome from GENCODE for testing
    # This is a relatively small file (~46MB compressed) containing all human protein-coding transcripts
    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -L -o test_transcriptome.fa.gz \
      "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.pc_transcripts.fa.gz"

    # Decompress the file
    gunzip test_transcriptome.fa.gz
  >>>

  output {
    File transcriptome_fasta = "test_transcriptome.fa"
  }

  runtime {
    docker: docker_image
    memory: "~{memory_gb} GB"
    cpu: cpu_cores
  }
}

task create_clean_amplicon_reference {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Extract and clean a reference sequence region for saturation mutagenesis analysis"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        clean_fasta: "Cleaned reference FASTA file with no ambiguous bases",
        clean_fasta_index: "Index file for the cleaned reference FASTA",
        clean_dict: "Dictionary file for the cleaned reference FASTA"
    }
  }

  parameter_meta {
    input_fasta: "Input reference FASTA file"
    region: "Region to extract in format 'chr:start-end' (e.g., 'chr1:1000-2000'). If not specified, uses entire sequence."
    output_name: "Name for the output reference (default: 'amplicon')"
    replace_n_with: "Base to replace N's with (default: 'A'). Use empty string to fail if N's are found."
    cpu_cores: "Number of CPU cores to use"
    memory_gb: "Memory allocation in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    File input_fasta
    String? region
    String output_name = "amplicon"
    String replace_n_with = "A"
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/samtools:1.11"
  }

  command <<<
    set -eo pipefail

    # Symlink input FASTA locally so samtools can write the .fai index
    ln -s "~{input_fasta}" "~{basename(input_fasta)}"

    # Extract region if specified, otherwise use entire sequence
    if [ -n "~{region}" ]; then
      samtools faidx "~{basename(input_fasta)}"
      samtools faidx "~{basename(input_fasta)}" "~{region}" > temp_extract.fa

      # Replace the header with just the chromosome name
      sed "s/^>.*/>~{output_name}/" temp_extract.fa > temp.fa
      rm temp_extract.fa
    else
      cp "~{input_fasta}" temp.fa
    fi

    # Check for N bases and handle according to replace_n_with parameter
    n_count=$(grep -v "^>" temp.fa | grep -o "N" | wc -l || true)

    if [ "$n_count" -gt 0 ]; then
      echo "Found $n_count N bases in the reference sequence"

      if [ -z "~{replace_n_with}" ]; then
        echo "ERROR: N bases found and replace_n_with is empty. Cannot proceed."
        exit 1
      else
        echo "Replacing N bases with '~{replace_n_with}'"
        # Replace N's (both upper and lowercase) in the sequence lines only
        # Removes ambiguous bases (N's) that cause issues with GATK AnalyzeSaturationMutagenesis
        awk '/^>/ {print; next} {gsub(/[Nn]/, "~{replace_n_with}"); print}' temp.fa > "~{output_name}.fa"
      fi
    else
      echo "No N bases found in the reference sequence"
      mv temp.fa "~{output_name}.fa"
    fi

    # Verify no ambiguous bases remain
    remaining_n=$(grep -v "^>" "~{output_name}.fa" | grep -o "[^ACGTacgt]" | wc -l || true)
    if [ "$remaining_n" -gt 0 ]; then
      echo "ERROR: Non-ACGT bases still present after cleaning"
      exit 1
    fi

    echo "Reference cleaned successfully: $(basename '~{output_name}.fa')"

    # Create index and dictionary
    samtools faidx "~{output_name}.fa"
    samtools dict "~{output_name}.fa" > "~{output_name}.dict"
  >>>

  output {
    File clean_fasta = "~{output_name}.fa"
    File clean_fasta_index = "~{output_name}.fa.fai"
    File clean_dict = "~{output_name}.dict"
  }

  runtime {
    docker: docker_image
    memory: "~{memory_gb} GB"
    cpu: cpu_cores
  }
}

task create_pairtree_vcfs {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Creates two small synthetic single-sample SNV VCFs mimicking daughter cell lines with both shared and private mutations, for testing Pairtree's vcf_to_ssm conversion task. Hardcoded values avoid any network dependency."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        sampleA_vcf: "Synthetic single-sample VCF for daughter line A (shares 2 SNVs with line B, has 1 private SNV)",
        sampleB_vcf: "Synthetic single-sample VCF for daughter line B (shares 2 SNVs with line A, has 1 private SNV)"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/awscli:2.27.49"
  }

  command <<<
    set -eo pipefail

    # Two synthetic daughter cell lines sharing a common ancestor: both carry
    # the chr1:100 and chr1:300 SNVs (inherited from the ancestor), while each
    # also carries one private SNV acquired after the lines diverged.
    cat > sampleA.vcf <<'VCF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	sampleA
chr1	100	.	A	G	.	PASS	.	GT:AD:DP	0/1:80,120:200
chr1	200	.	C	T	.	PASS	.	GT:AD:DP	0/1:150,50:200
chr1	300	.	G	A	.	PASS	.	GT:AD:DP	0/1:100,100:200
VCF

    cat > sampleB.vcf <<'VCF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	sampleB
chr1	100	.	A	G	.	PASS	.	GT:AD:DP	0/1:70,130:200
chr1	300	.	G	A	.	PASS	.	GT:AD:DP	0/1:180,20:200
chr1	400	.	T	C	.	PASS	.	GT:AD:DP	0/1:90,110:200
VCF
  >>>

  output {
    File sampleA_vcf = "sampleA.vcf"
    File sampleB_vcf = "sampleB.vcf"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task create_gdc_manifest {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Create a test GDC manifest file with small open-access files for testing gdc-client downloads"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        manifest: "GDC manifest file containing test file UUIDs"
    }
  }

  parameter_meta {
    docker_image: "Docker image to use for this task"
  }

  input {
    String docker_image = "getwilds/awscli:2.27.49"
  }

  command <<<
    set -eo pipefail

    # Create a test manifest file with small open-access TCGA files
    # Format: id, filename, md5, size, state (tab-separated)
    cat > gdc_test_manifest.txt <<'EOF'
id	filename	md5	size	state
6e811713-17b0-4413-a756-af178269824f	TARGET_AML_SampleMatrix_Validation_20180914.xlsx	c2070b78d418c134f48d9b8098c9f7ac	172979	released
39845be3-22cc-439c-b839-69304821f68d	10cf8bf4-5ab3-42ae-b8e4-0f48bea23d96.wxs.aliquot_ensemble_masked.maf.gz	b5b15075483b9000b385add4ded3834b	1137	released
52fd584b-9ca3-4f7e-bdd5-fd9dce3d630b	TARGET_AML_CDE_20230524.xlsx	fc5b42f89b1ac84699b8b10dafed02dc	27667	released
EOF

    echo "Created test GDC manifest with 3 small open-access files"
  >>>

  output {
    File manifest = "gdc_test_manifest.txt"
  }

  runtime {
    docker: docker_image
    memory: "2 GB"
    cpu: 1
  }
}

task download_shapemapper_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads ShapeMapper example data (TPP riboswitch) from the official repository for testing RNA structure analysis workflows"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        target_fa: "Target RNA FASTA file (TPP riboswitch sequence)",
        modified_r1: "R1 FASTQ file from modified/treated sample (TPPplus)",
        modified_r2: "R2 FASTQ file from modified/treated sample (TPPplus)",
        untreated_r1: "R1 FASTQ file from untreated control sample (TPPminus)",
        untreated_r2: "R2 FASTQ file from untreated control sample (TPPminus)"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/samtools:1.11"
  }

  command <<<
    set -eo pipefail

    BASE_URL="https://raw.githubusercontent.com/Weeks-UNC/shapemapper2/master/example_data"

    # Download target RNA FASTA file
    echo "Downloading TPP.fa target sequence..."
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O TPP.fa "${BASE_URL}/TPP.fa"

    # Download and concatenate TPPplus (modified/treated) R1 reads
    echo "Downloading TPPplus (modified) R1 reads..."
    for part in aa ab ac ad; do
      wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "TPPplus_R1_${part}.fastq.gz" \
        "${BASE_URL}/TPPplus/TPPplus_R1_${part}.fastq.gz"
    done
    cat TPPplus_R1_*.fastq.gz > TPPplus_R1.fastq.gz
    rm TPPplus_R1_aa.fastq.gz TPPplus_R1_ab.fastq.gz TPPplus_R1_ac.fastq.gz TPPplus_R1_ad.fastq.gz

    # Download and concatenate TPPplus (modified/treated) R2 reads
    echo "Downloading TPPplus (modified) R2 reads..."
    for part in aa ab ac ad; do
      wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "TPPplus_R2_${part}.fastq.gz" \
        "${BASE_URL}/TPPplus/TPPplus_R2_${part}.fastq.gz"
    done
    cat TPPplus_R2_*.fastq.gz > TPPplus_R2.fastq.gz
    rm TPPplus_R2_aa.fastq.gz TPPplus_R2_ab.fastq.gz TPPplus_R2_ac.fastq.gz TPPplus_R2_ad.fastq.gz

    # Download and concatenate TPPminus (untreated) R1 reads
    echo "Downloading TPPminus (untreated) R1 reads..."
    for part in aa ab ac ad; do
      wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "TPPminus_R1_${part}.fastq.gz" \
        "${BASE_URL}/TPPminus/TPPminus_R1_${part}.fastq.gz"
    done
    cat TPPminus_R1_*.fastq.gz > TPPminus_R1.fastq.gz
    rm TPPminus_R1_aa.fastq.gz TPPminus_R1_ab.fastq.gz TPPminus_R1_ac.fastq.gz TPPminus_R1_ad.fastq.gz

    # Download and concatenate TPPminus (untreated) R2 reads
    echo "Downloading TPPminus (untreated) R2 reads..."
    for part in aa ab ac ad; do
      wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "TPPminus_R2_${part}.fastq.gz" \
        "${BASE_URL}/TPPminus/TPPminus_R2_${part}.fastq.gz"
    done
    cat TPPminus_R2_*.fastq.gz > TPPminus_R2.fastq.gz
    rm TPPminus_R2_aa.fastq.gz TPPminus_R2_ab.fastq.gz TPPminus_R2_ac.fastq.gz TPPminus_R2_ad.fastq.gz

    echo "ShapeMapper example data download complete"
  >>>

  output {
    File target_fa = "TPP.fa"
    File modified_r1 = "TPPplus_R1.fastq.gz"
    File modified_r2 = "TPPplus_R2.fastq.gz"
    File untreated_r1 = "TPPminus_R1.fastq.gz"
    File untreated_r2 = "TPPminus_R2.fastq.gz"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_test_cellranger_ref {
  meta {
    author: "Emma Bishop"
    email: "ebishop@fredhutch.org"
    description: "Download a minimal Cell Ranger reference for testing"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        ref_tar: "Cell Ranger reference transcriptome tarball"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 2
    Int memory_gb = 4
    String docker_image = "getwilds/awscli:2.27.49"
  }

  command <<<
    set -eo pipefail

    # Download a minimal human reference from Swiss Bioinformatics Institute
    # Only chromosomes 21 and 22
    # https://sib-swiss.github.io/single-cell-training-archived/2023.3/day1/introduction_cellranger/#__tabbed_1_1
    # Emma manually extracted and inspected the files within for any obvious
    # safety issues

    echo "Downloading small test reference (728 MB)..."
    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -O https://single-cell-transcriptomics.s3.eu-central-1.amazonaws.com/cellranger_index.tar.gz
    echo "Reference download complete"
  >>>

  output {
    File ref_tar = "cellranger_index.tar.gz"
  }

  runtime {
    docker: docker_image
    memory: "~{memory_gb} GB"
    cpu: cpu_cores
  }
}

task create_diamond_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Create E. coli protein test data and a subset as a test query"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        reference: "Full E. coli proteome FASTA file",
        query: "Subset of first 10 sequences"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/awscli:2.27.49"
  }

  command <<<
    set -eo pipefail

    # Create a small set of E. coli K12 Swiss-Prot protein sequences for testing
    # These are real sequences from UniProt proteome UP000000625 (E. coli K12 / MG1655)
    # Using hardcoded sequences avoids network dependency on UniProt during CI/CD
    cat > ecoli_proteins.fasta <<'FASTA'
>sp|P0A7B8|RS1_ECOLI 30S ribosomal protein S1 OS=Escherichia coli (strain K12) OX=83333 GN=rpsA PE=1 SV=3
MFEADYAQRLNATLNETLNELQMVNPHLMDEALIAGKPIPYVGKNTDITIVNIANRFEAM
MSAVDQLNIQREIKIFPREGRSFGVTTPDDIAQIRQMRNQSVKAEIKHFTIDKMDGLKIY
QDGIIKIITEISELKNKIDVGEEMTPRITEIEQLQENPELTTGKVIVKAKSKQSITVEKV
DPMPVKVRVDVRAEGEGVIERDKASIRDVLKVLPQTPGKKEPKKELQKQEKQINEEAETQ
KNKQKTEPPLKPEANKPAKPAPEKPEQKPEQKAEAQAAAKEAAKKAATPAKKAAEKPAKK
APAKKAEAKPAKKAAEKPAKKAAAPAKKAPAKKDAAKKAATPAKKAAEKPAKKAAAPAK
>sp|P0A7B5|RS2_ECOLI 30S ribosomal protein S2 OS=Escherichia coli (strain K12) OX=83333 GN=rpsB PE=1 SV=1
MAMEQTPKAPVIEIGPKSVVKRYMIVDEKGSITLHALESAGNPDEVQAIVAKAKQVDQER
AAREKLLQAEAERQADQGGKKKKPREKELDAAAEAQAQAEREAARKAAQEKQAAADKGKQE
AEQAKQKEKEAQATQKAAADAKKAAEAKKAAEAKKAAEAKKAAEAKKAAEATKAAE
>sp|P0A7C2|RS3_ECOLI 30S ribosomal protein S3 OS=Escherichia coli (strain K12) OX=83333 GN=rpsC PE=1 SV=1
MARIAGVNLPEHVDFTERDVLVAREGRIVAQNIHPEVKQDKFTQTLNELKKQNPQYGKTS
RRAILRHTPQRIGRIVMIDRGKEPIFHEIPVEALKRSMYEADYKNMQNHIQEAGVTFLAA
RARDMNLPVPIFENPHGRHSGHRIATAMGPKGPFRSRFGAKDRPGR
>sp|P0A7D6|RS4_ECOLI 30S ribosomal protein S4 OS=Escherichia coli (strain K12) OX=83333 GN=rpsD PE=1 SV=1
MARRIMAEKRRSKYAESAEQARVEAAKAAQKAQKEAAKRAKVTGEIVHVRPGTKKESRSQ
SEEQFVPLGFIEQLKEVLGTQNIPIAHKLAAKGGKIVLDVTPLTEQLEQLDIFQAKAQSA
GVNLKVVPAQSGSADQISAKASANMTAVHVRPKKIRDQKMAQEAAKRQKARQERDR
>sp|P0A7E1|RS5_ECOLI 30S ribosomal protein S5 OS=Escherichia coli (strain K12) OX=83333 GN=rpsE PE=1 SV=1
MARIKNIKGRIRGQVTMQVHGKVNRNSGARVRHVSYALGRIHPEIYGQIRKVFTEALKTM
GISNLIHIQSIGKAEGLGRLEAMARRAQELGMDISRLDLKPEYDGRPIDVIMTDAQNQNR
KMLRESRGVTMKRLIERIAQKIGKQLSERQLAEVMREAQKIIG
>sp|P0A7E8|RS6_ECOLI 30S ribosomal protein S6 OS=Escherichia coli (strain K12) OX=83333 GN=rpsF PE=1 SV=2
MDRRVKPAVMRPTKGRIHTSRHKKLQAELGLQDSEAARLRQERQAHQREAQAAAKEQAER
QAQKEAEARQQQRQQQRQQQRGVSRRPQKQSRPKKQSTQVNHRDMKAAKAQQ
>sp|P0A7F3|RS7_ECOLI 30S ribosomal protein S7 OS=Escherichia coli (strain K12) OX=83333 GN=rpsG PE=1 SV=2
MPKKVNPSAAPKAEAAKSEQNLKKLRQELRKHSRSMMQRQKQLTAEELVSREQNAIELAK
TQAAKLIEARQAQLENEIERQQARIAQMREQNKQQEREIERAQAIQREMQNQRSNKRSQKM
RREQ
>sp|P0A7F8|RS8_ECOLI 30S ribosomal protein S8 OS=Escherichia coli (strain K12) OX=83333 GN=rpsH PE=1 SV=1
MARIAKQMSQTDPVRAELAELARKRMAEQAQRQEQHRLQEIQAQRRQAQAEAARLAQEAE
AQKRQLQAEAAKRAQSMAELAARQEEIRQRLSDSATLKLAQEQIAQQQQQEREIARQRQ
ARAQAQEAQRQAEQKAQEQEAKAKAQEAKAKAQEAK
>sp|P0A7G2|RS9_ECOLI 30S ribosomal protein S9 OS=Escherichia coli (strain K12) OX=83333 GN=rpsI PE=1 SV=2
MRINVIAPERMKTLAQELGYKITSVPQRVNPITPVHRIGRKLKLNKQTLRQIITDATISQ
SQVLVKELRALIQEGVDAAEDKEKYAKEKAAAEAQAQREAERKREAEAKAQREAEAKAQRE
AEAKAQREAEAKAQREAEAK
>sp|P0A7H0|RS10_ECOLI 30S ribosomal protein S10 OS=Escherichia coli (strain K12) OX=83333 GN=rpsJ PE=1 SV=1
MKNIRPLHDRVTIMRGQEIKDPGLKMGQNLAITLIRQTTGYAKVQVRDAKATNLEAQLQS
LLDAEQKAKEAAKAAKEAAKAAAKSAKEAAKAAKEAAKAAAKKAKAAKEAAK
FASTA

    # Create subset with first 5 sequences as query
    awk '/^>/ {n++} n<=5' ecoli_proteins.fasta > ecoli_subset.fasta
  >>>

  output {
    File reference = "ecoli_proteins.fasta"
    File query = "ecoli_subset.fasta"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task create_test_protein_fasta {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Create a minimal protein FASTA file with a short peptide for testing structure prediction tools"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        test_fasta: "FASTA file containing a short test protein sequence (Trp-cage miniprotein, 20 residues)"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "ubuntu:22.04"
  }

  command <<<
    set -eo pipefail

    # Trp-cage miniprotein (20 residues) - one of the smallest known folding proteins
    cat > test_protein.fasta <<'FASTA'
>test_trpcage
NLYIQWLKDGGPSSGRPPPS
FASTA
  >>>

  output {
    File test_fasta = "test_protein.fasta"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task create_test_alphafold3_json {
  meta {
    author: "WILDS Team"
    email: "wilds@fredhutch.org"
    description: "Create a minimal AlphaFold 3 input JSON containing a short peptide for testing structure prediction"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        test_json: "AlphaFold 3 input JSON describing a single-chain protein job (Trp-cage miniprotein, 20 residues)"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "ubuntu:22.04"
  }

  command <<<
    set -eo pipefail

    # Trp-cage miniprotein (20 residues) - one of the smallest known folding proteins
    cat > test_alphafold3_input.json <<'JSON'
{
  "name": "test_trpcage",
  "modelSeeds": [1],
  "sequences": [
    {
      "protein": {
        "id": "A",
        "sequence": "NLYIQWLKDGGPSSGRPPPS"
      }
    }
  ],
  "dialect": "alphafold3",
  "version": 4
}
JSON
  >>>

  output {
    File test_json = "test_alphafold3_input.json"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_glimpse2_genetic_map {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads genetic map files for GLIMPSE2 imputation from the official GLIMPSE repository"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        genetic_map: "Genetic map file for the specified chromosome"
    }
  }

  parameter_meta {
    chromosome: "Chromosome to download genetic map for (e.g., chr22)"
    genome_build: "Genome build version (b37 or b38)"
    cpu_cores: "Number of CPU cores to use for downloading"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    String chromosome = "chr1"
    String genome_build = "b38"
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/awscli:2.27.49"
  }

  command <<<
    set -eo pipefail

    # Download genetic map from GLIMPSE repository
    # Note: GLIMPSE genetic maps use chromosome numbers without 'chr' prefix,
    # but 1000 Genomes GRCh38 data uses 'chr' prefix, so we need to convert
    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -sL -o "original.gmap.gz" \
      "https://raw.githubusercontent.com/odelaneau/GLIMPSE/master/maps/genetic_maps.~{genome_build}/~{chromosome}.~{genome_build}.gmap.gz"

    # Convert chromosome naming from "22" to "chr22" format to match GRCh38 convention
    # The genetic map has format: pos chr cM
    zcat original.gmap.gz | awk 'BEGIN{OFS="\t"} NR==1{print; next} {$2="chr"$2; print}' | gzip > "~{chromosome}.~{genome_build}.gmap.gz"

    rm original.gmap.gz

    echo "Downloaded and converted genetic map for ~{chromosome} (~{genome_build})"
    echo "First few lines:"
    zcat "~{chromosome}.~{genome_build}.gmap.gz" | head -5 || true
  >>>

  output {
    File genetic_map = "~{chromosome}.~{genome_build}.gmap.gz"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_glimpse2_reference_panel {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads and prepares a 1000 Genomes reference panel subset for GLIMPSE2 imputation. Downloads phased data for the specified chromosome and filters to a region."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        reference_vcf: "Reference panel VCF/BCF file for imputation",
        reference_vcf_index: "Index file for the reference panel",
        sites_vcf: "Sites-only VCF for genotype likelihood calculation",
        sites_vcf_index: "Index file for sites VCF"
    }
  }

  parameter_meta {
    chromosome: "Chromosome to download (e.g., chr1, chr22)"
    region: "Genomic region to extract (e.g., chr1:1-2000000). Must match the chromosome parameter."
    exclude_samples: "Comma-separated list of samples to exclude (useful for validation)"
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    String chromosome = "chr1"
    String region = "chr1:1-2000000"
    String exclude_samples = "NA12878"
    Int cpu_cores = 2
    Int memory_gb = 8
    String docker_image = "getwilds/bcftools:1.19"
  }

  command <<<
    set -eo pipefail

    # Create samples to exclude file
    echo "~{exclude_samples}" | tr ',' '\n' > exclude_samples.txt

    # Stream only the requested region from the remote 1000 Genomes high-coverage phased VCF
    # (uses the remote .tbi index) instead of downloading the multi-GB whole-chromosome file.
    # Files follow the naming pattern: CCDG_14151_B01_GRM_WGS_2020-08-05_chrN.filtered.shapeit2-duohmm-phased.vcf.gz
    # The remote server occasionally stalls or serves a corrupted range, so each attempt is
    # capped at 15 minutes for the WHOLE pipeline (not just the first command) and retried on
    # a fresh connection (3 attempts) rather than hanging.
    echo "Processing 1000 Genomes ~{chromosome} reference panel for region ~{region}..."
    export URL="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_~{chromosome}.filtered.shapeit2-duohmm-phased.vcf.gz"
    export REGION="~{region}"
    fetch_panel() {
      set -eo pipefail
      bcftools view -r "${REGION}" "${URL}" | \
        bcftools norm -m -any | \
        bcftools view -m 2 -M 2 -v snps -S ^exclude_samples.txt | \
        bcftools annotate -x ^INFO/AC,^INFO/AN,^FORMAT/GT -Ob -o reference_panel.bcf
    }
    export -f fetch_panel
    SUCCESS=false
    for ATTEMPT in 1 2 3; do
      echo "Attempt ${ATTEMPT} of 3..."
      if timeout 900 bash -c fetch_panel; then
        SUCCESS=true
        break
      fi
      echo "Attempt ${ATTEMPT} failed or timed out" >&2
      rm -f reference_panel.bcf
      sleep 10
    done
    if [ "$SUCCESS" != "true" ]; then
      echo "ERROR: could not retrieve the reference panel after 3 attempts" >&2
      exit 1
    fi

    bcftools index reference_panel.bcf

    # Create sites-only VCF for GL calculation
    bcftools view -G -Oz -o reference_panel.sites.vcf.gz reference_panel.bcf
    bcftools index -t reference_panel.sites.vcf.gz

    echo "Reference panel preparation complete"
    echo "Variants in panel: $(bcftools view -H reference_panel.bcf | wc -l)"
  >>>

  output {
    File reference_vcf = "reference_panel.bcf"
    File reference_vcf_index = "reference_panel.bcf.csi"
    File sites_vcf = "reference_panel.sites.vcf.gz"
    File sites_vcf_index = "reference_panel.sites.vcf.gz.tbi"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_glimpse2_truth_vcf {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads truth genotypes from 1000 Genomes for GLIMPSE2 validation sample."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        truth_vcf: "Truth VCF file with high-confidence genotypes for concordance evaluation",
        truth_vcf_index: "Index file for the truth VCF"
    }
  }

  parameter_meta {
    chromosome: "Chromosome to download (e.g., chr1, chr22)"
    region: "Genomic region to extract (e.g., chr1:1-2000000). Must match the chromosome parameter."
    sample_name: "Sample to extract as truth (must be in the high-coverage dataset)"
    cpu_cores: "Number of CPU cores to use"
    memory_gb: "Memory allocation in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    String chromosome = "chr1"
    String region = "chr1:1-2000000"
    String sample_name = "NA12878"
    Int cpu_cores = 2
    Int memory_gb = 4
    String docker_image = "getwilds/bcftools:1.19"
  }

  command <<<
    set -eo pipefail

    # Download 1000 Genomes high-coverage phased data for the specified chromosome
    # This is the same dataset used for reference panels, but we extract only our validation sample
    echo "Downloading 1000 Genomes high-coverage truth genotypes for ~{sample_name}..."

    # Hard 15 minute cap so a throttled remote server fails fast instead of hanging
    timeout 900 bcftools view \
      -r "~{region}" \
      -s "~{sample_name}" \
      --force-samples \
      -m 2 -M 2 -v snps \
      "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_~{chromosome}.filtered.shapeit2-duohmm-phased.vcf.gz" | \
    bcftools annotate -x INFO -Oz -o "~{sample_name}.truth.vcf.gz"

    bcftools index -t "~{sample_name}.truth.vcf.gz"

    echo "Truth VCF download complete"
    echo "Truth variants: $(bcftools view -H ~{sample_name}.truth.vcf.gz | wc -l)"
  >>>

  output {
    File truth_vcf = "~{sample_name}.truth.vcf.gz"
    File truth_vcf_index = "~{sample_name}.truth.vcf.gz.tbi"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task generate_sjl_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Generate synthetic SJL tile and border points data for testing the ww-sjl module and ww-jetlag pipeline"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
      tile_rds: "Synthetic tile RDS file with geographic point data",
      border_points_csv: "Synthetic border points CSV file with timezone sunrise/sunset averages"
    }
  }

  parameter_meta {
    year: "Year to embed in the synthetic data"
    cpu_cores: "Number of CPU cores to use"
    memory_gb: "Memory allocation in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int year = 2022
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/r-utils:0.1.0"
  }

  command <<<
    set -eo pipefail

    Rscript -e "
      # Synthetic tile: a small set of geographic points across two timezones
      tile <- data.frame(
        elevation   = c(100L, 200L, 150L, 90L, 180L),
        timezone    = c(-5, -5, -5, -8, -8),
        Longitude   = c(-77.50, -77.60, -77.55, -122.40, -122.45),
        Latitude    = c(37.50, 37.60, 37.55, 47.60, 47.65),
        year        = ~{year}L,
        source_tile = 'TEST_0001'
      )
      saveRDS(tile, 'test_tile.rds')

      # Synthetic border points: matching timezone/lat_rounded values
      # sunrise_avg_tz and sunset_avg_tz are in seconds from midnight
      border_points <- data.frame(
        year           = ~{year}L,
        Longitude      = c(-77.50, -77.60, -77.55, -122.40, -122.45),
        Latitude       = c(37.50, 37.60, 37.55, 47.60, 47.65),
        timezone       = c(-5, -5, -5, -8, -8),
        sunrise_avg_tz = c(24120, 24180, 24150, 27000, 27060),
        sunset_avg_tz  = c(72600, 72540, 72570, 72000, 71940),
        lat_rounded    = c(37.50, 37.60, 37.55, 47.60, 47.65)
      )
      write.csv(border_points, 'border_points.csv', row.names = FALSE)
    "
  >>>

  output {
    File tile_rds          = "test_tile.rds"
    File border_points_csv = "border_points.csv"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_glimpse2_test_gl_vcf {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads low-coverage sequencing data from 1000 Genomes and generates a VCF with genotype likelihoods for GLIMPSE2 imputation testing."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        gl_vcf: "VCF file with genotype likelihoods (GL field) for imputation",
        gl_vcf_index: "Index file for the GL VCF"
    }
  }

  parameter_meta {
    chromosome: "Chromosome to download (e.g., chr1, chr22). Note: Phase 3 data uses numeric chromosome names (1-22)."
    region: "Genomic region to extract (e.g., chr1:1-2000000). Must match the chromosome parameter."
    sample_name: "Sample to extract from 1000 Genomes (must be in low-coverage dataset)"
    cpu_cores: "Number of CPU cores to use"
    memory_gb: "Memory allocation in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    String chromosome = "chr1"
    String region = "chr1:1-2000000"
    String sample_name = "NA12878"
    Int cpu_cores = 2
    Int memory_gb = 4
    String docker_image = "getwilds/bcftools:1.19"
  }

  command <<<
    set -eo pipefail

    # Download 1000 Genomes Phase 3 low-coverage data for the specified chromosome
    # This data includes genotype likelihoods (GL field) from low-coverage sequencing
    # Note: Phase 3 files use numeric chromosome names (e.g., ALL.chr1.phase3...)
    echo "Downloading 1000 Genomes Phase 3 low-coverage data for ~{chromosome}..."

    # Extract region and sample, keeping GL field
    timeout 900 bcftools view \
      -r "~{region}" \
      -s "~{sample_name}" \
      --force-samples \
      "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.~{chromosome}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz" | \
    bcftools annotate -x ^INFO/AF,^FORMAT/GT,^FORMAT/GL -Oz -o "~{sample_name}.gl.vcf.gz"

    bcftools index -t "~{sample_name}.gl.vcf.gz"

    echo "GL VCF download complete"
    echo "Variants with GL: $(bcftools view -H ~{sample_name}.gl.vcf.gz | wc -l)"
  >>>

  output {
    File gl_vcf = "~{sample_name}.gl.vcf.gz"
    File gl_vcf_index = "~{sample_name}.gl.vcf.gz.tbi"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_jcast_test_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads example rMATS output files and Ensembl reference data for JCAST alternative splicing proteomics testing"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        rmats_output: "Tarball containing rMATS output files for JCAST testing",
        gtf_file: "Ensembl GTF annotation file (human chr15) required by JCAST",
        genome_fasta: "Ensembl genome FASTA file (human chr15) required by JCAST",
        uniprot_fasta: "Swiss-Prot human FASTA with isoforms (chr15 subset) for JCAST --uniprot, avoiding live UniProt API calls"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use for downloading"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/samtools:1.11"
  }

  command <<<
    set -eo pipefail

    # Base URL for JCAST test data
    # Pinned to the v0.4.0 tag so the test data cannot change under us
    BASE_URL="https://raw.githubusercontent.com/ed-lau/jcast/v0.4.0/tests/data"

    # Create directory for rMATS test data
    mkdir -p rmats_test_output

    echo "Downloading rMATS test data from JCAST repository..."

    # Download each splice type file that JCAST expects
    for splice_type in SE MXE RI A3SS A5SS; do
      echo "Downloading ${splice_type}.MATS.JC.txt..."
      wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "rmats_test_output/${splice_type}.MATS.JC.txt" \
        "${BASE_URL}/rmats/${splice_type}.MATS.JC.txt" || echo "Warning: ${splice_type}.MATS.JC.txt not found"
    done

    # List downloaded rMATS files
    echo "Downloaded rMATS test files:"
    ls -la rmats_test_output/

    # Create tarball of rMATS test data
    tar -czf rmats_test_output.tar.gz rmats_test_output

    # Download Ensembl GTF file (JCAST requires Ensembl format with transcript_type attribute)
    echo "Downloading Ensembl GTF annotation file..."
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "test_reference.gtf" \
      "${BASE_URL}/genome/Homo_sapiens.GRCh38.89.chromosome.15.gtf"

    # Download Ensembl genome FASTA file
    echo "Downloading Ensembl genome FASTA file..."
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "test_reference.fa.gz" \
      "${BASE_URL}/genome/Homo_sapiens.GRCh38.dna.chromosome.15.fa.gz"
    gunzip test_reference.fa.gz

    # Download UniProt FASTA (CC BY 4.0, UniProt Consortium) so JCAST does not call the UniProt API
    echo "Downloading UniProt FASTA..."
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "uniprot_chr15.fasta.gz" \
      "${BASE_URL}/uniprot/uniprot_sprot_human_isoforms_chr15_2026_04.fasta.gz"
    gunzip uniprot_chr15.fasta.gz

    echo "Test data preparation complete"
    ls -la
  >>>

  output {
    File rmats_output = "rmats_test_output.tar.gz"
    File gtf_file = "test_reference.gtf"
    File genome_fasta = "test_reference.fa"
    File uniprot_fasta = "uniprot_chr15.fasta"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task create_test_idp_fasta {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Create a minimal multi-sequence protein FASTA file with well-known intrinsically disordered protein regions for testing ensemble generation tools"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        test_fasta: "FASTA file containing four short intrinsically disordered protein sequences"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "ubuntu:22.04"
  }

  command <<<
    set -eo pipefail

    cat > test_idp_sequences.fasta <<'FASTA'
>p53_ntad|p53 N-terminal transactivation domain (residues 1-39)
MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQA
>ash1_idr|ASH1 intrinsically disordered region (residues 420-500)
TPTSPGSLVPSTAASFSDSQTSPNHSNSNANGSMNAAIGSDSNNQSSASGNTPTSTPLTPQQMNSMNSL
>nupr1|Nuclear protein 1 (full-length, 82 residues)
MSQDSILDYDLHQTAASHVQEEALDTFREKFSEYGLKNFSPSQFSESVFNQKNSSESVSSGAKDNEL
>p27_kd|p27Kip1 kinase inhibitory domain (residues 22-97)
RNLFGPVDHQLTDTQKIEPVRSPEENGASPYAQEISEMVATKQTAEIDKGATNQVTPQKKKPGLRRR
FASTA
  >>>

  output {
    File test_fasta = "test_idp_sequences.fasta"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_pao1_ref {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads the Pseudomonas aeruginosa PAO1 reference genome (FASTA, GTF, and GFF3) from NCBI RefSeq for bacterial RNA-seq test runs"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        fasta: "Pseudomonas aeruginosa PAO1 reference genome FASTA (NC_002516.2)",
        fasta_index: "Index file for the PAO1 reference FASTA",
        dict: "Dictionary file for the PAO1 reference FASTA",
        gtf: "NCBI RefSeq GTF annotation for PAO1 (bacterial layout: mostly CDS rows with only tRNA/rRNA exons)",
        gff3: "NCBI RefSeq GFF3 annotation for PAO1"
    }
  }

  parameter_meta {
    output_prefix: "Prefix used for output filenames"
    cpu_cores: "Number of CPU cores to use for downloading and processing"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    String output_prefix = "pao1"
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/samtools:1.11"
  }

  command <<<
    set -eo pipefail

    BASE_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/006/765/GCF_000006765.1_ASM676v1"

    # Note: --no-check-certificate is required because the getwilds/samtools:1.11
    # container's CA bundle is older than the intermediate CA that NCBI's FTP
    # endpoint presents, so strict TLS verification fails. This matches the
    # approach already used by download_jcast_test_data above for the same reason.

    # Download PAO1 reference FASTA from NCBI RefSeq
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "~{output_prefix}.fa.gz" "${BASE_URL}/GCF_000006765.1_ASM676v1_genomic.fna.gz"
    gunzip "~{output_prefix}.fa.gz"

    # Create FASTA index (.fai) and dictionary (.dict) alongside the FASTA
    samtools faidx "~{output_prefix}.fa"
    samtools dict "~{output_prefix}.fa" > "~{output_prefix}.dict"

    # Download PAO1 GTF annotation from NCBI RefSeq
    # Note: this GTF has the classic bacterial layout (~5573 CDS rows,
    # ~5697 gene rows, only ~106 exon rows for tRNAs/rRNAs) which is exactly
    # the case the ww-gffread normalize_gtf task is designed to handle.
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "~{output_prefix}.gtf.gz" "${BASE_URL}/GCF_000006765.1_ASM676v1_genomic.gtf.gz"
    gunzip "~{output_prefix}.gtf.gz"

    # Download PAO1 GFF3 annotation from NCBI RefSeq (same assembly, for
    # testing the ww-gffread gff3_to_gtf conversion task)
    wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -q --no-check-certificate -O "~{output_prefix}.gff3.gz" "${BASE_URL}/GCF_000006765.1_ASM676v1_genomic.gff.gz"
    gunzip "~{output_prefix}.gff3.gz"
  >>>

  output {
    File fasta = "~{output_prefix}.fa"
    File fasta_index = "~{output_prefix}.fa.fai"
    File dict = "~{output_prefix}.dict"
    File gtf = "~{output_prefix}.gtf"
    File gff3 = "~{output_prefix}.gff3"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_10x_h5_data {
  meta {
    author: "Emma Bishop"
    email: "ebishop@fredhutch.org"
    description: "Downloads a 10X example data H5 file (2500 rat cells)"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        h5_matrix: "Filtered feature-barcode matrix in HDF5 format"
    }
  }

  parameter_meta {
    sample_name: "Sample name used as the output filename prefix"
    cpu_cores: "Number of CPU cores to use for downloading"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    String sample_name = "2500_Wistar_Rat_PBMCs_Singleplex"
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/awscli:2.27.49"
  }

  command <<<
    set -eo pipefail

    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -L -o "~{sample_name}_filtered_feature_bc_matrix.h5" \
      "https://cf.10xgenomics.com/samples/cell-exp/9.0.0/2500_Wistar_Rat_PBMCs_Singleplex_3p_gem-x_Universal_2500_Wistar_Rat_PBMCs_Singleplex_3p_gem-x_Universal/2500_Wistar_Rat_PBMCs_Singleplex_3p_gem-x_Universal_2500_Wistar_Rat_PBMCs_Singleplex_3p_gem-x_Universal_count_sample_filtered_feature_bc_matrix.h5"
  >>>

  output {
    File h5_matrix = "~{sample_name}_filtered_feature_bc_matrix.h5"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_10x_raw_h5_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads a 10X example raw feature-barcode matrix H5 file (10k human PBMCs, v3 chemistry, Cell Ranger 3.0.0). The raw matrix includes all detected barcodes, making it suitable as input to ambient RNA removal tools like CellBender."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        raw_h5_matrix: "Raw feature-barcode matrix in HDF5 format (all detected barcodes, pre-filtering)"
    }
  }

  parameter_meta {
    sample_name: "Sample name used as the output filename prefix"
    cpu_cores: "Number of CPU cores to use for downloading"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    String sample_name = "pbmc_10k_v3"
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/awscli:2.27.49"
  }

  command <<<
    set -eo pipefail

    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -L -o "~{sample_name}_raw_feature_bc_matrix.h5" \
      "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/pbmc_10k_v3_raw_feature_bc_matrix.h5"
  >>>

  output {
    File raw_h5_matrix = "~{sample_name}_raw_feature_bc_matrix.h5"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task generate_test_geodata {
  meta {
    author: "WILDS Team"
    email: "wilds@fredhutch.org"
    description: "Generates synthetic patient coordinates and small TIF rasters for testing geospatial workflows"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        patient_csv: "Synthetic patient coordinates CSV (patientID, longitude, latitude)",
        test_rasters: "Array of synthetic daily TIF raster files, named test_raster_YYYY-MM-DD.tif"
    }
  }

  parameter_meta {
    n_patients: "Number of synthetic patients to generate"
    n_rasters: "Number of synthetic rasters to generate"
    cpu_cores: "CPU cores"
    memory_gb: "Memory in GB"
    docker_image: "Docker image (needs terra)"
  }

  input {
    Int n_patients = 10
    Int n_rasters = 2
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/r-spatial:0.1.0"
  }

  command <<<
    set -eo pipefail

    cat > generate_geodata.R << 'EOF'
    library(terra)
    args <- commandArgs(trailingOnly = TRUE)
    n_p <- as.numeric(args[1])
    n_r <- as.numeric(args[2])

    # 1. Generate Patients
    set.seed(42)
    patients <- data.frame(
      patientID = paste0("P", 1:n_p),
      longitude = runif(n_p, -122.5, -122.0),
      latitude = runif(n_p, 47.0, 47.5)
    )
    write.csv(patients, "test_patients.csv", row.names = FALSE)

    # 2. Generate daily rasters (named by date, starting 2020-01-01)
    for (i in 1:n_r) {
      r <- rast(nrows=100, ncols=100, xmin=-122.5, xmax=-122.0, ymin=47.0, ymax=47.5)
      values(r) <- runif(10000, 0, 10)
      writeRaster(r, paste0("test_raster_", as.Date("2020-01-01") + i - 1, ".tif"), overwrite=TRUE)
    }
    EOF

    Rscript generate_geodata.R ~{n_patients} ~{n_rasters}
  >>>

  output {
    File patient_csv = "test_patients.csv"
    Array[File] test_rasters = glob("*.tif")
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task generate_multisusie_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Generates synthetic multi-ancestry GWAS summary statistics and LD matrices (3 populations) with two causal variants for testing MultiSuSiE. The outcome is scaled to variance 1 in every population, so var_y is 1.0 for all populations."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        population_names: "Names of the three simulated populations (POP1, POP2, POP3)",
        sumstats: "Per-population summary statistics files (SNP, A1, A2, BETA, SE), one per population",
        ld_matrices: "Per-population LD correlation matrices (tab-delimited, no header), one per population"
    }
  }

  parameter_meta {
    n_samples: "Number of simulated individuals per population (also the GWAS sample size)"
    n_variants: "Number of simulated variants (must be at least 31 to include both causal variants)"
    seed: "Random seed for reproducibility"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task (needs numpy and scipy)"
  }

  input {
    Int n_samples = 500
    Int n_variants = 50
    Int seed = 42
    Int cpu_cores = 1
    Int memory_gb = 4
    String docker_image = "getwilds/multisusie:1.0"
  }

  command <<<
    set -eo pipefail

    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -so generate_multisusie_data.py \
      "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-multisusie-module/modules/ww-multisusie/generate_multisusie_data.py"

    python generate_multisusie_data.py \
      --n-samples ~{n_samples} \
      --n-variants ~{n_variants} \
      --seed ~{seed}
  >>>

  output {
    Array[String] population_names = ["POP1", "POP2", "POP3"]
    Array[File] sumstats = ["POP1.sumstats.tsv", "POP2.sumstats.tsv", "POP3.sumstats.tsv"]
    Array[File] ld_matrices = ["POP1.ld.tsv", "POP2.ld.tsv", "POP3.ld.tsv"]
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_gwaslab_test_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads a small example GWAS summary statistics file from the GWASLab repository for testing GWAS summary statistics QC and visualization"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        sumstats: "Small (64 row) GWAS summary statistics TSV with intentionally messy records (duplicates, multiallelic variants, malformed IDs) for exercising QC, genome build GRCh37/hg19"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use for downloading"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/samtools:1.11"
  }

  command <<<
    set -eo pipefail

    # Pinned to a specific GWASLab commit so the test data cannot change under us
    BASE_URL="https://raw.githubusercontent.com/Cloufield/gwaslab/8657d6880508023ad7906cbd0888daa0ea76f234/examples/0_sample_data/toy_data"

    echo "Downloading GWASLab example summary statistics..."
    timeout 300 wget --tries=3 --waitretry=5 --timeout=30 --retry-connrefused -nv --no-check-certificate \
      -O "gwaslab_dirty_sumstats.tsv" "${BASE_URL}/dirty_sumstats.tsv"

    # Fail early if the download is empty
    test -s gwaslab_dirty_sumstats.tsv

    echo "Test data preparation complete"
    ls -la gwaslab_dirty_sumstats.tsv
  >>>

  output {
    File sumstats = "gwaslab_dirty_sumstats.tsv"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task convert_sumstats_to_gwaslab {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Converts simple summary statistics tables (SNP, A1, A2, BETA, and SE or P) into the GWASLab-style table expected by ww-gwaslab and ww-gwas-meta (SNPID, rsID, CHR, POS, EA, NEA, BETA, SE, P). Chromosome and position come from a PLINK bim file if provided, otherwise synthetic positions are assigned in file order. The conversion script (convert_sumstats_to_gwaslab.py) lives in modules/ww-testdata/ and is downloaded by the task at runtime."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        gwaslab_sumstats: "Per-input tab-delimited summary statistics with columns SNPID, rsID, CHR, POS, EA, NEA, BETA, SE, P, in the same order as the inputs"
    }
  }

  parameter_meta {
    sumstats: "Summary statistics files with columns SNP, A1, A2, BETA, and at least one of SE or P"
    bim_file: "Optional PLINK bim file giving CHR and POS by SNP ID; variants not in the bim file are dropped. If unset, CHR is 1 and POS is 1000 times the row number, so rows keep their input order after sorting by position"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task (needs curl, pandas, and scipy)"
  }

  input {
    Array[File] sumstats
    File? bim_file
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/gwaslab:4.2.1"
  }

  command <<<
    set -eo pipefail

    curl --fail --retry 3 --retry-delay 5 --connect-timeout 15 --max-time 600 --retry-all-errors -so convert_sumstats_to_gwaslab.py \
      "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwas-meta-pipeline/modules/ww-testdata/convert_sumstats_to_gwaslab.py"

    python convert_sumstats_to_gwaslab.py \
      ~{if defined(bim_file) then "--bim " + bim_file else ""} \
      --sumstats ~{sep=" " sumstats}
  >>>

  output {
    Array[File] gwaslab_sumstats = read_lines("gwaslab_input_manifest.txt")
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task simulate_gwas_from_pgen {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Simulates per-population GWAS summary statistics from the genotypes of a PLINK 2 fileset. A few evenly spaced common variants are given the same effect on a quantitative phenotype, the samples are split into populations, and PLINK 2 runs a linear regression in each, so the statistics are consistent with the LD of the genotypes. Useful for testing LD-based steps such as clumping and fine-mapping, where variant IDs and LD must match a reference panel. The simulation script (simulate_gwas_from_pgen.sh) lives in modules/ww-testdata/ and is downloaded by the task at runtime."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        sumstats: "Per-population summary statistics (SNPID, rsID, CHR, POS, EA, NEA, BETA, SE, P), one per population, where SNPID and rsID are the pvar variant ID",
        min_sample_size: "Number of samples in the smallest population (populations differ by at most one sample), for use as the GWAS sample size"
    }
  }

  parameter_meta {
    pgen: "PLINK 2 binary genotype file"
    pvar: "PLINK 2 variant information file"
    psam: "PLINK 2 sample information file"
    n_populations: "Number of populations to create by splitting the samples (named POP1, POP2, ...)"
    n_signals: "Number of evenly spaced common variants (minor allele frequency of at least 0.2) given a real effect"
    effect_size: "Effect of each copy of the counted allele at a signal variant on the phenotype before standardization"
    seed: "Random seed for reproducibility"
    cpu_cores: "Number of CPU cores allocated for the task"
    memory_gb: "Memory allocated for the task in GB"
    docker_image: "Docker image to use for this task (needs PLINK 2, bash, awk, and wget)"
  }

  input {
    File pgen
    File pvar
    File psam
    Int n_populations = 2
    Int n_signals = 3
    Float effect_size = 0.3
    Int seed = 42
    Int cpu_cores = 2
    Int memory_gb = 8
    String docker_image = "getwilds/plink:2.0.0-b.1.6"
  }

  command <<<
    set -eo pipefail

    wget --tries=3 --waitretry=5 --timeout=60 --retry-connrefused -q -O simulate_gwas_from_pgen.sh \
      "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/add-gwas-meta-pipeline/modules/ww-testdata/simulate_gwas_from_pgen.sh"

    # Stage the three files under one prefix so PLINK 2 can find them
    mkdir -p input
    ln -s "~{pgen}" input/data.pgen
    ln -s "~{pvar}" input/data.pvar
    ln -s "~{psam}" input/data.psam

    bash simulate_gwas_from_pgen.sh input/data ~{n_populations} ~{n_signals} ~{effect_size} ~{seed} ~{cpu_cores} ~{memory_gb * 1000}
  >>>

  output {
    Array[File] sumstats = read_lines("sumstats_manifest.txt")
    Int min_sample_size = read_int("min_sample_size.txt")
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task generate_metal_gwas_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Generate small synthetic GWAS summary statistics files (one per study) for testing the ww-metal module"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
      gwas_files: "Array of tab-delimited summary statistics files (columns: MarkerName, Allele1, Allele2, Freq1, Beta, SE, P, N), one per synthetic study"
    }
  }

  parameter_meta {
    num_studies: "Number of synthetic studies (files) to generate"
    num_markers: "Number of markers per study"
    cpu_cores: "Number of CPU cores to use"
    memory_gb: "Memory allocation in GB"
    docker_image: "Docker image to use for this task"
  }

  input {
    Int num_studies = 3
    Int num_markers = 500
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/python-utils:0.1.0"
  }

  command <<<
    set -eo pipefail

    cat > generate_gwas.py << 'EOF'
    import math
    import random
    import sys

    num_studies = int(sys.argv[1])
    num_markers = int(sys.argv[2])

    # Every study shares the same markers; every 25th marker carries a true effect
    # of 0.3 and all others are null. Noise is seeded per study so output is reproducible.
    for study in range(1, num_studies + 1):
        rng = random.Random(study)
        samples = 2000 + 500 * study
        with open("study_" + str(study) + ".txt", "w") as out:
            out.write("MarkerName\tAllele1\tAllele2\tFreq1\tBeta\tSE\tP\tN\n")
            for i in range(1, num_markers + 1):
                if i % 25 == 0:
                    true_beta = 0.3
                else:
                    true_beta = 0.0
                freq = 0.1 + 0.8 * rng.random()
                se = 1.0 / math.sqrt(samples * 2 * freq * (1 - freq))
                beta = true_beta + se * rng.gauss(0, 1)
                z = beta / se
                p_value = math.erfc(abs(z) / math.sqrt(2))
                out.write(
                    "chr1:" + str(i * 1000) + "\tA\tG\t"
                    + format(freq, ".4f") + "\t"
                    + format(beta, ".5f") + "\t"
                    + format(se, ".5f") + "\t"
                    + format(p_value, ".4g") + "\t"
                    + str(samples) + "\n"
                )
    EOF

    python3 generate_gwas.py ~{num_studies} ~{num_markers}
  >>>

  output {
    Array[File] gwas_files = glob("study_*.txt")
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

task download_prscsx_data {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Downloads PRS-CSx test data: the upstream chromosome 22 example GWAS summary statistics and bim file, plus 1000 Genomes EUR and EAS LD reference panels trimmed to chromosome 22. WARNING: the full reference tarballs (about 4.5 GB each) are streamed through the task to extract chromosome 22, so expect roughly 9 GB of download traffic."
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-testdata/ww-testdata.wdl"
    outputs: {
        eur_sumstats: "Example EUR GWAS summary statistics (chromosome 22, 1000 SNPs)",
        eas_sumstats: "Example EAS GWAS summary statistics (chromosome 22, 1000 SNPs)",
        bim_file: "Example target dataset PLINK bim file (chromosome 22, 1000 SNPs)",
        eur_ref_tarball: "EUR 1000 Genomes LD reference panel tarball containing only chromosome 22",
        eas_ref_tarball: "EAS 1000 Genomes LD reference panel tarball containing only chromosome 22",
        snpinfo_file: "1000 Genomes PRS-CSx SNP information file filtered to chromosome 22"
    }
  }

  parameter_meta {
    cpu_cores: "Number of CPU cores to use for downloading"
    memory_gb: "Memory allocation in GB for the task"
    docker_image: "Docker image to use for this task (needs wget, tar, awk)"
  }

  input {
    Int cpu_cores = 1
    Int memory_gb = 2
    String docker_image = "getwilds/bcftools:1.19"
  }

  command <<<
    set -eo pipefail

    # Example summary statistics and bim file from the PRS-CSx repository
    # Pinned to a commit so the test data cannot change under us
    UPSTREAM_URL="https://raw.githubusercontent.com/getian107/PRScsx/bdf5f30e5e5e9aa9f357ec31b4d0eca7d155e9a8/test_data"
    for f in EUR_sumstats.txt EAS_sumstats.txt test.bim; do
      wget --tries=5 --waitretry=10 --retry-connrefused -q -O "${f}" "${UPSTREAM_URL}/${f}"
    done

    # 1000 Genomes LD reference panels from the PRS-CSx authors' alternative download site
    REF_URL="https://personal.broadinstitute.org/hhuang//public//PRS-CSx/Reference/1KG"

    # SNP information file (about 100 MB), keeping only the header and chromosome 22
    wget --tries=5 --waitretry=10 --retry-connrefused -q -O - "${REF_URL}/snpinfo_mult_1kg_hm3" \
      | awk 'NR == 1 || $1 == 22' > snpinfo_mult_1kg_hm3.chr22

    # Each panel is a single tarball of about 4.5 GB, and gzip cannot be seeked, so the tarball is
    # streamed and only the chromosome 22 block file is extracted (nothing large is written to disk)
    for pop in eur eas; do
      mkdir -p "extract_${pop}"
      attempt=1
      until wget -q -O - "${REF_URL}/ldblk_1kg_${pop}.tar.gz" \
          | tar -xzf - -C "extract_${pop}" --wildcards "*ldblk_1kg_chr22.hdf5"; do
        if [ "${attempt}" -ge 3 ]; then
          echo "Failed to stream ldblk_1kg_${pop}.tar.gz after ${attempt} attempts" >&2
          exit 1
        fi
        attempt=$((attempt + 1))
        rm -rf "extract_${pop}"
        mkdir -p "extract_${pop}"
        sleep 10
      done
      ls -la "extract_${pop}/ldblk_1kg_${pop}/"
      tar -czf "ldblk_1kg_${pop}.chr22.tar.gz" -C "extract_${pop}" "ldblk_1kg_${pop}"
      rm -rf "extract_${pop}"
    done

    echo "PRS-CSx test data preparation complete"
    ls -la
  >>>

  output {
    File eur_sumstats = "EUR_sumstats.txt"
    File eas_sumstats = "EAS_sumstats.txt"
    File bim_file = "test.bim"
    File eur_ref_tarball = "ldblk_1kg_eur.chr22.tar.gz"
    File eas_ref_tarball = "ldblk_1kg_eas.chr22.tar.gz"
    File snpinfo_file = "snpinfo_mult_1kg_hm3.chr22"
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}
