version 1.0

import "./ww-testdata.wdl" as ww_testdata

workflow testdata_example {
  # Pull down reference genome and index files for chr1
  call ww_testdata.download_ref_data { input:
      chromo = "chr1",
      version = "hg38",
      region = "1-10000000"
  }

  # download_ref_data only populates gff3 for hg38, which this testrun always uses
  File resolved_ref_gff3 = select_first([download_ref_data.gff3])

  call ww_testdata.download_fastq_data { }

  call ww_testdata.interleave_fastq { input:
    r1_fq = download_fastq_data.r1_fastq,
    r2_fq = download_fastq_data.r2_fastq
  }

  call ww_testdata.download_cram_data { input:
    ref_fasta = download_ref_data.fasta
  }

  call ww_testdata.download_bam_data { }

  call ww_testdata.inject_synthetic_umis { input:
    input_bam = download_bam_data.bam,
    input_bai = download_bam_data.bai,
    sample_name = "umi_demo"
  }

  call ww_testdata.download_ichor_data { }

  call ww_testdata.download_dbsnp_vcf { input:
    region = "NC_000001.11:1-10000000",
    filter_name = "chr1"
  }

  call ww_testdata.download_known_indels_vcf { input:
    region = "chr1:1-10000000",
    filter_name = "chr1"
  }

  call ww_testdata.download_gnomad_vcf { input:
    region = "chr1:1-10000000",
    filter_name = "chr1"
  }

  call ww_testdata.download_annotsv_vcf { }

  call ww_testdata.generate_pasilla_counts { }

  call ww_testdata.download_test_transcriptome { }

  call ww_testdata.create_clean_amplicon_reference { input:
    input_fasta = download_ref_data.fasta,
    region = "chr1:5000000-5001000",
    output_name = "chr1_test_amplicon",
    replace_n_with = "A"
  }

  call ww_testdata.create_gdc_manifest { }

  call ww_testdata.download_shapemapper_data { }

  call ww_testdata.download_test_cellranger_ref { }

  call ww_testdata.create_diamond_data { }

  call ww_testdata.create_pairtree_vcfs { }

  call ww_testdata.create_test_protein_fasta { }

  call ww_testdata.create_test_alphafold3_json { }

  call ww_testdata.download_glimpse2_genetic_map { }

  call ww_testdata.download_glimpse2_reference_panel { }

  call ww_testdata.download_glimpse2_test_gl_vcf { }

  call ww_testdata.download_glimpse2_truth_vcf { }

  call ww_testdata.generate_sjl_data { }

  call ww_testdata.generate_metal_gwas_data { }

  call ww_testdata.download_jcast_test_data { }

  call ww_testdata.download_pao1_ref { }

  call ww_testdata.download_gwaslab_test_data { }

  # Exercise the spike-in-style merged reference builder using two existing fragments.
  call ww_testdata.merge_fastas_with_prefix { input:
    first_fasta = download_ref_data.fasta,
    second_fasta = download_pao1_ref.fasta,
    second_prefix = "spikein_",
    output_name = "merged_demo"
  }

  # Exercise the human rRNA precursor download.
  call ww_testdata.download_rrna_reference { }

  call ww_testdata.download_10x_h5_data { }

  call ww_testdata.generate_multisusie_data { }

  # Download PRS-CSx example data (streams ~9 GB of LD panels to extract chr22)
  call ww_testdata.download_prscsx_data { }

  call ww_testdata.convert_sumstats_to_gwaslab { input:
      sumstats = [download_prscsx_data.eur_sumstats, download_prscsx_data.eas_sumstats],
      bim_file = download_prscsx_data.bim_file
  }

  call validate_outputs { input:
    ref_fasta = download_ref_data.fasta,
    ref_fasta_index = download_ref_data.fasta_index,
    ref_dict = download_ref_data.dict,
    ref_gtf = download_ref_data.gtf,
    ref_gff3 = resolved_ref_gff3,
    ref_bed = download_ref_data.bed,
    r1_fastq = download_fastq_data.r1_fastq,
    r2_fastq = download_fastq_data.r2_fastq,
    inter_fastq = interleave_fastq.inter_fastq,
    cram = download_cram_data.cram,
    crai = download_cram_data.crai,
    bam = download_bam_data.bam,
    bai = download_bam_data.bai,
    umi_bam = inject_synthetic_umis.umi_bam,
    umi_bai = inject_synthetic_umis.umi_bai,
    ichor_gc_wig = download_ichor_data.wig_gc,
    ichor_map_wig = download_ichor_data.wig_map,
    ichor_centromeres = download_ichor_data.centromeres,
    ichor_panel_of_norm_rds = download_ichor_data.panel_of_norm_rds,
    dbsnp_vcf = download_dbsnp_vcf.dbsnp_vcf,
    dbsnp_vcf_index = download_dbsnp_vcf.dbsnp_vcf_index,
    known_indels_vcf = download_known_indels_vcf.known_indels_vcf,
    known_indels_vcf_index = download_known_indels_vcf.known_indels_vcf_index,
    gnomad_vcf = download_gnomad_vcf.gnomad_vcf,
    gnomad_vcf_index = download_gnomad_vcf.gnomad_vcf_index,
    annotsv_test_vcf = download_annotsv_vcf.test_vcf,
    pasilla_counts = generate_pasilla_counts.individual_count_files,
    pasilla_gene_info = generate_pasilla_counts.gene_info,
    transcriptome_fasta = download_test_transcriptome.transcriptome_fasta,
    clean_amplicon_fasta = create_clean_amplicon_reference.clean_fasta,
    clean_amplicon_fasta_index = create_clean_amplicon_reference.clean_fasta_index,
    clean_amplicon_dict = create_clean_amplicon_reference.clean_dict,
    gdc_manifest = create_gdc_manifest.manifest,
    shapemapper_target_fa = download_shapemapper_data.target_fa,
    shapemapper_modified_r1 = download_shapemapper_data.modified_r1,
    shapemapper_modified_r2 = download_shapemapper_data.modified_r2,
    shapemapper_untreated_r1 = download_shapemapper_data.untreated_r1,
    shapemapper_untreated_r2 = download_shapemapper_data.untreated_r2,
    cellranger_ref_tar = download_test_cellranger_ref.ref_tar,
    diamond_reference = create_diamond_data.reference,
    diamond_query = create_diamond_data.query,
    pairtree_sampleA_vcf = create_pairtree_vcfs.sampleA_vcf,
    pairtree_sampleB_vcf = create_pairtree_vcfs.sampleB_vcf,
    test_protein_fasta = create_test_protein_fasta.test_fasta,
    test_alphafold3_json = create_test_alphafold3_json.test_json,
    glimpse2_genetic_map = download_glimpse2_genetic_map.genetic_map,
    glimpse2_reference_vcf = download_glimpse2_reference_panel.reference_vcf,
    glimpse2_reference_vcf_index = download_glimpse2_reference_panel.reference_vcf_index,
    glimpse2_sites_vcf = download_glimpse2_reference_panel.sites_vcf,
    glimpse2_sites_vcf_index = download_glimpse2_reference_panel.sites_vcf_index,
    glimpse2_gl_vcf = download_glimpse2_test_gl_vcf.gl_vcf,
    glimpse2_gl_vcf_index = download_glimpse2_test_gl_vcf.gl_vcf_index,
    glimpse2_truth_vcf = download_glimpse2_truth_vcf.truth_vcf,
    glimpse2_truth_vcf_index = download_glimpse2_truth_vcf.truth_vcf_index,
    sjl_tile_rds = generate_sjl_data.tile_rds,
    sjl_border_points_csv = generate_sjl_data.border_points_csv,
    metal_gwas_files = generate_metal_gwas_data.gwas_files,
    jcast_rmats_output = download_jcast_test_data.rmats_output,
    jcast_gtf_file = download_jcast_test_data.gtf_file,
    jcast_genome_fasta = download_jcast_test_data.genome_fasta,
    pao1_fasta = download_pao1_ref.fasta,
    pao1_fasta_index = download_pao1_ref.fasta_index,
    pao1_dict = download_pao1_ref.dict,
    pao1_gtf = download_pao1_ref.gtf,
    pao1_gff3 = download_pao1_ref.gff3,
    gwaslab_sumstats = download_gwaslab_test_data.sumstats,
    merged_demo_fasta = merge_fastas_with_prefix.merged_fasta,
    merged_demo_fasta_index = merge_fastas_with_prefix.merged_fasta_index,
    rrna_fasta = download_rrna_reference.fasta,
    h5_matrix = download_10x_h5_data.h5_matrix,
    multisusie_sumstats = generate_multisusie_data.sumstats,
    multisusie_ld_matrices = generate_multisusie_data.ld_matrices,
    prscsx_eur_sumstats = download_prscsx_data.eur_sumstats,
    prscsx_eas_sumstats = download_prscsx_data.eas_sumstats,
    prscsx_bim_file = download_prscsx_data.bim_file,
    prscsx_eur_ref_tarball = download_prscsx_data.eur_ref_tarball,
    prscsx_eas_ref_tarball = download_prscsx_data.eas_ref_tarball,
    prscsx_snpinfo_file = download_prscsx_data.snpinfo_file
  }

  output {
    # Outputs from the reference data download
    File ref_fasta = download_ref_data.fasta
    File ref_fasta_index = download_ref_data.fasta_index
    File ref_dict = download_ref_data.dict
    File ref_gtf = download_ref_data.gtf
    File ref_gff3 = resolved_ref_gff3
    File ref_bed = download_ref_data.bed
    # Outputs from the fastq, cram, and bam data downloads
    File r1_fastq = download_fastq_data.r1_fastq
    File r2_fastq = download_fastq_data.r2_fastq
    File cram = download_cram_data.cram
    File crai = download_cram_data.crai
    File bam = download_bam_data.bam
    File bai = download_bam_data.bai
    # Outputs from synthetic UMI injection on the BAM
    File umi_bam = inject_synthetic_umis.umi_bam
    File umi_bai = inject_synthetic_umis.umi_bai
    # Outputs from the ichorCNA data download
    File ichor_gc_wig = download_ichor_data.wig_gc
    File ichor_map_wig = download_ichor_data.wig_map
    File ichor_centromeres = download_ichor_data.centromeres
    File ichor_panel_of_norm_rds = download_ichor_data.panel_of_norm_rds
    # Outputs from VCF downloads
    File dbsnp_vcf = download_dbsnp_vcf.dbsnp_vcf
    File dbsnp_vcf_index = download_dbsnp_vcf.dbsnp_vcf_index
    File known_indels_vcf = download_known_indels_vcf.known_indels_vcf
    File known_indels_vcf_index = download_known_indels_vcf.known_indels_vcf_index
    File gnomad_vcf = download_gnomad_vcf.gnomad_vcf
    File gnomad_vcf_index = download_gnomad_vcf.gnomad_vcf_index
    File annotsv_test_vcf = download_annotsv_vcf.test_vcf
    # Outputs from Pasilla DESeq2 count generation
    Array[File] pasilla_counts = generate_pasilla_counts.individual_count_files
    Array[String] pasilla_sample_names = generate_pasilla_counts.sample_names
    Array[String] pasilla_sample_conditions = generate_pasilla_counts.sample_conditions
    File pasilla_gene_info = generate_pasilla_counts.gene_info
    # Output from test transcriptome download
    File transcriptome_fasta = download_test_transcriptome.transcriptome_fasta
    # Outputs from clean amplicon reference creation
    File clean_amplicon_fasta = create_clean_amplicon_reference.clean_fasta
    File clean_amplicon_fasta_index = create_clean_amplicon_reference.clean_fasta_index
    File clean_amplicon_dict = create_clean_amplicon_reference.clean_dict
    # Output from GDC manifest creation
    File gdc_manifest = create_gdc_manifest.manifest
    # Outputs from ShapeMapper data download
    File shapemapper_target_fa = download_shapemapper_data.target_fa
    File shapemapper_modified_r1 = download_shapemapper_data.modified_r1
    File shapemapper_modified_r2 = download_shapemapper_data.modified_r2
    File shapemapper_untreated_r1 = download_shapemapper_data.untreated_r1
    File shapemapper_untreated_r2 = download_shapemapper_data.untreated_r2
    # Output from CellRanger reference download
    File cellranger_ref_tar = download_test_cellranger_ref.ref_tar
    # Outputs from DIAMOND data download
    File diamond_reference = create_diamond_data.reference
    File diamond_query = create_diamond_data.query
    # Outputs from Pairtree synthetic data creation
    File pairtree_sampleA_vcf = create_pairtree_vcfs.sampleA_vcf
    File pairtree_sampleB_vcf = create_pairtree_vcfs.sampleB_vcf
    # Output from test protein FASTA creation
    File test_protein_fasta = create_test_protein_fasta.test_fasta
    # Output from AlphaFold 3 test input JSON creation
    File test_alphafold3_json = create_test_alphafold3_json.test_json
    # Outputs from GLIMPSE2 test data downloads
    File glimpse2_genetic_map = download_glimpse2_genetic_map.genetic_map
    File glimpse2_reference_vcf = download_glimpse2_reference_panel.reference_vcf
    File glimpse2_reference_vcf_index = download_glimpse2_reference_panel.reference_vcf_index
    File glimpse2_sites_vcf = download_glimpse2_reference_panel.sites_vcf
    File glimpse2_sites_vcf_index = download_glimpse2_reference_panel.sites_vcf_index
    File glimpse2_gl_vcf = download_glimpse2_test_gl_vcf.gl_vcf
    File glimpse2_gl_vcf_index = download_glimpse2_test_gl_vcf.gl_vcf_index
    File glimpse2_truth_vcf = download_glimpse2_truth_vcf.truth_vcf
    File glimpse2_truth_vcf_index = download_glimpse2_truth_vcf.truth_vcf_index
    # Outputs from SJL synthetic data generation
    File sjl_tile_rds = generate_sjl_data.tile_rds
    File sjl_border_points_csv = generate_sjl_data.border_points_csv
    # Output from METAL synthetic GWAS data generation
    Array[File] metal_gwas_files = generate_metal_gwas_data.gwas_files
    # Output from JCAST test data download
    File jcast_rmats_output = download_jcast_test_data.rmats_output
    File jcast_gtf_file = download_jcast_test_data.gtf_file
    File jcast_genome_fasta = download_jcast_test_data.genome_fasta
    # Outputs from PAO1 reference download
    File pao1_fasta = download_pao1_ref.fasta
    File pao1_fasta_index = download_pao1_ref.fasta_index
    File pao1_dict = download_pao1_ref.dict
    File pao1_gtf = download_pao1_ref.gtf
    File pao1_gff3 = download_pao1_ref.gff3
    # Output from GWASLab test data download
    File gwaslab_sumstats = download_gwaslab_test_data.sumstats
    # Outputs from merged-FASTA + rRNA reference helpers
    File merged_demo_fasta = merge_fastas_with_prefix.merged_fasta
    File merged_demo_fasta_index = merge_fastas_with_prefix.merged_fasta_index
    File rrna_fasta = download_rrna_reference.fasta
    # Output from 10X H5 data download
    File tenx_h5_matrix = download_10x_h5_data.h5_matrix
    # Outputs from MultiSuSiE synthetic data generation
    Array[String] multisusie_population_names = generate_multisusie_data.population_names
    Array[File] multisusie_sumstats = generate_multisusie_data.sumstats
    Array[File] multisusie_ld_matrices = generate_multisusie_data.ld_matrices
    # Outputs from PRS-CSx test data download
    File prscsx_eur_sumstats = download_prscsx_data.eur_sumstats
    File prscsx_eas_sumstats = download_prscsx_data.eas_sumstats
    File prscsx_bim_file = download_prscsx_data.bim_file
    File prscsx_eur_ref_tarball = download_prscsx_data.eur_ref_tarball
    File prscsx_eas_ref_tarball = download_prscsx_data.eas_ref_tarball
    File prscsx_snpinfo_file = download_prscsx_data.snpinfo_file
    Array[File] gwaslab_converted_sumstats = convert_sumstats_to_gwaslab.gwaslab_sumstats
    # Validation report summarizing all outputs
    File validation_report = validate_outputs.report
  }
}

task validate_outputs {
  meta {
    description: "Validates downloaded test data files to ensure they exist and are non-empty"
    outputs: {
        report: "Validation summary reporting file checks and basic statistics"
    }
  }

  parameter_meta {
    ref_fasta: "Reference genome FASTA file to validate"
    ref_fasta_index: "Reference FASTA index file to validate"
    ref_dict: "Reference FASTA dictionary file to validate"
    ref_gtf: "GTF annotation file to validate"
    ref_gff3: "GFF3 annotation file to validate"
    ref_bed: "BED file to validate"
    r1_fastq: "R1 FASTQ file to validate"
    r2_fastq: "R2 FASTQ file to validate"
    inter_fastq: "Interleaved FASTQ to validate"
    cram: "CRAM file to validate"
    crai: "CRAM index file to validate"
    bam: "BAM file to validate"
    bai: "BAM index file to validate"
    umi_bam: "UMI-tagged BAM file (output of inject_synthetic_umis) to validate"
    umi_bai: "UMI-tagged BAM index file to validate"
    ichor_gc_wig: "ichorCNA GC content file to validate"
    ichor_map_wig: "ichorCNA mapping quality file to validate"
    ichor_centromeres: "ichorCNA centromere locations file to validate"
    ichor_panel_of_norm_rds: "ichorCNA panel of normals file to validate"
    dbsnp_vcf: "dbSNP VCF to validate"
    dbsnp_vcf_index: "dbSNP VCF index to validate"
    known_indels_vcf: "Known indels VCF to validate"
    known_indels_vcf_index: "Known indels VCF index to validate"
    gnomad_vcf: "gnomad VCF to validate"
    gnomad_vcf_index: "gnomad VCF index to validate"
    annotsv_test_vcf: "AnnotSV test VCF file to validate"
    pasilla_counts: "Array of individual count files for each sample from Pasilla dataset to validate"
    pasilla_gene_info: "Pasilla gene annotation information to validate"
    transcriptome_fasta: "Test transcriptome FASTA file to validate"
    clean_amplicon_fasta: "Clean amplicon reference FASTA file to validate"
    clean_amplicon_fasta_index: "Clean amplicon reference FASTA index file to validate"
    clean_amplicon_dict: "Clean amplicon reference dictionary file to validate"
    gdc_manifest: "GDC manifest file to validate"
    shapemapper_target_fa: "ShapeMapper target RNA FASTA file to validate"
    shapemapper_modified_r1: "ShapeMapper modified R1 FASTQ file to validate"
    shapemapper_modified_r2: "ShapeMapper modified R2 FASTQ file to validate"
    shapemapper_untreated_r1: "ShapeMapper untreated R1 FASTQ file to validate"
    shapemapper_untreated_r2: "ShapeMapper untreated R2 FASTQ file to validate"
    cellranger_ref_tar: "CellRanger reference tar.gz file to validate"
    diamond_reference: "DIAMOND E. coli reference proteome FASTA file to validate"
    diamond_query: "DIAMOND E. coli query subset FASTA file to validate"
    pairtree_sampleA_vcf: "Pairtree synthetic daughter-line-A VCF to validate"
    pairtree_sampleB_vcf: "Pairtree synthetic daughter-line-B VCF to validate"
    test_protein_fasta: "Test protein FASTA file for structure prediction to validate"
    test_alphafold3_json: "Test AlphaFold 3 input JSON file to validate"
    glimpse2_genetic_map: "GLIMPSE2 genetic map file to validate"
    glimpse2_reference_vcf: "GLIMPSE2 reference panel BCF file to validate"
    glimpse2_reference_vcf_index: "GLIMPSE2 reference panel BCF index to validate"
    glimpse2_sites_vcf: "GLIMPSE2 sites-only VCF file to validate"
    glimpse2_sites_vcf_index: "GLIMPSE2 sites-only VCF index to validate"
    glimpse2_gl_vcf: "GLIMPSE2 genotype likelihoods VCF file to validate"
    glimpse2_gl_vcf_index: "GLIMPSE2 genotype likelihoods VCF index to validate"
    glimpse2_truth_vcf: "GLIMPSE2 truth VCF file to validate"
    glimpse2_truth_vcf_index: "GLIMPSE2 truth VCF index to validate"
    sjl_tile_rds: "Synthetic SJL tile RDS file to validate"
    sjl_border_points_csv: "Synthetic SJL border points CSV file to validate"
    metal_gwas_files: "Synthetic METAL GWAS summary statistics files to validate"
    jcast_rmats_output: "JCAST rMATS output tarball to validate"
    jcast_gtf_file: "JCAST Ensembl GTF annotation file to validate"
    jcast_genome_fasta: "JCAST Ensembl genome FASTA file to validate"
    pao1_fasta: "PAO1 reference FASTA file to validate"
    pao1_fasta_index: "PAO1 reference FASTA index file to validate"
    pao1_dict: "PAO1 reference FASTA dictionary file to validate"
    pao1_gtf: "PAO1 NCBI RefSeq GTF annotation file to validate"
    pao1_gff3: "PAO1 NCBI RefSeq GFF3 annotation file to validate"
    gwaslab_sumstats: "GWASLab example GWAS summary statistics file to validate"
    merged_demo_fasta: "Merged FASTA produced by merge_fastas_with_prefix to validate"
    merged_demo_fasta_index: "Index for the merged FASTA to validate"
    rrna_fasta: "Human 45S rRNA precursor FASTA from download_rrna_reference to validate"
    h5_matrix: "10X filtered feature-barcode matrix H5 file from download_10x_h5_data to validate"
    multisusie_sumstats: "Array of per-population summary statistics files from generate_multisusie_data to validate"
    multisusie_ld_matrices: "Array of per-population LD matrix files from generate_multisusie_data to validate"
    prscsx_eur_sumstats: "PRS-CSx EUR example summary statistics to validate"
    prscsx_eas_sumstats: "PRS-CSx EAS example summary statistics to validate"
    prscsx_bim_file: "PRS-CSx example bim file to validate"
    prscsx_eur_ref_tarball: "PRS-CSx EUR chr22 LD reference tarball to validate"
    prscsx_eas_ref_tarball: "PRS-CSx EAS chr22 LD reference tarball to validate"
    prscsx_snpinfo_file: "PRS-CSx chr22 SNP information file to validate"
    cpu_cores: "Number of CPU cores to use for validation"
    memory_gb: "Memory allocation in GB for the task"
  }

  input {
    File ref_fasta
    File ref_fasta_index
    File ref_dict
    File ref_gtf
    File ref_gff3
    File ref_bed
    File r1_fastq
    File r2_fastq
    File inter_fastq
    File cram
    File crai
    File bam
    File bai
    File umi_bam
    File umi_bai
    File ichor_gc_wig
    File ichor_map_wig
    File ichor_centromeres
    File ichor_panel_of_norm_rds
    File dbsnp_vcf
    File dbsnp_vcf_index
    File known_indels_vcf
    File known_indels_vcf_index
    File gnomad_vcf
    File gnomad_vcf_index
    File annotsv_test_vcf
    Array[File] pasilla_counts
    File pasilla_gene_info
    File transcriptome_fasta
    File clean_amplicon_fasta
    File clean_amplicon_fasta_index
    File clean_amplicon_dict
    File gdc_manifest
    File shapemapper_target_fa
    File shapemapper_modified_r1
    File shapemapper_modified_r2
    File shapemapper_untreated_r1
    File shapemapper_untreated_r2
    File cellranger_ref_tar
    File diamond_reference
    File diamond_query
    File pairtree_sampleA_vcf
    File pairtree_sampleB_vcf
    File test_protein_fasta
    File test_alphafold3_json
    File glimpse2_genetic_map
    File glimpse2_reference_vcf
    File glimpse2_reference_vcf_index
    File glimpse2_sites_vcf
    File glimpse2_sites_vcf_index
    File glimpse2_gl_vcf
    File glimpse2_gl_vcf_index
    File glimpse2_truth_vcf
    File glimpse2_truth_vcf_index
    File sjl_tile_rds
    File sjl_border_points_csv
    Array[File] metal_gwas_files
    File jcast_rmats_output
    File jcast_gtf_file
    File jcast_genome_fasta
    File pao1_fasta
    File pao1_fasta_index
    File pao1_dict
    File pao1_gtf
    File pao1_gff3
    File gwaslab_sumstats
    File merged_demo_fasta
    File merged_demo_fasta_index
    File rrna_fasta
    File h5_matrix
    Array[File] multisusie_sumstats
    Array[File] multisusie_ld_matrices
    File prscsx_eur_sumstats
    File prscsx_eas_sumstats
    File prscsx_bim_file
    File prscsx_eur_ref_tarball
    File prscsx_eas_ref_tarball
    File prscsx_snpinfo_file
    Int cpu_cores = 1
    Int memory_gb = 2
  }

  command <<<
    set -euo pipefail

    # Function to validate a file exists and is non-empty
    validate_file() {
      local file_path="$1"
      local file_label="$2"

      if [[ -f "$file_path" && -s "$file_path" ]]; then
        echo "$file_label: $file_path - PASSED" >> validation_report.txt
        return 0
      else
        echo "$file_label: $file_path - MISSING OR EMPTY" >> validation_report.txt
        return 1
      fi
    }

    echo "=== WILDS Test Data Validation Report ===" > validation_report.txt
    echo "Generated on: $(date)" >> validation_report.txt
    echo "" >> validation_report.txt

    validation_passed=true

    # Validate all files using the function
    validate_file "~{ref_fasta}" "Reference FASTA" || validation_passed=false
    validate_file "~{ref_fasta_index}" "Reference FASTA index" || validation_passed=false
    validate_file "~{ref_dict}" "Reference FASTA dict" || validation_passed=false
    validate_file "~{ref_gtf}" "GTF file" || validation_passed=false
    validate_file "~{ref_gff3}" "GFF3 file" || validation_passed=false
    validate_file "~{ref_bed}" "BED file" || validation_passed=false
    validate_file "~{r1_fastq}" "R1 FASTQ" || validation_passed=false
    validate_file "~{r2_fastq}" "R2 FASTQ" || validation_passed=false
    validate_file "~{inter_fastq}" "Interleaved FASTQ" || validation_passed=false
    validate_file "~{cram}" "CRAM file" || validation_passed=false
    validate_file "~{crai}" "CRAM index" || validation_passed=false
    validate_file "~{bam}" "BAM file" || validation_passed=false
    validate_file "~{bai}" "BAM index" || validation_passed=false
    validate_file "~{umi_bam}" "UMI-tagged BAM file" || validation_passed=false
    validate_file "~{umi_bai}" "UMI-tagged BAM index" || validation_passed=false
    validate_file "~{ichor_gc_wig}" "ichorCNA GC WIG" || validation_passed=false
    validate_file "~{ichor_map_wig}" "ichorCNA MAP WIG" || validation_passed=false
    validate_file "~{ichor_centromeres}" "ichorCNA centromeres" || validation_passed=false
    validate_file "~{ichor_panel_of_norm_rds}" "ichorCNA panel of normals" || validation_passed=false
    validate_file "~{dbsnp_vcf}" "dbSNP VCF" || validation_passed=false
    validate_file "~{dbsnp_vcf_index}" "dbSNP VCF index" || validation_passed=false
    validate_file "~{known_indels_vcf}" "Known Indels VCF" || validation_passed=false
    validate_file "~{known_indels_vcf_index}" "Known Indels VCF index" || validation_passed=false
    validate_file "~{gnomad_vcf}" "Gnomad VCF" || validation_passed=false
    validate_file "~{gnomad_vcf_index}" "Gnomad VCF index" || validation_passed=false
    validate_file "~{annotsv_test_vcf}" "AnnotSV test VCF" || validation_passed=false
    validate_file "~{cellranger_ref_tar}" "Cellranger test reference"  || validation_passed=false

    # Validate pasilla count files
    for count_file in ~{sep=' ' pasilla_counts}; do
      validate_file "$count_file" "Pasilla count file" || validation_passed=false
    done

    validate_file "~{pasilla_gene_info}" "Pasilla gene info" || validation_passed=false
    validate_file "~{transcriptome_fasta}" "Test transcriptome FASTA" || validation_passed=false
    validate_file "~{gdc_manifest}" "GDC manifest" || validation_passed=false
    validate_file "~{clean_amplicon_fasta}" "Clean amplicon FASTA" || validation_passed=false
    validate_file "~{clean_amplicon_fasta_index}" "Clean amplicon FASTA index" || validation_passed=false
    validate_file "~{clean_amplicon_dict}" "Clean amplicon FASTA dict" || validation_passed=false
    validate_file "~{shapemapper_target_fa}" "ShapeMapper target FASTA" || validation_passed=false
    validate_file "~{shapemapper_modified_r1}" "ShapeMapper modified R1 FASTQ" || validation_passed=false
    validate_file "~{shapemapper_modified_r2}" "ShapeMapper modified R2 FASTQ" || validation_passed=false
    validate_file "~{shapemapper_untreated_r1}" "ShapeMapper untreated R1 FASTQ" || validation_passed=false
    validate_file "~{shapemapper_untreated_r2}" "ShapeMapper untreated R2 FASTQ" || validation_passed=false
    validate_file "~{diamond_reference}" "DIAMOND reference proteome FASTA" || validation_passed=false
    validate_file "~{diamond_query}" "DIAMOND query subset FASTA" || validation_passed=false
    validate_file "~{pairtree_sampleA_vcf}" "Pairtree synthetic daughter-line-A VCF" || validation_passed=false
    validate_file "~{pairtree_sampleB_vcf}" "Pairtree synthetic daughter-line-B VCF" || validation_passed=false
    validate_file "~{test_protein_fasta}" "Test protein FASTA" || validation_passed=false
    validate_file "~{test_alphafold3_json}" "Test AlphaFold 3 input JSON" || validation_passed=false
    validate_file "~{glimpse2_genetic_map}" "GLIMPSE2 genetic map" || validation_passed=false
    validate_file "~{glimpse2_reference_vcf}" "GLIMPSE2 reference panel BCF" || validation_passed=false
    validate_file "~{glimpse2_reference_vcf_index}" "GLIMPSE2 reference panel BCF index" || validation_passed=false
    validate_file "~{glimpse2_sites_vcf}" "GLIMPSE2 sites-only VCF" || validation_passed=false
    validate_file "~{glimpse2_sites_vcf_index}" "GLIMPSE2 sites-only VCF index" || validation_passed=false
    validate_file "~{glimpse2_gl_vcf}" "GLIMPSE2 genotype likelihoods VCF" || validation_passed=false
    validate_file "~{glimpse2_gl_vcf_index}" "GLIMPSE2 genotype likelihoods VCF index" || validation_passed=false
    validate_file "~{glimpse2_truth_vcf}" "GLIMPSE2 truth VCF" || validation_passed=false
    validate_file "~{glimpse2_truth_vcf_index}" "GLIMPSE2 truth VCF index" || validation_passed=false
    validate_file "~{sjl_tile_rds}" "SJL synthetic tile RDS" || validation_passed=false
    validate_file "~{sjl_border_points_csv}" "SJL synthetic border points CSV" || validation_passed=false
    for gwas_file in ~{sep=" " metal_gwas_files}; do
      validate_file "$gwas_file" "METAL synthetic GWAS summary statistics" || validation_passed=false
    done
    validate_file "~{jcast_rmats_output}" "JCAST rMATS output tarball" || validation_passed=false
    validate_file "~{jcast_gtf_file}" "JCAST Ensembl GTF file" || validation_passed=false
    validate_file "~{jcast_genome_fasta}" "JCAST Ensembl genome FASTA" || validation_passed=false
    validate_file "~{pao1_fasta}" "PAO1 reference FASTA" || validation_passed=false
    validate_file "~{pao1_fasta_index}" "PAO1 reference FASTA index" || validation_passed=false
    validate_file "~{pao1_dict}" "PAO1 reference FASTA dict" || validation_passed=false
    validate_file "~{pao1_gtf}" "PAO1 NCBI RefSeq GTF" || validation_passed=false
    validate_file "~{pao1_gff3}" "PAO1 NCBI RefSeq GFF3" || validation_passed=false
    validate_file "~{gwaslab_sumstats}" "GWASLab example summary statistics" || validation_passed=false
    validate_file "~{merged_demo_fasta}" "Merged demo FASTA" || validation_passed=false
    validate_file "~{merged_demo_fasta_index}" "Merged demo FASTA index" || validation_passed=false
    validate_file "~{rrna_fasta}" "Human 45S rRNA precursor FASTA" || validation_passed=false
    validate_file "~{h5_matrix}" "10X H5 matrix" || validation_passed=false
    validate_file "~{prscsx_eur_sumstats}" "PRS-CSx EUR summary statistics" || validation_passed=false
    validate_file "~{prscsx_eas_sumstats}" "PRS-CSx EAS summary statistics" || validation_passed=false
    validate_file "~{prscsx_bim_file}" "PRS-CSx example bim file" || validation_passed=false
    validate_file "~{prscsx_eur_ref_tarball}" "PRS-CSx EUR chr22 LD reference tarball" || validation_passed=false
    validate_file "~{prscsx_eas_ref_tarball}" "PRS-CSx EAS chr22 LD reference tarball" || validation_passed=false
    validate_file "~{prscsx_snpinfo_file}" "PRS-CSx chr22 SNP information file" || validation_passed=false

    # Validate MultiSuSiE synthetic data files
    for sumstats_file in ~{sep=' ' multisusie_sumstats}; do
      validate_file "$sumstats_file" "MultiSuSiE summary statistics file" || validation_passed=false
    done
    for ld_file in ~{sep=' ' multisusie_ld_matrices}; do
      validate_file "$ld_file" "MultiSuSiE LD matrix file" || validation_passed=false
    done

    # Additional check: Verify no N bases in clean amplicon
    echo "" >> validation_report.txt
    echo "=== Clean Amplicon Verification ===" >> validation_report.txt
    n_count=$(grep -v "^>" "~{clean_amplicon_fasta}" | grep -o "N" | wc -l | tr -d '[:space:]' || echo "0")
    if [ "$n_count" -eq 0 ]; then
      echo "N base check: PASSED (0 N bases found)" >> validation_report.txt
    else
      echo "N base check: FAILED ($n_count N bases found)" >> validation_report.txt
      validation_passed=false
    fi

    {
      echo ""
      echo "=== Validation Summary ==="
      echo "Total files validated: 74"
    } >> validation_report.txt

    if [[ "$validation_passed" == "true" ]]; then
      echo "Overall Status: PASSED" >> validation_report.txt
    else
      echo "Overall Status: FAILED - see details above" >> validation_report.txt
      exit 1
    fi

    cat validation_report.txt
  >>>

  output {
    File report = "validation_report.txt"
  }

  runtime {
    docker: "getwilds/samtools:1.11"
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
  }
}

