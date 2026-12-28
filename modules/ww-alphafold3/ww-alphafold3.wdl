## WILDS WDL module for biomolecular structure prediction using AlphaFold 3.
## AlphaFold 3 predicts the joint 3D structure of proteins, nucleic acids, small
## molecules, ions, and modified residues from a JSON job description.
## Model parameters and genetic databases are NOT bundled with the Docker image
## and must be supplied by the user (see the module README).
## Designed to be a modular component within the WILDS ecosystem that can be used
## independently or integrated with other WILDS workflows.

# WDL 1.2 is required for the Directory type, which is used to pass the
# (very large) AlphaFold 3 model parameter and database directories to the task
# without copying them. This means the module is not tested with Cromwell.
version 1.2

#### TASK DEFINITIONS ####

task alphafold3_predict {
  meta {
    author: "Taylor Firman"
    email: "tfirman@fredhutch.org"
    description: "Predict biomolecular complex structures with AlphaFold 3 from an input JSON file (data pipeline plus inference)"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-alphafold3/ww-alphafold3.wdl"
    outputs: {
        results_tarball: "Compressed tarball of the full AlphaFold 3 output directory (all seeds and samples, ranking scores, and augmented input JSON)",
        model_cifs: "Top-ranked predicted structure (mmCIF) for each job in the input JSON",
        summary_confidences: "Summary confidence JSON (pTM, ipTM, ranking score, etc.) for the top-ranked prediction of each job"
    }
    topic: "proteomics,protein_structure_analysis"
    species: "human,eukaryote,prokaryote,virus"
    operation: "protein_structure_prediction"
    input_sample_required: "input_json:protein_sequence:json"
    input_sample_optional: "none"
    input_reference_required: "none"
    input_reference_optional: "none"
    output_sample: "model_cifs:protein_structure:mmcif"
    output_reference: "none"
  }

  parameter_meta {
    input_json: "AlphaFold 3 input JSON describing the molecular system to predict (proteins, RNA, DNA, ligands, seeds)"
    output_prefix: "Prefix for naming the output tarball"
    model_dir: "Directory containing the AlphaFold 3 model parameters (obtained from Google DeepMind under their terms of use; not distributed with this module)"
    db_dir: "Directory containing the AlphaFold 3 genetic and structural databases used by the data pipeline"
    run_data_pipeline: "Run the CPU MSA and template search stage; set to false only if the input JSON already contains MSAs and templates"
    num_recycles: "Number of recycles used during inference"
    num_diffusion_samples: "Number of diffusion samples to generate per seed"
    num_seeds: "Number of seeds to run, starting from the single seed in the input JSON (0 uses the seeds listed in the input JSON)"
    max_template_date: "Latest template release date to use, in YYYY-MM-DD format (empty uses the AlphaFold 3 default)"
    save_embeddings: "Save the final trunk single and pair embeddings (large files)"
    save_distogram: "Save the final distogram (large file)"
    cpu_cores: "Number of CPU cores allocated for the task (also used for the MSA search stage)"
    memory_gb: "Memory allocated for the task in GB"
    gpu_enabled: "Request a GPU for inference (AlphaFold 3 requires a GPU; set to false only for data-pipeline-only debugging)"
    docker_image: "Docker image to use for this task"
  }

  input {
    File input_json
    String output_prefix
    Directory model_dir
    Directory db_dir
    Boolean run_data_pipeline = true
    Int num_recycles = 10
    Int num_diffusion_samples = 5
    Int num_seeds = 0
    String max_template_date = ""
    Boolean save_embeddings = false
    Boolean save_distogram = false
    Int cpu_cores = 8
    Int memory_gb = 64
    Boolean gpu_enabled = true
    String docker_image = "getwilds/alphafold3:3.0.5"
  }

  command <<<
    set -eo pipefail

    # Redirect temp and JAX compilation caches to the working directory to avoid
    # filling the container root filesystem
    TMPDIR="$(pwd)/.cache/tmp"
    JAX_CACHE="$(pwd)/.cache/jax"
    export TMPDIR
    mkdir -p "${TMPDIR}" "${JAX_CACHE}" af3_output

    python /app/alphafold/run_alphafold.py \
      --json_path="~{input_json}" \
      --model_dir="~{model_dir}" \
      --db_dir="~{db_dir}" \
      --output_dir=af3_output \
      --jax_compilation_cache_dir="${JAX_CACHE}" \
      --force_output_dir=true \
      --run_data_pipeline=~{run_data_pipeline} \
      --run_inference=~{gpu_enabled} \
      --num_recycles=~{num_recycles} \
      --num_diffusion_samples=~{num_diffusion_samples} \
      --jackhmmer_n_cpu=~{cpu_cores} \
      --nhmmer_n_cpu=~{cpu_cores} \
      --save_embeddings=~{save_embeddings} \
      --save_distogram=~{save_distogram} \
      ~{if num_seeds > 0 then "--num_seeds=" + num_seeds else ""} \
      ~{if max_template_date != "" then "--max_template_date=" + max_template_date else ""}

    # Package the full output directory into a compressed tarball
    tar -czf "~{output_prefix}_alphafold3_results.tar.gz" af3_output/
  >>>

  output {
    File results_tarball = "~{output_prefix}_alphafold3_results.tar.gz"
    Array[File] model_cifs = glob("af3_output/*/*_model.cif")
    Array[File] summary_confidences = glob("af3_output/*/*_summary_confidences.json")
  }

  runtime {
    docker: docker_image
    cpu: cpu_cores
    memory: "~{memory_gb} GB"
    gpu: gpu_enabled
  }
}
