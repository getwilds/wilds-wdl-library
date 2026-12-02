version 1.2

import "./ww-alphafold3.wdl" as ww_alphafold3
import "../ww-testdata/ww-testdata.wdl" as ww_testdata

#### TEST WORKFLOW DEFINITION ####
# HPC-only AlphaFold 3 test: predicts the structure of a small test protein.
# AlphaFold 3 needs a GPU plus ~600 GB of databases and license-gated model
# parameters that cannot be auto-provisioned, so this module ships no CI
# testrun.wdl and is validated only on HPC. The default paths below point at the
# Fred Hutch shared copy (Chorus nodes only); override them elsewhere.

workflow alphafold3_example {
  input {
    Directory model_dir = "/shared/biodata/alphafold3/parameter_models"
    Directory db_dir = "/shared/biodata/alphafold3"
    Int cpu_cores = 8
    Int memory_gb = 128
    Boolean gpu_enabled = true
  }

  call ww_testdata.create_test_alphafold3_json { }

  call ww_alphafold3.alphafold3_predict { input:
      input_json = create_test_alphafold3_json.test_json,
      output_prefix = "test_trpcage",
      model_dir = model_dir,
      db_dir = db_dir,
      num_diffusion_samples = 1,
      cpu_cores = cpu_cores,
      memory_gb = memory_gb,
      gpu_enabled = gpu_enabled
  }

  call validate_outputs { input:
      results_tarball = alphafold3_predict.results_tarball
  }

  output {
    File alphafold3_results = alphafold3_predict.results_tarball
    Array[File] alphafold3_models = alphafold3_predict.model_cifs
    File validation_report = validate_outputs.report
  }
}

task validate_outputs {
  meta {
    description: "Validate that AlphaFold 3 prediction generated expected output files"
    outputs: {
        report: "Validation report summarizing file checks and prediction results"
    }
  }

  parameter_meta {
    results_tarball: "Compressed tarball of AlphaFold 3 prediction results to validate"
  }

  input {
    File results_tarball
  }

  command <<<
    set -eo pipefail

    echo "=== AlphaFold 3 Prediction Validation Report ===" > validation_report.txt
    echo "" >> validation_report.txt

    tar -xzf ~{results_tarball}

    validation_passed=true

    if [ -d "af3_output" ]; then
      file_count=$(find af3_output/ -type f | wc -l)
      echo "Output directory: found ${file_count} files" >> validation_report.txt
    else
      echo "Output directory: MISSING" >> validation_report.txt
      validation_passed=false
    fi

    cif_count=$(find af3_output/ -name "*_model.cif*" 2>/dev/null | wc -l)
    echo "Predicted structure files (mmCIF): ${cif_count}" >> validation_report.txt
    if [ "${cif_count}" -eq 0 ]; then
      echo "WARNING: No mmCIF model files found" >> validation_report.txt
      validation_passed=false
    fi

    # AlphaFold 3 prefixes this file with the job name (e.g. test_trpcage_ranking_scores.csv)
    ranking_count=$(find af3_output/ -name "*ranking_scores.csv" 2>/dev/null | wc -l)
    echo "Ranking score files: ${ranking_count}" >> validation_report.txt
    if [ "${ranking_count}" -eq 0 ]; then
      echo "WARNING: No *ranking_scores.csv found" >> validation_report.txt
      validation_passed=false
    fi

    echo "" >> validation_report.txt
    echo "--- Output Files ---" >> validation_report.txt
    find af3_output/ -type f -exec ls -lh {} \; >> validation_report.txt 2>/dev/null || true

    echo "" >> validation_report.txt
    echo "=== Validation Summary ===" >> validation_report.txt
    if [ "${validation_passed}" = "true" ]; then
      echo "Overall Status: PASSED" >> validation_report.txt
    else
      echo "Overall Status: FAILED" >> validation_report.txt
      exit 1
    fi

    cat validation_report.txt
  >>>

  output {
    File report = "validation_report.txt"
  }

  runtime {
    docker: "ubuntu:22.04"
    cpu: 1
    memory: "2 GB"
  }
}
