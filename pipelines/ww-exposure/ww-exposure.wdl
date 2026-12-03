## WILDS WDL pipeline for Environmental Exposure Linkage.
## Parallelizes the extraction of exposure values from raster data
## and computes aggregated health metrics.

version 1.0

import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-geolink/ww-geolink.wdl" as ww_geolink
import "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/modules/ww-aws-sso/ww-aws-sso.wdl" as aws_sso

workflow exposure_linkage {
  meta {
    author: [
        {
            name: "Taylor Firman",
            email: "tfirman@fredhutch.org"
        },
        {
            name: "Emma Bishop",
            email: "ebishop@fredhutch.org"
        },
        {
            name: "Malia Cortez",
            email: "mcortez@fredhutch.org"
        },
        {
            name: "Chloe Lin",
            email: "jlin6@fredhutch.org"
        }
    ]
    description: "Parallel pipeline to link patient coordinates to environmental exposure rasters and compute annual metrics"
    url: "https://raw.githubusercontent.com/getwilds/wilds-wdl-library/refs/heads/main/pipelines/ww-exposure/ww-exposure.wdl"
    outputs: {
      final_dataset: "The final joined dataset containing all exposure measures and metrics"
    }
  }

  parameter_meta {
    patient_csv: "Local path to patient coordinates CSV (optional if S3 URI provided)"
    patient_csv_s3: "S3 URI of the patient coordinates CSV (optional if local file provided)"
    rasters_local: "Local array of TIF files (optional if S3 URIs provided)"
    rasters_manifest_s3: "Array of S3 URIs for the TIF files (optional if local files provided)"
    buffer_distances: "Buffer radius in meters for each raster, in the same order and of the same length as the rasters array (e.g., [1000.0, 1000.0, 5000.0]); 0.0 = point extraction"
    aws_config: "AWS config file for S3 access"
    aws_creds: "AWS credentials file for S3 access"
  }

  input {
    File? patient_csv
    String? patient_csv_s3
    Array[File]? rasters_local
    Array[String]? rasters_manifest_s3
    Array[Float] buffer_distances
    File? aws_config
    File? aws_creds
  }

  # 1. Optional S3 download for the base patient file
  if (defined(patient_csv_s3)) {
    call aws_sso.s3_download_file as download_patients { input:
        s3_uri = select_first([patient_csv_s3]),
        aws_config_file = aws_config,
        aws_credentials_file = aws_creds
    }
  }

  # Normalize patient file input
  File final_patient_file = select_first([patient_csv, download_patients.downloaded_file])

  # 2. Optional S3 download for rasters
  scatter (s3_uri in select_first([rasters_manifest_s3, []])) {
    call aws_sso.s3_download_file as download_raster { input:
        s3_uri = s3_uri,
        aws_config_file = aws_config,
        aws_credentials_file = aws_creds
    }
  }

  # Normalize raster input
  Array[File] final_rasters = select_first([rasters_local, download_raster.downloaded_file])

  # 3. Parallel extraction: one task per raster, each with its own buffer distance
  # (zip requires buffer_distances and final_rasters to have the same length)
  scatter (pair in zip(final_rasters, buffer_distances)) {
    call ww_geolink.extract_raster { input:
        points_csv = final_patient_file,
        raster_tif = pair.left,
        buffer_dist = pair.right
    }
  }

  Array[File] all_extracts = extract_raster.result_csv

  # 4. Compute annual wildfire metrics
  call ww_geolink.compute_wildfire_metrics { input:
      daily_extracts = all_extracts
  }

  # 5. Aggregate all fragmented outputs into the final dataset
  call ww_geolink.join_exposures { input:
      patient_base = final_patient_file,
      all_extracts = all_extracts,
      annual_wf_metrics = compute_wildfire_metrics.annual_metrics
  }

  output {
    File final_dataset = join_exposures.final_dataset
  }
}
