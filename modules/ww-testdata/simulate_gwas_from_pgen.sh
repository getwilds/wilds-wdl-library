#!/usr/bin/env bash
# Simulate per-population GWAS summary statistics from the genotypes of a PLINK 2 fileset.
#
# A few evenly spaced common variants (minor allele frequency of at least 0.2) are given the same
# effect on a standardized quantitative phenotype. The samples are split into populations by taking
# every n-th sample, and a linear regression (PLINK 2 --glm) is run in each population, so the
# statistics are consistent with the LD of the genotypes, as in a real GWAS.
#
# Usage: simulate_gwas_from_pgen.sh <pfile prefix> <n populations> <n signals> <effect> <seed> <threads> <memory in MB>
#
# Writes POP1.sumstats.tsv, POP2.sumstats.tsv, ... (SNPID, rsID, CHR, POS, EA, NEA, BETA, SE, P, where
# SNPID and rsID are the variant ID), sumstats_manifest.txt (their paths in order), sample_sizes.txt (the
# number of samples in each population, one per line), and min_sample_size.txt (the smallest of those).

set -eo pipefail

pfile="$1"
n_populations="$2"
n_signals="$3"
effect="$4"
seed="$5"
threads="$6"
memory_mb="$7"

# Common biallelic variants in position order, and evenly spaced signal variants among them
plink2 --pfile "${pfile}" --maf 0.2 --max-alleles 2 --write-snplist \
  --threads "${threads}" --memory "${memory_mb}" --out common
n_common=$(wc -l < common.snplist)
if [ "${n_common}" -lt "${n_signals}" ]; then
  echo "ERROR: only ${n_common} common variants, fewer than the ${n_signals} signals requested" >&2
  exit 1
fi
: > signals.txt
for signal_number in $(seq 1 "${n_signals}"); do
  line_number=$(( n_common * signal_number / (n_signals + 1) ))
  if [ "${line_number}" -lt 1 ]; then line_number=1; fi
  sed -n "${line_number}p" common.snplist >> signals.txt
done
echo "Signal variants:"
cat signals.txt

# Dosage of the counted allele at each signal variant, one column per variant after the first six
plink2 --pfile "${pfile}" --extract signals.txt --export A \
  --threads "${threads}" --memory "${memory_mb}" --out signals

# Phenotype = effect * (sum of signal dosages) + noise, standardized within each population so the
# outcome variance is 1. Every n-th sample goes to the same population.
awk -v n_pop="${n_populations}" -v effect="${effect}" -v seed="${seed}" '
  BEGIN { srand(seed) }
  NR == 1 { next }
  {
    n_samples++
    signal = 0
    for (col = 7; col <= NF; col++) {
      if ($col != "NA") signal += effect * $col
    }
    uniform_one = rand()
    uniform_two = rand()
    if (uniform_one < 1e-12) uniform_one = 1e-12
    noise = sqrt(-2 * log(uniform_one)) * cos(6.283185307179586 * uniform_two)
    phenotype[n_samples] = signal + noise
    sample_id[n_samples] = $2
    group[n_samples] = (n_samples - 1) % n_pop
    group_size[group[n_samples]]++
    group_sum[group[n_samples]] += phenotype[n_samples]
  }
  END {
    for (pop = 0; pop < n_pop; pop++) group_mean[pop] = group_sum[pop] / group_size[pop]
    for (sample = 1; sample <= n_samples; sample++) {
      deviation = phenotype[sample] - group_mean[group[sample]]
      group_ss[group[sample]] += deviation * deviation
    }
    for (pop = 0; pop < n_pop; pop++) {
      group_sd[pop] = sqrt(group_ss[pop] / (group_size[pop] - 1))
      print "#IID\tPHENO1" > ("pheno_" pop ".txt")
      print "#IID" > ("keep_" pop ".txt")
      print group_size[pop] >> "sample_sizes.txt"
    }
    for (sample = 1; sample <= n_samples; sample++) {
      pop = group[sample]
      print sample_id[sample] "\t" (phenotype[sample] - group_mean[pop]) / group_sd[pop] >> ("pheno_" pop ".txt")
      print sample_id[sample] >> ("keep_" pop ".txt")
    }
  }
' signals.raw

: > sumstats_manifest.txt
for pop in $(seq 0 $(( n_populations - 1 ))); do
  plink2 --pfile "${pfile}" --keep "keep_${pop}.txt" --pheno "pheno_${pop}.txt" --pheno-name PHENO1 \
    --glm allow-no-covars --threads "${threads}" --memory "${memory_mb}" --out "pop_${pop}"

  # Report the tested allele (A1) as the effect allele and the other allele as the non-effect allele
  output="POP$(( pop + 1 )).sumstats.tsv"
  awk -F'\t' 'BEGIN { OFS = "\t" }
    NR == 1 {
      for (col = 1; col <= NF; col++) column[$col] = col
      print "SNPID", "rsID", "CHR", "POS", "EA", "NEA", "BETA", "SE", "P"
      next
    }
    $column["BETA"] == "NA" || $column["SE"] == "NA" || $column["P"] == "NA" { next }
    {
      chrom = $column["#CHROM"]
      sub(/^chr/, "", chrom)
      effect_allele = $column["A1"]
      other_allele = (effect_allele == $column["ALT"]) ? $column["REF"] : $column["ALT"]
      print $column["ID"], $column["ID"], chrom, $column["POS"], effect_allele, other_allele, $column["BETA"], $column["SE"], $column["P"]
    }
  ' "pop_${pop}.PHENO1.glm.linear" > "${output}"
  echo "${output}" >> sumstats_manifest.txt
  echo "${output}: $(( $(wc -l < "${output}") - 1 )) variants"
done

sort -n sample_sizes.txt | head -n 1 > min_sample_size.txt
