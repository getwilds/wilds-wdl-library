#!/usr/bin/env python3
"""Convert GWASLab-format summary statistics into a common table for downstream tools.

Each population is written as a tab-delimited file with the columns SNP, A1, A2, BETA, SE,
which is the input format of PRS-CSx and (by column name) of MultiSuSiE.

By default every population is written independently. With --align-populations, only
variants present in every population are kept, in the same order in every output, which
is what MultiSuSiE requires. In that mode variants are matched by chromosome, position,
and allele set, and the sign of BETA is flipped so that all populations use the effect
allele of the first population. Strand flips are not resolved, so palindromic (A/T or C/G)
variants are assumed to be on the same strand in every population.

Writes <population_name>.formatted.tsv for each population and
formatted_sumstats_manifest.txt (one output path per line, in the input population order).
With --align-populations, also writes shared_variants.tsv.
"""

import argparse
import sys

import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sumstats", required=True, nargs="+", help="GWASLab-format summary statistics, one per population")
    parser.add_argument("--population-names", required=True, nargs="+", help="Population names, in the same order as --sumstats")
    parser.add_argument(
        "--snp-column",
        default="rsID",
        help="GWASLab column to write as the SNP column (rsID or SNPID)",
    )
    parser.add_argument(
        "--align-populations",
        action="store_true",
        help="Keep only variants shared by all populations, identically ordered and allele-aligned",
    )
    return parser.parse_args()


def load_population(path, snp_column, align_populations):
    """Read one GWASLab file and drop variants that cannot be used."""
    required_columns = [snp_column, "EA", "NEA", "BETA", "SE"]
    if align_populations:
        required_columns += ["CHR", "POS"]

    sumstats = pd.read_csv(path, sep="\t", dtype=str)
    missing_columns = [column for column in required_columns if column not in sumstats.columns]
    if len(missing_columns) > 0:
        sys.exit(
            "ERROR: columns %s not found in %s. Available columns: %s. "
            "If rsID is missing, map the rsID column when running sumstats_qc (rsid_col)."
            % (missing_columns, path, list(sumstats.columns))
        )

    # Variants without an ID cannot be matched against a reference or across populations
    sumstats = sumstats.dropna(subset=required_columns)
    sumstats = sumstats[sumstats[snp_column] != "."].copy()
    sumstats["BETA"] = sumstats["BETA"].astype(float)
    sumstats["SE"] = sumstats["SE"].astype(float)
    if align_populations:
        sumstats = sumstats[sumstats["SE"] > 0].copy()

    return sumstats.reset_index(drop=True)


def add_variant_key(sumstats):
    """Key variants by chromosome, position, and allele set, ignoring which allele is the effect allele."""
    sorted_alleles = sumstats[["EA", "NEA"]].apply(lambda row: ":".join(sorted(row)), axis=1)
    sumstats["KEY"] = sumstats["CHR"] + ":" + sumstats["POS"] + ":" + sorted_alleles


def write_table(name, snp, a1, a2, beta, se, manifest_paths):
    output = pd.DataFrame({"SNP": snp, "A1": a1, "A2": a2, "BETA": beta, "SE": se})
    output_path = name + ".formatted.tsv"
    output.to_csv(output_path, sep="\t", index=False)
    manifest_paths.append(output_path)
    return output


def main():
    args = parse_args()

    if len(args.sumstats) != len(args.population_names):
        sys.exit(
            "ERROR: %d summary statistics files but %d population names"
            % (len(args.sumstats), len(args.population_names))
        )
    if len(set(args.population_names)) != len(args.population_names):
        sys.exit("ERROR: population names must be unique")

    populations = [load_population(path, args.snp_column, args.align_populations) for path in args.sumstats]
    manifest_paths = []

    if not args.align_populations:
        for name, population in zip(args.population_names, populations):
            n_before = len(population)
            # One row per SNP is required by PRS-CSx
            population = population.drop_duplicates(subset=[args.snp_column], keep="first")
            output = write_table(
                name, population[args.snp_column], population["EA"], population["NEA"],
                population["BETA"], population["SE"], manifest_paths,
            )
            print("%s: %d variants written (%d duplicate IDs removed)" % (name, len(output), n_before - len(output)))
    else:
        for population in populations:
            add_variant_key(population)
        # Keep only variants that are unambiguous within each population
        populations = [population.drop_duplicates(subset=["KEY"], keep=False).reset_index(drop=True) for population in populations]

        # Variants present in every population, ordered as in the first population
        shared_keys = set(populations[0]["KEY"])
        for population in populations[1:]:
            shared_keys = shared_keys.intersection(set(population["KEY"]))
        if len(shared_keys) == 0:
            sys.exit("ERROR: no variants are shared by all populations")

        reference = populations[0]
        reference = reference[reference["KEY"].isin(shared_keys)].reset_index(drop=True)

        for name, population in zip(args.population_names, populations):
            aligned = population.set_index("KEY").loc[reference["KEY"]]
            same_orientation = aligned["EA"].values == reference["EA"].values
            n_flipped = int((~same_orientation).sum())
            beta = aligned["BETA"].values.copy()
            beta[~same_orientation] = -beta[~same_orientation]
            # Every population is reported against the first population's alleles
            write_table(
                name, reference[args.snp_column], reference["EA"], reference["NEA"],
                beta, aligned["SE"].values, manifest_paths,
            )
            print("%s: %d variants written, %d with BETA sign flipped" % (name, len(reference), n_flipped))

        reference[[args.snp_column, "CHR", "POS", "EA", "NEA"]].to_csv("shared_variants.tsv", sep="\t", index=False)
        print("Variants shared by all %d populations: %d" % (len(populations), len(reference)))

    with open("formatted_sumstats_manifest.txt", "w") as manifest:
        for output_path in manifest_paths:
            manifest.write(output_path + "\n")


if __name__ == "__main__":
    main()
