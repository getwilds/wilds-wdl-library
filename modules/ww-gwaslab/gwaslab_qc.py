#!/usr/bin/env python3
"""Standardize and quality-control GWAS summary statistics with GWASLab.

Writes <output_prefix>.gwaslab.tsv.gz and <output_prefix>.gwaslab.log.
"""

import argparse

import gwaslab as gl


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sumstats", required=True, help="Input summary statistics file")
    parser.add_argument("--output-prefix", required=True, help="Prefix for output files")
    parser.add_argument("--genome-build", default="99", help="Genome build: 19, 38, or 99 (unknown)")
    parser.add_argument("--snpid-col", required=True, help="Variant ID column name")
    parser.add_argument("--chrom-col", required=True, help="Chromosome column name")
    parser.add_argument("--pos-col", required=True, help="Position column name")
    parser.add_argument("--ea-col", required=True, help="Effect allele column name")
    parser.add_argument("--nea-col", required=True, help="Non-effect allele column name")
    parser.add_argument("--beta-col", required=True, help="Effect size column name")
    parser.add_argument("--se-col", required=True, help="Standard error column name")
    parser.add_argument("--p-col", required=True, help="P-value column name")
    parser.add_argument("--rsid-col", default="", help="rsID column name (optional, needed to export PRS-CSx input)")
    parser.add_argument("--eaf-col", default="", help="Effect allele frequency column name (optional)")
    parser.add_argument("--n-col", default="", help="Sample size column name (optional)")
    return parser.parse_args()


def main():
    args = parse_args()

    # Required columns, mapped from GWASLab keyword to the column name in the input file
    column_map = {
        "snpid": args.snpid_col,
        "chrom": args.chrom_col,
        "pos": args.pos_col,
        "ea": args.ea_col,
        "nea": args.nea_col,
        "beta": args.beta_col,
        "se": args.se_col,
        "p": args.p_col,
    }

    # Optional columns, only passed to GWASLab when a column name was provided
    if args.rsid_col != "":
        column_map["rsid"] = args.rsid_col
    if args.eaf_col != "":
        column_map["eaf"] = args.eaf_col
    if args.n_col != "":
        column_map["n"] = args.n_col

    sumstats = gl.Sumstats(args.sumstats, build=args.genome_build, verbose=True, **column_map)

    # Standardize IDs, chromosomes, positions, alleles, and statistics, then
    # normalize indels and sort by genomic coordinate
    sumstats.basic_check(verbose=True)

    sumstats.to_format(args.output_prefix, fmt="gwaslab", tab_fmt="tsv", verbose=True)


if __name__ == "__main__":
    main()
