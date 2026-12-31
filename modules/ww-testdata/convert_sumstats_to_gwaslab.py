#!/usr/bin/env python3
"""Convert simple summary statistics tables into the GWASLab-style table used by ww-gwas-meta.

Input tables need the columns SNP, A1, A2, BETA, and at least one of SE or P. Each input is written to
<input name>.gwaslab_input.tsv with the columns SNPID, rsID, CHR, POS, EA, NEA, BETA, SE, P, and the
output paths are listed in gwaslab_input_manifest.txt in the same order as the inputs.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sumstats", nargs="+", required=True, help="Input summary statistics files")
    parser.add_argument(
        "--bim",
        default="",
        help="Optional PLINK bim file giving CHR and POS by SNP ID (variants not in it are dropped). "
        "If unset, CHR is 1 and POS is 1000 times the row number.",
    )
    return parser.parse_args()


def convert_table(table, path, positions):
    for column in ["SNP", "A1", "A2", "BETA"]:
        if column not in table.columns:
            sys.exit("ERROR: column %s not found in %s" % (column, path))
    if "SE" not in table.columns and "P" not in table.columns:
        sys.exit("ERROR: %s needs an SE or a P column" % path)

    if "SE" not in table.columns:
        # Back-calculate SE from BETA and P. Rows with a BETA of 0 have no recoverable SE
        table = table[table["BETA"] != 0].copy()
        clipped_p = np.clip(table["P"].astype(float), 1e-300, 0.999999)
        z_score = norm.isf(clipped_p / 2)
        table["SE"] = table["BETA"].abs() / z_score
    if "P" not in table.columns:
        table["P"] = 2 * norm.sf(np.abs(table["BETA"] / table["SE"]))

    if positions is not None:
        table = table[table["SNP"].isin(positions.index)].copy()
        table["CHR"] = positions.loc[table["SNP"], "CHR"].values
        table["POS"] = positions.loc[table["SNP"], "POS"].values
    else:
        # Synthetic ascending positions, so file order is preserved when QC sorts by position
        table["CHR"] = "1"
        table["POS"] = [str(1000 * (row_number + 1)) for row_number in range(len(table))]

    return pd.DataFrame({
        "SNPID": table["CHR"] + ":" + table["POS"] + ":" + table["A2"] + ":" + table["A1"],
        "rsID": table["SNP"],
        "CHR": table["CHR"],
        "POS": table["POS"],
        "EA": table["A1"],
        "NEA": table["A2"],
        "BETA": table["BETA"],
        "SE": table["SE"],
        "P": table["P"],
    })


def main():
    args = parse_args()

    positions = None
    if args.bim != "":
        bim = pd.read_csv(
            args.bim, sep="\t", header=None,
            names=["CHR", "SNP", "CM", "POS", "BIM_A1", "BIM_A2"], dtype=str,
        )
        positions = bim.set_index("SNP")[["CHR", "POS"]]

    output_paths = []
    for path in args.sumstats:
        output = convert_table(pd.read_csv(path, sep="\t"), path, positions)
        stem = os.path.splitext(os.path.basename(path))[0]
        output_path = stem + ".gwaslab_input.tsv"
        output.to_csv(output_path, sep="\t", index=False)
        output_paths.append(output_path)
        print("%s: %d variants written" % (output_path, len(output)))

    with open("gwaslab_input_manifest.txt", "w") as manifest:
        for output_path in output_paths:
            manifest.write(output_path + "\n")


if __name__ == "__main__":
    main()
