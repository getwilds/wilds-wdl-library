#!/usr/bin/env python3
"""Generate a Manhattan and/or QQ plot from GWASLab-format summary statistics.

Writes <output_prefix>.<plot_mode>.png.
"""

import argparse

import gwaslab as gl


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sumstats", required=True, help="Input summary statistics in GWASLab format")
    parser.add_argument("--output-prefix", required=True, help="Prefix for the output image")
    parser.add_argument("--genome-build", default="99", help="Genome build: 19, 38, or 99 (unknown)")
    parser.add_argument("--plot-mode", default="mqq", help="Plot type: mqq, m, or qq")
    parser.add_argument("--significance-level", default="5e-8", help="Significance P-value threshold")
    parser.add_argument("--dpi", type=int, default=150, help="Image resolution in dots per inch")
    return parser.parse_args()


def main():
    args = parse_args()

    sumstats = gl.Sumstats(args.sumstats, fmt="gwaslab", build=args.genome_build, verbose=True)

    sumstats.plot_mqq(
        mode=args.plot_mode,
        sig_level=float(args.significance_level),
        save=args.output_prefix + "." + args.plot_mode + ".png",
        save_kwargs={"dpi": args.dpi},
        verbose=True,
    )


if __name__ == "__main__":
    main()
