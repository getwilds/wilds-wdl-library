"""Run MultiSuSiE (multisusie_rss) from per-population summary statistics and LD matrices.

Per-population arguments (--population-names, --sumstats, --ld-matrices,
--population-sizes, --var-y) take one value per population, all in the same order.
"""
import argparse
import sys
import numpy as np
import MultiSuSiE

parser = argparse.ArgumentParser(description="Run MultiSuSiE fine-mapping from summary statistics")
parser.add_argument("--population-names", nargs="+", required=True, help="Population names")
parser.add_argument("--sumstats", nargs="+", required=True,
                    help="Per-population TSV files with columns SNP, BETA, SE (A1 and A2 optional)")
parser.add_argument("--ld-matrices", nargs="+", required=True,
                    help="Per-population LD correlation matrices (tab-delimited, no header)")
parser.add_argument("--population-sizes", nargs="+", type=int, required=True,
                    help="GWAS sample size for each population")
parser.add_argument("--var-y", nargs="+", type=float, required=True,
                    help="Outcome sample variance for each population")
parser.add_argument("--prefix", required=True, help="Output file prefix")
parser.add_argument("--rho", type=float, default=0.75, help="Cross-population effect size correlation")
parser.add_argument("--max-causal-variants", type=int, default=10, help="Maximum number of causal variants (L)")
parser.add_argument("--coverage", type=float, default=0.95, help="Credible set coverage")
parser.add_argument("--min-abs-corr", type=float, default=0.5, help="Credible set purity threshold")
parser.add_argument("--mac-threshold", type=float, default=20.0,
                    help="Minimum per-population minor allele count")
args = parser.parse_args()

pop_names = args.population_names
sumstats_paths = args.sumstats
ld_paths = args.ld_matrices
population_sizes = args.population_sizes
var_y = args.var_y
prefix = args.prefix
rho = args.rho
max_l = args.max_causal_variants
coverage = args.coverage
min_abs_corr = args.min_abs_corr
mac_threshold = args.mac_threshold
n_pops = len(pop_names)

for label, values in [("sumstats", sumstats_paths), ("ld_matrices", ld_paths),
                      ("population_sizes", population_sizes), ("var_y", var_y)]:
    if len(values) != n_pops:
        sys.exit("ERROR: %s has %d entries but %d populations were given" % (label, len(values), n_pops))

b_list = []
s_list = []
variant_ids = None
alleles = None
for path in sumstats_paths:
    ids = []
    betas = []
    ses = []
    pairs = []
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for column in ["SNP", "BETA", "SE"]:
            if column not in header:
                sys.exit("ERROR: column %s not found in %s (header: %s)" % (column, path, ",".join(header)))
        snp_index = header.index("SNP")
        beta_index = header.index("BETA")
        se_index = header.index("SE")
        has_alleles = "A1" in header and "A2" in header
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            ids.append(fields[snp_index])
            betas.append(float(fields[beta_index]))
            ses.append(float(fields[se_index]))
            if has_alleles:
                pairs.append((fields[header.index("A1")], fields[header.index("A2")]))
    if variant_ids is None:
        variant_ids = ids
        alleles = pairs
    elif ids != variant_ids:
        sys.exit("ERROR: variants in %s do not match the first sumstats file" % path)
    elif has_alleles and alleles and pairs != alleles:
        sys.exit("ERROR: alleles (A1, A2) in %s do not match the first sumstats file" % path)
    b_list.append(np.array(betas))
    s_list.append(np.array(ses))

R_list = [np.loadtxt(path, delimiter="\t") for path in ld_paths]
for R in R_list:
    if R.shape != (len(variant_ids), len(variant_ids)):
        sys.exit("ERROR: LD matrix shape %s does not match %d variants" % (str(R.shape), len(variant_ids)))

fit = MultiSuSiE.multisusie_rss(
    b_list=b_list,
    s_list=s_list,
    R_list=R_list,
    varY_list=var_y,
    rho=rho,
    population_sizes=population_sizes,
    L=max_l,
    coverage=coverage,
    min_abs_corr=min_abs_corr,
    single_population_mac_thresh=mac_threshold,
    float_type=np.float64,
    variant_ids=variant_ids,
)

with open(prefix + ".pip.tsv", "w") as out:
    header = ["variant_id", "pip"]
    header += ["coef_" + name for name in pop_names]
    header += ["coef_sd_" + name for name in pop_names]
    out.write("\t".join(header) + "\n")
    for i in range(len(variant_ids)):
        row = [variant_ids[i], "%.6g" % fit.pip[i]]
        row += ["%.6g" % fit.coef[k][i] for k in range(n_pops)]
        row += ["%.6g" % fit.coef_sd[k][i] for k in range(n_pops)]
        out.write("\t".join(row) + "\n")

with open(prefix + ".credible_sets.tsv", "w") as out:
    out.write("credible_set\tpurity\tcoverage\tn_variants\tvariant_ids\n")
    set_indices = fit.sets[0]
    if set_indices is not None:
        for j in range(len(set_indices)):
            if not fit.sets[3][j]:
                continue
            members = [variant_ids[idx] for idx in set_indices[j]]
            out.write("%d\t%s\t%s\t%d\t%s\n" % (j + 1, fit.sets[1][j], fit.sets[2][j], len(members), ",".join(members)))

