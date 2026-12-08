"""Simulate 3-population GWAS summary statistics and LD matrices for testing MultiSuSiE."""
import argparse
import numpy as np
from scipy.stats import norm

parser = argparse.ArgumentParser(description="Simulate multi-ancestry summary statistics")
parser.add_argument("--n-samples", type=int, default=500, help="Individuals per population")
parser.add_argument("--n-variants", type=int, default=50, help="Number of variants (at least 31)")
parser.add_argument("--seed", type=int, default=42, help="Random seed")
args = parser.parse_args()

n_samples = args.n_samples
n_variants = args.n_variants
seed = args.seed
pop_names = ["POP1", "POP2", "POP3"]
rng = np.random.default_rng(seed)

# Causal variants: shared effect at index 10, population-specific effect at index 30
effects = {
    "POP1": {10: 0.4, 30: 0.5},
    "POP2": {10: 0.5, 30: 0.0},
    "POP3": {10: 0.3, 30: 0.0},
}
maf_by_pop = {"POP1": 0.30, "POP2": 0.25, "POP3": 0.35}
variant_ids = ["rs" + str(i + 1) for i in range(n_variants)]

# AR(1) correlation between neighboring variants to create LD blocks
idx = np.arange(n_variants)
latent_cov = 0.8 ** np.abs(idx[:, None] - idx[None, :])
chol = np.linalg.cholesky(latent_cov)

for pop in pop_names:
    maf = maf_by_pop[pop]
    threshold = norm.ppf(maf)
    haplotype_1 = rng.standard_normal((n_samples, n_variants)) @ chol.T
    haplotype_2 = rng.standard_normal((n_samples, n_variants)) @ chol.T
    geno = (haplotype_1 < threshold).astype(float) + (haplotype_2 < threshold).astype(float)
    geno = geno - geno.mean(axis=0)

    beta_true = np.zeros(n_variants)
    for variant_index, effect in effects[pop].items():
        beta_true[variant_index] = effect
    y = geno @ beta_true + rng.standard_normal(n_samples)
    y = y - y.mean()
    y = y / np.std(y, ddof=1)  # variance exactly 1, so var_y = 1.0

    xtx_diag = np.sum(geno ** 2, axis=0)
    beta_hat = geno.T @ y / xtx_diag
    resid_ss = np.sum((y[:, None] - geno * beta_hat) ** 2, axis=0)
    se = np.sqrt(resid_ss / ((n_samples - 2) * xtx_diag))
    ld = np.corrcoef(geno, rowvar=False)

    with open(pop + ".sumstats.tsv", "w") as out:
        out.write("SNP\tA1\tA2\tBETA\tSE\n")
        for i in range(n_variants):
            # Alleles are arbitrary but identical across populations, as for aligned real data
            out.write("%s\tA\tG\t%.8g\t%.8g\n" % (variant_ids[i], beta_hat[i], se[i]))
    np.savetxt(pop + ".ld.tsv", ld, delimiter="\t", fmt="%.6g")
