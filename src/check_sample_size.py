"""
check_sample_size.py: does sample size explain the per-cluster Poisson share?

04_heterogeneity.py fits each cluster on its own cells, 130 to 601 of them,
while the pooled fits use all 2,694. BIC needs enough data before it prefers NB
over the simpler Poisson, so smaller samples alone can raise the Poisson share.

This check draws random subsets of cells that match the cluster sizes but mix
the cell types. It applies the gene filter, size factors, and fitters of
04_heterogeneity.py, then compares how often Poisson beats NB by BIC. ZIP and
ZINB are left out to keep the run short.

The check is separate from the numbered pipeline. Run it after step 4, whose
fit tables it reads. It prints a summary and writes no files.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import issparse
from joblib import Parallel, delayed

from config import (
    SEED, PROCESSED_H5AD, FIT_ALL_CELLS, FIT_PER_CLUSTER,
    MIN_CELLS_PER_CLUSTER, MIN_MEAN_COUNT_FOR_FIT, compute_size_factors,
)
from utils import fit_gene

N_JOBS = max(1, (os.cpu_count() or 2) - 1)
N_DRAWS = 3


def poisson_beats_nb(counts, size_factors):
    """Fit both distributions to one gene and compare them by BIC."""
    fits = fit_gene(counts, ["poisson", "nb"], size_factors=size_factors)
    bic = {f["distribution"]: f["bic"] for f in fits}
    return bic["poisson"] <= bic["nb"]


def subset_wins(counts, total_counts):
    """Count Poisson wins over the genes that pass the mean filter in these cells."""
    counts = counts[:, counts.mean(axis=0) > MIN_MEAN_COUNT_FOR_FIT]
    size_factors = compute_size_factors(total_counts)
    wins = Parallel(n_jobs=N_JOBS, backend="loky")(
        delayed(poisson_beats_nb)(counts[:, j], size_factors)
        for j in range(counts.shape[1])
    )
    return sum(wins), len(wins)


def saved_wins(path, keys):
    """Count Poisson wins in a fit table written by the pipeline."""
    fits = pd.read_csv(path, usecols=[*keys, "distribution", "bic"])
    bic = fits.pivot(index=keys, columns="distribution", values="bic")
    return int((bic["poisson"] <= bic["nb"]).sum()), len(bic)


def report(label, wins, total):
    print(f"  {label:<24s} {wins:>6,} / {total:>6,}  {wins / total:.1%}", flush=True)


def main():
    print("=" * 60)
    print("Check: Sample Size and the Per-Cluster Poisson Share")
    print("=" * 60)

    print("\nLoading processed data...")
    adata = sc.read_h5ad(PROCESSED_H5AD)
    counts = adata.layers["counts"]
    if issparse(counts):
        counts = counts.toarray()
    counts = counts.astype(int)
    total_counts = adata.obs["total_counts"].values

    clusters = sorted(adata.obs["leiden"].unique(), key=int)
    sizes = [int((adata.obs["leiden"] == c).sum()) for c in clusters]
    sizes = [n for n in sizes if n >= MIN_CELLS_PER_CLUSTER]
    print(f"  {adata.n_obs} cells; cluster sizes {sizes}")

    print("\nPoisson wins over NB by BIC, with the library-size offset:")
    report("All cells", *saved_wins(FIT_ALL_CELLS, ["gene"]))
    report("Within clusters", *saved_wins(FIT_PER_CLUSTER, ["cluster", "gene"]))

    rng = np.random.default_rng(SEED)
    for draw in range(1, N_DRAWS + 1):
        results = []
        for n in sizes:
            cells = rng.choice(adata.n_obs, n, replace=False)
            results.append(subset_wins(counts[cells], total_counts[cells]))
        wins, total = map(sum, zip(*results))
        report(f"Random subsets, draw {draw}", wins, total)


if __name__ == "__main__":
    main()
