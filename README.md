<h1 align="center">Modelling Single-cell RNA-Seq Data Distributions</h1>

<p align="center">
  <strong>Are UMI-based single-cell RNA-seq counts zero-inflated?</strong><br>
  Poisson, NB, ZIP, and ZINB compared on 9,107 genes of the PBMC 3k dataset,<br>
  with scVI and GLM-PCA as a second line of evidence.
</p>

<p align="center">
  <a href="report.pdf"><img src="https://img.shields.io/badge/report-PDF-4c72b0" alt="Report: PDF"></a>
  <a href="#reproduce"><img src="https://img.shields.io/badge/python-3.12-59636e" alt="Python: 3.12"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-59636e" alt="License: MIT"></a>
</p>

<p align="center">
  <a href="#results">Results</a> ·
  <a href="#methods">Methods</a> ·
  <a href="#reproduce">Reproduce</a> ·
  <a href="report.pdf">Report</a> ·
  <a href="#versions">Versions</a>
</p>

After quality control, 93.8% of the count matrix used here is zero. Some models
attribute part of those zeros to a separate dropout process and add a
zero-inflation component for it. This project tests whether counts based on unique
molecular identifiers (UMIs) need that component.

Poisson, Negative Binomial (NB), and their zero-inflated versions (ZIP and ZINB)
are fitted to every gene with a mean UMI count above 0.01, 9,107 genes in all, and
BIC picks a winner for each. The contest is repeated with a library-size offset
and within cell clusters. Very strong evidence of zero-inflation (ΔBIC > 10)
appears in 0.1% to 0.3% of the tests, depending on the setting, in line with
earlier work on droplet data such as
[Svensson (2020)](https://doi.org/10.1038/s41587-019-0379-5).

It is a course project for CPSC 445 (Algorithms in Bioinformatics) at the
University of British Columbia, and the full write-up is [report.pdf](report.pdf)
(11 pages).

## Results

### Gene set and library size

<p>
<picture>
  <source media="(prefers-color-scheme: dark)" srcset=".github/assets/bic-winners-dark.svg">
  <img src=".github/assets/bic-winners-light.svg" width="100%" alt="Stacked bars of the share of genes won by each distribution under BIC. Highly variable genes only, no offset: NB 99.1%, zero-inflated 0.9%. All genes, no offset: Poisson 51.9%, NB 43.6%, zero-inflated 4.4%. All genes, library-size offset: Poisson 56.2%, NB 39.8%, zero-inflated 4.0%.">
</picture>
</p>

The Seurat v3 method picks highly variable genes (HVGs) because their variance
exceeds the empirical mean-variance trend, so a contest between Poisson and NB on
HVGs alone is tilted toward NB. NB wins 99.1% of the 1,719 HVGs that pass the mean
filter and 43.6% of all 9,107 genes. The project proposal had planned to use HVGs
only. Feedback on it pointed out that the selection is circular, and the
comparison above measures how far it shifts the result.

A per-cell library-size offset moves about 4 more percentage points from NB to
Poisson. The table gives all five settings.

| Genes | Offset | Cells per fit | Tests | Poisson | NB | ZIP | ZINB | ΔBIC&nbsp;>&nbsp;10 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HVGs | no | 2,694 | 1,719 | 0.0% | 99.1% | 0.2% | 0.6% | 0.3% |
| All | no | 2,694 | 9,107 | 51.9% | 43.6% | 4.2% | 0.2% | 0.1% |
| All | yes | 2,694 | 9,107 | 56.2% | 39.8% | 3.5% | 0.5% | 0.3% |
| All, by cluster | no | 130–601 | 58,614 | 85.1% | 12.4% | 2.3% | 0.2% | 0.1% |
| All, by cluster | yes | 130–601 | 58,614 | 86.5% | 11.2% | 1.9% | 0.4% | 0.3% |

A test is one gene, or one gene in one cluster in the last two rows. The last
column is the share of tests in which the better of ZIP and ZINB beats the better
of Poisson and NB by more than 10 BIC units.

### Expression level

With the offset, Poisson wins most low-expression genes and NB leads from the
seventh decile up, reaching 93.5% of the top decile. In each decile, zero-inflated
models win between 1.9% and 5.7% of the genes.

<p align="center">
  <img src="data/figures/fig3_by_expression.png" width="720" alt="Stacked bars of BIC winners by expression decile, all genes with offset. The Poisson share falls from 87.2% in the lowest decile to 3.2% in the highest, and the NB share rises from 8.9% to 93.5%.">
</p>

### Latent-variable models

scVI and GLM-PCA were fitted to the top 2,000 HVGs with ten latent dimensions.

- scVI reaches a marginal log-likelihood of −616.9 nats per cell with ZINB,
  −627.3 with NB, and −677.7 with Poisson, averaged over all 2,694 cells. The step
  from Poisson to NB is worth about 50 nats, and zero-inflation adds about 10 more.
- The multinomial and Poisson families of GLM-PCA differ by 0.2% in deviance and
  agree equally well with the annotated cell types (ARI 0.501 and 0.500). The NB
  family has a lower deviance (1.68 × 10⁶ against 2.39 × 10⁶ for Poisson) and an
  ARI of 0.533.

### Scope

- The analysis uses one dataset of 10x Chromium UMI counts. Protocols without UMIs
  may behave differently.
- ZIP and ZINB use one inflation probability per gene, so zero-inflation that
  varies between cells would be missed.
- Per-cluster results depend on the Leiden resolution, which is 1.0 here.
- Per-cluster fits use 130 to 601 cells, and BIC favours simpler models in small
  samples. Random subsets of the same sizes, with cell types mixed, already give
  Poisson about 83% of its contests with NB, against 87% within clusters
  ([`check_sample_size.py`](src/check_sample_size.py)).

## Methods

Quality control keeps 2,694 cells and 13,712 genes. Leiden clustering gives ten
clusters, annotated as eight cell types, and the per-cluster fits use the seven
clusters with at least 50 cells.

| Distribution | Parameters | Estimation |
| --- | --- | --- |
| Poisson | μ | Closed form, μ̂ = ΣX / Σs |
| Negative Binomial (NB) | μ, φ | Profile likelihood, with a bounded Brent search over log φ |
| Zero-Inflated Poisson (ZIP) | π₀, μ | `statsmodels`, BFGS with a Nelder–Mead fallback |
| Zero-Inflated NB (ZINB) | π₀, μ, φ | `statsmodels`, BFGS with a Nelder–Mead fallback |

Every gene is fitted without an offset and again with a per-cell offset
$\log s_i$, where $s_i$ is the total UMI count of cell $i$ divided by the median
total. Under a Poisson likelihood with the offset, conditioning on the cell
totals gives the multinomial model of
[Townes et al. (2019)](https://doi.org/10.1186/s13059-019-1861-6).

BIC selects one model per test. The threshold for zero-inflation, ΔBIC > 10, is
"very strong" evidence on the scale of
[Kass and Raftery (1995)](https://doi.org/10.1080/01621459.1995.10476572).

## Reproduce

Python 3.12 is required. Scanpy 1.12 needs 3.12 or newer, and scVI crashes on
3.13 because of a multiprocessing/OpenMP incompatibility in PyTorch Lightning. No
GPU is needed, and the outputs take about 500 MB.

```bash
git clone https://github.com/Redtropig/scrna-zero-inflation.git
cd scrna-zero-inflation

uv venv .venv --python 3.12
source .venv/bin/activate        # Windows: .venv\Scripts\activate
uv pip install -r requirements.txt
```

Without [uv](https://docs.astral.sh/uv/), create the environment with
`python3.12 -m venv .venv` or `conda create -y -p .venv python=3.12`, activate it,
and run `pip install -r requirements.txt`.

The scripts run in order from `src/`. The whole pipeline takes about an hour on a
multi-core CPU.

```bash
cd src
python utils.py                  # optional: check the fitters on synthetic data
python 01_data.py
python 02_fit.py
python 03_select.py
python 04_heterogeneity.py
python 05_scvi.py
python 05b_glmpca.py
python 06_figures.py
python check_sample_size.py      # optional: the random-subset check under Scope
```

| Script | What it does | Minutes |
| --- | --- | ---: |
| `01_data.py` | Downloads PBMC 3k through Scanpy, then runs quality control, clustering, and cell-type annotation | 1 |
| `02_fit.py` | Fits the four distributions to all 9,107 genes, with and without the offset | 12 |
| `03_select.py` | Selects models by BIC, computes expected zero fractions, and assigns expression deciles | 1 |
| `04_heterogeneity.py` | Repeats the fits and the selection within each cluster | 30 |
| `05_scvi.py` | Trains scVI with ZINB, NB, and Poisson likelihoods and runs posterior predictive checks | 7 |
| `05b_glmpca.py` | Fits GLM-PCA with multinomial, Poisson, and NB families | 6 |
| `06_figures.py` | Draws the eight figures of the report | 1 |

`check_sample_size.py` is separate from the pipeline. It reads the outputs of the
first four steps and takes about a minute.

To rebuild the report, run this from the repository root:

```bash
pdflatex report.tex && bibtex report && pdflatex report.tex && pdflatex report.tex
```

### Repository layout

```text
├── report.pdf                       Report, built from report.tex and ref.bib
├── requirements.txt                 Pinned direct dependencies
├── src/
│   ├── config.py                    Paths, thresholds, and random seed
│   ├── utils.py                     Distribution fitters, BIC, and the synthetic check
│   ├── 01_data.py … 06_figures.py   Pipeline scripts, listed above
│   └── check_sample_size.py         Random-subset check, separate from the pipeline
└── data/
    ├── figures/                     Figures of the report, PDF and PNG
    ├── pbmc3k_processed.h5ad        Counts, clusters, and cell types
    ├── fit_results_*.csv            Fits, pooled and per cluster, with and without offset
    ├── model_selection_*.csv        BIC winners for the same four cases
    ├── scvi_results/                scVI models, metrics, and predictive checks
    └── glmpca_results/              GLM-PCA factors, embeddings, and metrics
```

In `data/`, git tracks only `figures/`. The pipeline writes the rest, and the
dataset itself is not redistributed here.

## Versions

- **December 2026** (`main`): README reorganized, with a summary chart, the number
  of cells behind each fit, DOI links, and step times taken from the original run.
  `src/check_sample_size.py` was added for the random-subset check under Scope and
  runs separately from the pipeline. The report, pipeline scripts, and report
  figures are unchanged since September.
- **September 2026**
  ([`7ba247d`](https://github.com/Redtropig/scrna-zero-inflation/commit/7ba247d35eedfd7bb7e759798afbf00c1db0b427)):
  revised report and README. The analysis, code, and figures are unchanged.
  - Wording: notes about earlier drafts were replaced with a direct description of
    the study design, and an unsupported novelty claim was removed.
  - Credit: the feedback on our proposal that pointed out the circularity of
    HVG-only fitting is now acknowledged.
  - Corrections, checked against the archived pipeline outputs: the 99.1% figure is
    now stated over the 1,719 of the top 2,000 HVGs that pass the mean filter; the
    descriptions of the expression-decile pattern, of which cell types have the
    highest UMI totals, of the GLM-PCA clustering comparison, and of zero-inflation
    after cell-type conditioning now match the data; the 0.4% bound on
    zero-inflation is limited to the analyses reported; and one rounding error in
    Table 1 is fixed (per-cell-type, no-offset ZINB: from 0.1% to 0.2%).
- **April 13, 2026**
  ([`submitted-2026-04-13`](https://github.com/Redtropig/scrna-zero-inflation/tree/submitted-2026-04-13)):
  the version submitted for grading.

## References

1. Svensson (2020). Droplet scRNA-seq is not zero-inflated. *Nature Biotechnology* 38, 147–150. [doi:10.1038/s41587-019-0379-5](https://doi.org/10.1038/s41587-019-0379-5)
2. Choi et al. (2020). Bayesian model selection reveals biological origins of zero inflation in single-cell transcriptomics. *Genome Biology* 21, 183. [doi:10.1186/s13059-020-02103-2](https://doi.org/10.1186/s13059-020-02103-2)
3. Kim et al. (2020). Demystifying "drop-outs" in single-cell UMI data. *Genome Biology* 21, 196. [doi:10.1186/s13059-020-02096-y](https://doi.org/10.1186/s13059-020-02096-y)
4. Pan et al. (2023). The Poisson distribution model fits UMI-based single-cell RNA-sequencing data. *BMC Bioinformatics* 24, 256. [doi:10.1186/s12859-023-05349-2](https://doi.org/10.1186/s12859-023-05349-2)
5. Pierson and Yau (2015). ZIFA: Dimensionality reduction for zero-inflated single-cell gene expression analysis. *Genome Biology* 16, 241. [doi:10.1186/s13059-015-0805-z](https://doi.org/10.1186/s13059-015-0805-z)
6. Lopez et al. (2018). Deep generative modeling for single-cell transcriptomics. *Nature Methods* 15, 1053–1058. [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2)
7. Risso et al. (2018). A general and flexible method for signal extraction from single-cell RNA-seq data. *Nature Communications* 9, 284. [doi:10.1038/s41467-017-02554-5](https://doi.org/10.1038/s41467-017-02554-5)
8. Jiang et al. (2022). Statistics or biology: the zero-inflation controversy about scRNA-seq data. *Genome Biology* 23, 31. [doi:10.1186/s13059-022-02601-5](https://doi.org/10.1186/s13059-022-02601-5)
9. Townes et al. (2019). Feature selection and dimension reduction for single-cell RNA-Seq based on a multinomial model. *Genome Biology* 20, 295. [doi:10.1186/s13059-019-1861-6](https://doi.org/10.1186/s13059-019-1861-6)
10. Wolf et al. (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology* 19, 15. [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0)
11. Kass and Raftery (1995). Bayes factors. *Journal of the American Statistical Association* 90, 773–795. [doi:10.1080/01621459.1995.10476572](https://doi.org/10.1080/01621459.1995.10476572)

## License

[MIT](LICENSE)
