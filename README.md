# Selected gene panels predict final cardiomyocyte purity during directed differentiation of human pluripotent stem cells

Code accompanying the bioRxiv preprint **[Early multi-omic signatures and machine learning models predict cardiomyocyte differentiation efficiency and enable robust hPSC differentiation to cardiomyocytes](https://doi.org/10.64898/2026.01.08.698025)**.

This repository reproduces prediction of terminal cardiomyocyte purity
(% cTnT-positive cells) from fixed gene panels using RT-qPCR data and
RNA-seq data from [Strober et al. (2019)](https://doi.org/10.1126/science.aaw0040).
It covers panel evaluation; the original multi-omic feature discovery
and model-selection pipeline are outside its scope.

## Reproduce the analyses

All inputs, normalized RNA-seq expression, and results are included.
Run these commands from the repository root using Python **3.10.20**
(the tested version). Install the Python dependencies with:

```bash
python -m pip install -r requirements.txt
```

**Main analysis: RT-qPCR RBF kernel ridge**

```bash
python scripts/model.py --analysis qpcr_rbf
python scripts/plot.py --analysis qpcr_rbf
```

**Supplemental analyses: RT-qPCR linear ridge and RNA-seq RBF kernel ridge**

```bash
python scripts/model.py --analysis qpcr_linear
python scripts/plot.py --analysis qpcr_linear
python scripts/model.py --analysis strober_rbf
python scripts/plot.py --analysis strober_rbf
```

To redraw figures from the supplied results, run only the plotting commands.
Each command replaces the corresponding analysis outputs.

<details>
<summary>Optional: regenerate RNA-seq normalization with R</summary>

R is required only to regenerate normalized expression from the source counts.
The tested environment is R **4.5.2**, Bioconductor **3.22**, edgeR **4.8.2**,
and readxl **1.6.0**. Install the R dependencies in R:

```r
install.packages("BiocManager", repos = "https://cloud.r-project.org")
BiocManager::install(version = "3.22", ask = FALSE, update = FALSE)
BiocManager::install("edgeR", ask = FALSE, update = FALSE)
install.packages("readxl", repos = "https://cloud.r-project.org")
```

Then run from the repository root:

```bash
Rscript scripts/normalize_strober.R
```

This replaces `results/tables/strober_rbf/strober_fold_logcpm.csv`.
Rerun the RNA-seq modeling and plotting commands afterward.

</details>

## Data

| Input | Contents |
| --- | --- |
| `data/qpcr/expression_and_outcomes.csv` | Study RT-qPCR expression and terminal cTnT outcomes |
| `data/strober/samples_and_outcomes.csv` | Selected samples and terminal TNNT2 flow-cytometry outcomes, curated from supplementary material published by Strober et al. |
| `data/strober/gene_mapping.csv` | HGNC symbols, NCBI and Ensembl gene IDs, and predictor or reference roles |
| `data/strober/raw/gene_counts.txt.gz` | Released count matrix, originally `GSE122380_raw_counts.txt.gz` |
| `data/strober/raw/sample_metadata.xlsx` | Sample metadata and library sizes, originally `GSE122380_Supplementary_Data_Table_S1.xlsx` |

RT-qPCR includes 22 batches per stage. Expression is `2^-deltaCt`, normalized
to the geometric mean of ZNF384, DDB1, and EDF1. Sample IDs are stable; the
source exports do not provide a row-to-cell-line mapping.

RNA-seq data are from **Strober et al. (2019)**,
[Dynamic genetic regulation of gene expression during cellular differentiation](https://doi.org/10.1126/science.aaw0040).
*Science* 364(6447):1287-1290. The released data are available at
[GSE122380](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122380).
The analysis uses 12 cell lines at Day 3/+IWP2, Day 5/-IWP2, and Day 7/+INS.
Each line's terminal outcome is repeated across stages: there are **12
independent line-level outcomes**. Normalization uses the full released count
matrix (16,319 genes and 297 samples) and original library sizes.

## Gene panels and validation

| Stage | Panel | Genes |
| --- | --- | --- |
| +IWP2 | Predictor | ACKR3, LIN7A, MESP1, SALL1 |
| +IWP2 | Canonical | COL3A1, MESP1, NANOG, NKX2-5, TBXT |
| -IWP2 | Predictor | DUSP5, JAG1, RHOBTB3, ROBO3 |
| -IWP2 | Canonical | ISL1, NKX2-6, POU5F1, TBXT |
| +INS | Predictor | HRC, RHOBTB3, S100A10, SLC2A1 |
| +INS | Canonical without TNNT2 | ISL1, MESP1, NANOG, NKX2-5, POU5F1 |
| +INS | Canonical with TNNT2 | EOMES, ISL1, NKX2-5, POU5F1, TNNT2 |

Each stage and panel is evaluated separately using nested leave-one-out
cross-validation: batches for RT-qPCR and cell lines for RNA-seq. Inner folds
select parameters by MAE from 21 alpha values, `np.logspace(-4, 6, 21)`;
RBF models also select gamma from `[0.1, 1.0, 10.0] / n_genes`.

RT-qPCR expression is log2-transformed. Feature standardization and outcome
centering are fitted within each training fold. RNA-seq counts are transformed
to fold-specific TMM log2-CPM: reference selection, normalization factors,
and prior-count scaling use training samples, and each held-out line is transformed
independently.

Metrics use unmodified out-of-fold predictions: MAE in percentage points,
Spearman rho, and a training-mean baseline. Predictions are not clipped to
0–100%. Positive canonical-minus-predictor MAE favors the predictor panel.

| RT-qPCR training workflow | RNA-seq training workflow (Strober et al.) |
| :---: | :---: |
| ![RT-qPCR training workflow](results/figures/workflows/qpcr_rbf.png) | ![RNA-seq training workflow (Strober et al.)](results/figures/workflows/strober_rbf.png) |

## Results

Each analysis writes tables to `results/tables/<analysis>/`:

- `predictions.csv`: held-out predictions, training-mean baselines, and selected parameters.
- `performance.csv`: panel MAE, Spearman rho, and baseline MAE.
- `comparison.csv`: predictor-versus-canonical MAE comparisons.

Figures are saved as PNG and PDF in `results/figures/<analysis>/`:

| Analysis | Figure set | Files |
| --- | --- | --- |
| `qpcr_rbf` | Main: parity and MAE by stage | `plus_iwp2`, `minus_iwp2`, `plus_ins` |
| `qpcr_linear` | Supplemental: three stages per plot type | `parity`, `mae` |
| `strober_rbf` | Supplemental: three stages per plot type | `parity`, `mae` |

## Citation and license

Citation metadata are in [CITATION.cff](CITATION.cff); manuscript authorship
remains provisional. Analysis code is [MIT licensed](LICENSE).
Third-party datasets retain their original terms of use.
