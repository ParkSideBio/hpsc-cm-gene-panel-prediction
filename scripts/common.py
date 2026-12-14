from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
FIGURES = ROOT / "results/figures"
ALPHAS = np.logspace(-4, 6, 21)
GAMMA_MULTIPLIERS = np.array([0.1, 1.0, 10.0])
PANELS = {
    "+IWP2": {
        "predictor": ["ACKR3", "LIN7A", "MESP1", "SALL1"],
        "canonical": ["COL3A1", "MESP1", "NANOG", "NKX2-5", "TBXT"],
    },
    "-IWP2": {
        "predictor": ["DUSP5", "JAG1", "RHOBTB3", "ROBO3"],
        "canonical": ["ISL1", "NKX2-6", "POU5F1", "TBXT"],
    },
    "+INS": {
        "predictor": ["HRC", "RHOBTB3", "S100A10", "SLC2A1"],
        "canonical_no_tnnt2": ["ISL1", "MESP1", "NANOG", "NKX2-5", "POU5F1"],
        "canonical_with_tnnt2": ["EOMES", "ISL1", "NKX2-5", "POU5F1", "TNNT2"],
    },
}
LABELS = {
    "predictor": "Predictor genes",
    "canonical": "Canonical genes",
    "canonical_no_tnnt2": "Canonical genes",
    "canonical_with_tnnt2": "Canonical genes + TNNT2",
}
STAGE_SLUGS = {"+IWP2": "plus_iwp2", "-IWP2": "minus_iwp2", "+INS": "plus_ins"}
TABLE_NAMES = ("predictions", "performance", "comparison")


def stage_data(data, stage):
    return data.loc[data["stage"].eq(stage)].sort_values("sample_names").reset_index(drop=True)


def summarize(predictions):
    rows = []
    for (stage, panel), group in predictions.groupby(["stage", "panel"], sort=False):
        observed, predicted = group["observed_ctnt"], group["predicted_ctnt"]
        rows.append({
            "stage": stage,
            "panel": panel,
            "n": len(group),
            "n_genes": len(PANELS[stage][panel]),
            "mae": mean_absolute_error(observed, predicted),
            "spearman_rho": spearmanr(observed, predicted).statistic,
            "mean_baseline_mae": mean_absolute_error(observed, group["baseline_mean_prediction"]),
        })
    performance = pd.DataFrame(rows)
    predictor_mae = performance.loc[performance["panel"].eq("predictor")].set_index("stage")["mae"]
    comparison = performance.loc[
        performance["panel"].ne("predictor"), ["stage", "panel", "mae"]
    ].rename(columns={"mae": "canonical_mae"})
    comparison.insert(2, "predictor_mae", comparison["stage"].map(predictor_mae))
    comparison["canonical_minus_predictor_mae"] = comparison["canonical_mae"] - comparison["predictor_mae"]
    return performance, comparison.reset_index(drop=True)


def save_results(predictions, output, scope=None):
    tables = (predictions, *summarize(predictions))
    output.mkdir(parents=True, exist_ok=True)
    for name, table in zip(TABLE_NAMES, tables):
        if scope is not None:
            table["analysis_scope"] = scope
        table.to_csv(output / f"{name}.csv", index=False)
    print(tables[-1].round(3).to_string(index=False))
    print(f"Saved results to {output}.")
    return tables
