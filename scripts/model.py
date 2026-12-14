from argparse import ArgumentParser
from itertools import combinations, product

import numpy as np
import pandas as pd
from sklearn.kernel_ridge import KernelRidge
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

from common import ALPHAS, GAMMA_MULTIPLIERS, PANELS, ROOT, TABLES, save_results, stage_data

INPUTS = {
    "qpcr": ROOT / "data/qpcr/expression_and_outcomes.csv",
    "strober": ROOT / "data/strober/samples_and_outcomes.csv",
}
CACHE_PATH = TABLES / "strober_rbf/strober_fold_logcpm.csv"
SCOPES = {
    "qpcr": "nested_leave_one_batch_out",
    "strober": "nested_leave_one_line_out_training_fold_TMM",
}


def load_data(dataset):
    return pd.read_csv(INPUTS[dataset], dtype={"cell_line": str}).rename(columns={
        "feeney_stage": "stage", "Percent of Live Cells Expressing TNNT2": "observed_ctnt"})


def load_cache():
    cache = pd.read_csv(CACHE_PATH, dtype={"cell_line": str, "split_id": str})
    return {key: block.set_index("sample_names")
            for key, block in cache.groupby(["stage", "split_id"])}


def build_folds(frame, genes, cache):
    indices = np.arange(len(frame))
    exclusions = [excluded for n in (1, 2) for excluded in combinations(indices, n)]
    if cache is None:
        expression = np.log2(frame[genes].to_numpy(float))
        return {frozenset(excluded): expression for excluded in exclusions}
    folds = {}
    for excluded in exclusions:
        split = ";".join(sorted(frame.loc[list(excluded), "cell_line"]))
        block = cache[(frame["stage"].iloc[0], split)].loc[frame["sample_names"]]
        folds[frozenset(excluded)] = block[genes].to_numpy(float)
    return folds


def prepare_fit(expression, outcomes, train, test):
    scaler = StandardScaler().fit(expression[train])
    mean = outcomes[train].mean()
    return scaler.transform(expression[train]), outcomes[train] - mean, scaler.transform(expression[[test]]), mean


def predict_fit(prepared, alpha, gamma):
    x, y, test, mean = prepared
    model = (Ridge(alpha=alpha, fit_intercept=False) if gamma is None
             else KernelRidge(kernel="rbf", alpha=alpha, gamma=gamma))
    return float(model.fit(x, y).predict(test)[0] + mean)


def nested_loocv(folds, outcomes, model, alphas=ALPHAS, gamma_multipliers=GAMMA_MULTIPLIERS):
    indices = np.arange(len(outcomes))
    n_genes = next(iter(folds.values())).shape[1]
    gammas = gamma_multipliers / n_genes if model == "rbf" else [None]
    rows = []
    for omitted in indices:
        train = indices[indices != omitted]
        inner = [prepare_fit(folds[frozenset((omitted, test))], outcomes, train[train != test], test)
                 for test in train]
        candidates = []
        for alpha, gamma in product(alphas, gammas):
            error = np.mean([abs(predict_fit(fit, alpha, gamma) - outcomes[test])
                             for fit, test in zip(inner, train)])
            candidates.append((error, alpha, gamma))
        _, alpha, gamma = min(candidates, key=lambda candidate: candidate[0])
        outer = prepare_fit(folds[frozenset((omitted,))], outcomes, train, omitted)
        rows.append({
            "observed_ctnt": outcomes[omitted], "predicted_ctnt": predict_fit(outer, alpha, gamma),
            "baseline_mean_prediction": outcomes[train].mean(),
            "selected_alpha": alpha, "selected_gamma": gamma,
        })
    return pd.DataFrame(rows)


def evaluate_panels(data, model, cache):
    predictions = []
    identity = ["sample_names"] + (["cell_line"] if cache is not None else [])
    for stage, panels in PANELS.items():
        frame = stage_data(data, stage)
        for panel, genes in panels.items():
            folds = build_folds(frame, genes, cache)
            output = nested_loocv(folds, frame["observed_ctnt"].to_numpy(float), model)
            output = pd.concat([frame[identity], output], axis=1)
            output.insert(0, "panel", panel)
            output.insert(0, "stage", stage)
            predictions.append(output)
            print(f"Completed {stage}: {panel}", flush=True)
    return pd.concat(predictions, ignore_index=True)


def main(analysis="qpcr_rbf"):
    dataset, model = analysis.split("_")
    data = load_data(dataset)
    cache = load_cache() if dataset == "strober" else None
    return save_results(evaluate_panels(data, model, cache), TABLES / analysis, scope=SCOPES[dataset])


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--analysis", choices=("qpcr_rbf", "qpcr_linear", "strober_rbf"), default="qpcr_rbf")
    main(parser.parse_args().analysis)
