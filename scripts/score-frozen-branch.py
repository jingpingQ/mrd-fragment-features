#!/usr/bin/env python3
"""Score the frozen new-feature branch from its numeric model archive."""

import argparse
import csv
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("features", "model", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    with np.load(args.features, allow_pickle=False) as features, np.load(
        args.model, allow_pickle=False
    ) as model:
        columns = features["columns"]
        samples = features["samples"]
        values = features["values"]
        if not np.array_equal(columns, model["columns"]):
            raise ValueError("Feature columns do not match the frozen model order")
        if values.shape != (len(samples), len(columns)) or len(set(samples)) != len(samples):
            raise ValueError("Invalid sample matrix or duplicate sample aliases")
        valid = model["valid"]
        if valid.shape != columns.shape or valid.dtype != np.dtype(bool) or not valid.any():
            raise ValueError("Invalid frozen column mask")
        values = values[:, valid].astype(np.float64)
        observed = np.isfinite(values)
        if not observed.any(axis=1).all():
            raise ValueError("At least one sample has no observed model features")
        values = np.where(observed, values, model["impute"])
        values = np.clip((values - model["mean"]) / model["scale"], -7., 7.)
        projection = (values - model["pca_mean"]) @ model["pca_components"].T
        logits = projection @ model["coef"].reshape(-1) + model["intercept"]
        if not np.isfinite(logits).all():
            raise ValueError("Frozen model generated a non-finite score")
        scores = np.exp(-np.logaddexp(0., -logits))
    with args.output.open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("sample", "branch_score", "observed_model_features"))
        writer.writerows(zip(samples, scores, observed.sum(axis=1)))


if __name__ == "__main__":
    main()
