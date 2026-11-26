#!/usr/bin/env python3
"""Assemble features in a frozen column order and report family coverage."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


def load_table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def numeric(value):
    return float(value) if value not in ("", "NA", "NaN", "nan") else np.nan


def delfi_features(path):
    rows = [r for r in load_table(path) if r["boundaries"] == "MRD"]
    if len(rows) != 1008:
        raise ValueError(f"Expected exactly 1,008 DELFI windows in {path}")
    result = {}
    for region in ("panel", "offtarget"):
        section = [r for r in rows if r["region"] == region]
        for band in ("short", "long"):
            counts = np.array([numeric(r[f"{band}_gc_corrected"]) for r in section])
            finite = counts[np.isfinite(counts)]
            depth = max(1., float(np.median(np.abs(finite)))) if len(finite) else 1.
            for row, value in zip(section, np.arcsinh(counts / depth)):
                result[f"delfi|{region}|{band}|{row['arm']}.{row['telomere_group']}"] = value
    return result


def cnv_features(directory):
    features = {}
    for region, name, chrom, column in (
        ("panel", "panel.cnr", "chromosome", "log2"),
        ("offtarget", "offtarget.tsv", "chrom", "corrected_log2"),
    ):
        path = directory / name
        if not path.is_file():
            continue
        chromosome = defaultdict(list)
        by_window = defaultdict(list)
        for row in load_table(path):
            c = row[chrom].removeprefix("chr")
            value = numeric(row[column])
            if not np.isfinite(value):
                continue
            chromosome[c].append(value)
            if region == "offtarget":
                by_window[c, int(row["start0"]) // 5_000_000].append(value)
        for c, values in chromosome.items():
            for name, stat in zip(("mean", "median", "std", "lo", "hi"),
                                  (np.mean(values), np.median(values), np.std(values),
                                   *np.quantile(values, (.10, .90)))):
                features[f"cnv|{region}|chr{c}|{name}"] = stat
        for (c, window), values in by_window.items():
            features[f"cnv|offtarget|bin|{c}.{window}"] = np.median(values)
    return features


def assemble_directory(directory):
    features = delfi_features(directory / "canonical_delfi/delfi_50x100kb_pilot.tsv")
    path = directory / "elpis_single_644_pilot.npz"
    if path.is_file():
        with np.load(path, allow_pickle=False) as archive:
            if archive["values"].shape != (2, 644) or len(set(archive["names"])) != 644:
                raise ValueError(f"Invalid single-end block in {path}")
            for region, vector in zip(archive["regions"], archive["values"]):
                for key, value in zip(archive["names"], vector):
                    features[f"single|{region}|{key}"] = value
    for r in load_table(directory / "elp_pair_harmonic.tsv"):
        if r["length"] == "150-220":
            features[f"harmonic|{r['region']}|{r['channel']}"] = numeric(r["amplitude"])
    features.update(cnv_features(directory / "cnv/primary_150_220"))
    return features


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run", "schema", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    columns = json.loads(args.schema.read_text())
    if len(columns) != 4140 or len(set(columns)) != 4140:
        raise ValueError("Expected the frozen ordered 4,140 unique feature columns")
    groups = np.asarray([name.split("|", 1)[0] for name in columns])
    samples = [item["sample"] for item in json.loads((args.run / "run-summary.json").read_text())
               if item["status"] == "complete"]
    if not samples:
        raise ValueError("No completed sample to assemble")
    matrix = np.full((len(samples), len(columns)), np.nan, dtype=np.float32)
    positions = {key: i for i, key in enumerate(columns)}
    coverage = []
    for i, sample in enumerate(samples):
        values = assemble_directory(args.run / "results" / sample)
        for key, value in values.items():
            if key in positions:
                matrix[i, positions[key]] = value
        coverage.append({"sample": sample,
                         **{name: int(np.isfinite(matrix[i, groups == name]).sum()) for name in set(groups)}})
    with args.output.open("wb") as handle:
        np.savez_compressed(handle, samples=samples, columns=columns, values=matrix)
    report = {"shape": list(matrix.shape), "expected_columns": dict(Counter(groups)), "coverage": coverage}
    args.output.with_suffix(".coverage.json").write_text(json.dumps(report, indent=2) + "\n")
    print("Assembled", matrix.shape, "in frozen feature order")


if __name__ == "__main__":
    main()
