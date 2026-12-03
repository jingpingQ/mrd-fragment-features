#!/usr/bin/env python3
"""Fit matched normal fragment proportions or write candidate length features."""

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from candidate_io import input_rows, match_reference, samples


def counts(directory):
    records = {}
    for row in input_rows(directory / "length_counts.tsv"):
        key = (row["region"], row["chrom"], row["start0"], row["end0"])
        exposure, short, long = map(int, (row["callable_bases"], row["short"], row["long"]))
        if key in records or min(exposure, short, long) < 0 or (exposure == 0 and short + long):
            raise ValueError(f"Invalid counts for {key} in {directory}")
        records[key] = (row["group"], exposure, short, long)
    return records


def fit(selected, min_fragments, min_normals, prior_fragments):
    references = {}
    site_proportions = defaultdict(lambda: defaultdict(list))
    normal_region_proportions = defaultdict(lambda: defaultdict(list))
    layouts = {}
    for sample, (domain, geometry, directory) in selected.items():
        reference = references.setdefault(domain, {"geometry": geometry, "training_aliases": []})
        if geometry != reference["geometry"]:
            raise ValueError(f"{sample}: inconsistent extraction settings within {domain}")
        reference["training_aliases"].append(sample)
        records = counts(directory)
        layout = {key: row[:2] for key, row in records.items()}
        if domain in layouts and layouts[domain] != layout:
            raise ValueError(f"{sample}: region coordinates differ within {domain}")
        layouts[domain] = layout
        totals = defaultdict(lambda: [0, 0])
        for key, (_, exposure, short, long) in records.items():
            if exposure > 0:
                totals[key[0]][0] += short
                totals[key[0]][1] += long
            depth = short + long
            if depth >= min_fragments:
                site_proportions[domain][key].append((short, depth))
        for region, (short, long) in totals.items():
            if short + long:
                normal_region_proportions[domain][region].append((short + .5) / (short + long + 1))
    for domain, reference in references.items():
        if len(reference["training_aliases"]) < min_normals:
            raise ValueError(f"{domain}: fewer than {min_normals} matched training normals")
        baselines = {region: median(values) for region, values in normal_region_proportions[domain].items()}
        reference["sites"] = [(*key, *layouts[domain][key], len(values), median(
            (short + prior_fragments * baselines[key[0]]) / (depth + prior_fragments) for short, depth in values))
            for key, values in sorted(site_proportions[domain].items()) if len(values) >= min_normals]
        if not reference["sites"]:
            raise ValueError(f"{domain}: no loci met the training-normal support requirement")
    return references


def ratio_features(records, reference, min_fragments, prior_fragments):
    # Use the same coordinates for observed and expected counts. Zero-read windows
    # contribute zero molecules without invalidating their entire group.
    totals = defaultdict(lambda: [0, 0, 0, 0., 0, 0])
    for region, chrom, start, end, group, exposure, _, proportion in reference["sites"]:
        observed_group, observed_exposure, short, long = records[(region, chrom, start, end)]
        if observed_group != group or observed_exposure != exposure:
            raise ValueError(f"Observed layout differs at {region}/{chrom}:{start}-{end}")
        n = short + long
        for name in ("all", group) if group else ("all",):
            value = totals[(region, name)]
            value[4] += exposure
            if n >= min_fragments or (region == "offtarget" and n > 0):
                value[0] += short
                value[1] += long
                value[2] += 1
                value[3] += n * proportion
                value[5] += exposure
    for (region, group), (short, long, sites, expected, callable_bases, covered_bases) in sorted(totals.items()):
        n = short + long
        p_expected = expected / n if n else None
        p_observed = (short + prior_fragments * p_expected) / (n + prior_fragments) if n else None
        delta = (math.log((short + prior_fragments * p_expected) / (long + prior_fragments * (1 - p_expected)))
                 - math.log(p_expected / (1 - p_expected))) if n >= min_fragments else "NA"
        exposure = callable_bases if region == "offtarget" else covered_bases
        # The matched-reference offset and both density tracks remain available for QC.
        yield (region, group, short, long, sites, callable_bases, covered_bases,
               p_observed if p_observed is not None else "NA", p_expected if p_expected is not None else "NA", delta,
               1e6 * short / exposure if exposure else "NA",
               1e6 * long / exposure if exposure else "NA")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run", "manifest", "reference"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--fit", action="store_true", help="use a manifest containing training normals only")
    parser.add_argument("--output", type=Path, help="write a long-form feature TSV when applying a reference")
    parser.add_argument("--min-fragments", type=int, default=10)
    parser.add_argument("--min-normals", type=int, default=3)
    parser.add_argument("--prior-fragments", type=float, default=10.)
    args = parser.parse_args()
    if args.fit == bool(args.output):
        parser.error("use --fit to build the reference or --output to apply it")
    if args.min_fragments < 1 or args.min_normals < 2 or not math.isfinite(args.prior_fragments) or args.prior_fragments <= 0:
        parser.error("require positive fragment counts and prior, and at least two training normals")
    selected = samples(args.run, args.manifest)
    if args.fit:
        reference = {"version": 1, "min_fragments": args.min_fragments, "prior_fragments": args.prior_fragments,
                     "domains": fit(selected, args.min_fragments, args.min_normals, args.prior_fragments)}
        with args.reference.open("x") as handle:
            json.dump(reference, handle)
        return
    reference = json.loads(args.reference.read_text())
    if reference.get("version") != 1:
        raise ValueError("Unsupported fragment-ratio reference version")
    training = {sample for ref in reference["domains"].values() for sample in ref["training_aliases"]}
    output = []
    for sample, (domain, geometry, directory) in selected.items():
        if sample in training:
            raise ValueError(f"{sample}: evaluation alias is in the training-normal reference")
        domain_reference = reference["domains"][domain]
        match_reference(sample, geometry, domain_reference)
        output.extend((sample, *row) for row in ratio_features(
            counts(directory), domain_reference, reference["min_fragments"], reference["prior_fragments"]))
    with args.output.open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("sample", "region", "group", "short", "long", "covered_sites", "callable_bases",
                         "covered_bases", "short_fraction", "expected_short_fraction", "log_short_long_residual",
                         "short_per_mb", "long_per_mb"))
        writer.writerows(output)


if __name__ == "__main__":
    main()
