#!/usr/bin/env python3
"""Fit matched normal fragment proportions or write candidate length features."""

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import median
from typing import NamedTuple, Union

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from candidate_io import input_rows, match_reference, samples
from ratio_gc import corrected_expectation, gc_for_layout


class RatioRow(NamedTuple):
    region: str
    group: str
    short: int
    long: int
    covered_sites: int
    callable_bases: int
    covered_bases: int
    short_fraction: Union[float, str]
    expected_short_fraction: Union[float, str]
    log_short_long_residual: Union[float, str]
    short_per_mb: Union[float, str]
    long_per_mb: Union[float, str]
    regional_log_ratio_residual: Union[float, str]
    regional_gc_log_ratio_residual: Union[float, str]


@dataclass
class Group:
    short: int = 0
    long: int = 0
    sites: int = 0
    expected_short: float = 0.
    callable_bases: int = 0
    covered_bases: int = 0
    gc_expected_short: float = 0.

    def residual(self, prior, minimum, gc=False):
        depth = self.short + self.long
        if depth < minimum:
            return "NA"
        expected = (self.gc_expected_short if gc else self.expected_short) / depth
        return (math.log((self.short + prior * expected) / (self.long + prior * (1 - expected)))
                - math.log(expected / (1 - expected)))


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


def ratio_features(records, reference, min_fragments, prior_fragments, gc=None):
    # Retain unsupported groups so the feature columns are stable across normal folds.
    totals = defaultdict(Group)
    for (region, *_), (group, _, _, _) in records.items():
        totals.setdefault((region, "all"), Group())
        if group:
            totals.setdefault((region, group), Group())
    sites_by_region = defaultdict(list)
    for region, chrom, start, end, group, exposure, _, proportion in reference["sites"]:
        key = (region, chrom, start, end)
        observed_group, observed_exposure, short, long = records[key]
        if observed_group != group or observed_exposure != exposure:
            raise ValueError(f"Observed layout differs at {region}/{chrom}:{start}-{end}")
        sites_by_region[region].append((key, group, exposure, short, long, proportion))
    adjusted_regions = set()
    for region, sites in sites_by_region.items():
        adjusted = None
        if gc is not None:
            s, l, p = (np.asarray(values) for values in zip(*(row[3:] for row in sites)))
            if region == "panel":
                enough = (s + l) >= min_fragments
                s, l = np.where(enough, s, 0), np.where(enough, l, 0)
            adjusted = corrected_expectation(np.array([gc[row[0]] for row in sites]), s, l, p,
                                             min_fragments, prior_fragments)
            if adjusted is not None:
                adjusted_regions.add(region)
        for index, (_, group, exposure, short, long, proportion) in enumerate(sites):
            n = short + long
            for name in ("all", group) if group else ("all",):
                value = totals[region, name]
                value.callable_bases += exposure
                if n >= min_fragments or (region == "offtarget" and n > 0):
                    value.short += short
                    value.long += long
                    value.sites += 1
                    value.expected_short += n * proportion
                    value.covered_bases += exposure
                    if adjusted is not None:
                        value.gc_expected_short += n * adjusted[index]
    for (region, group), value in sorted(totals.items()):
        n = value.short + value.long
        p_expected = value.expected_short / n if n else None
        p_observed = (value.short + prior_fragments * p_expected) / (n + prior_fragments) if n else None
        delta = value.residual(prior_fragments, min_fragments)
        baseline = totals[region, "all"].residual(prior_fragments, min_fragments)
        exposure = value.callable_bases if region == "offtarget" else value.covered_bases
        centered = delta - baseline if group != "all" and delta != "NA" else "NA"
        gc_centered = (value.residual(prior_fragments, min_fragments, gc=True) - baseline
                       if centered != "NA" and region in adjusted_regions else "NA")
        yield RatioRow(region, group, value.short, value.long, value.sites, value.callable_bases, value.covered_bases,
                       p_observed if p_observed is not None else "NA", p_expected if p_expected is not None else "NA", delta,
                       1e6 * value.short / exposure if exposure else "NA",
                       1e6 * value.long / exposure if exposure else "NA", centered, gc_centered)


def matrix_features(rows, include_gc):
    features = {}
    for row in rows:
        region, group = row.region, row.group
        if group == "all":
            features[f"fragment_ratio|global|{region}"] = row.log_short_long_residual
        else:
            features[f"fragment_ratio|regional|{region}|{group}"] = row.regional_log_ratio_residual
            if include_gc:
                features[f"fragment_ratio|regional_gc|{region}|{group}"] = row.regional_gc_log_ratio_residual
    return features


def matrix_columns(path, settings, features):
    if path is None:
        return sorted({column for sample in features.values() for column in sample})
    schema = json.loads(path.read_text())
    if schema.get("version") != 1 or schema.get("settings") != settings:
        raise ValueError("Matrix schema version or feature options do not match")
    columns = schema.get("columns")
    prefixes = ["fragment_ratio|global|", "fragment_ratio|regional|"]
    if settings["gc"]:
        prefixes.append("fragment_ratio|regional_gc|")
    if settings["cnv"]:
        prefixes.append("cnv_candidate|")
    if (not isinstance(columns, list) or not columns or
            any(not isinstance(column, str) or not column.startswith(tuple(prefixes)) for column in columns) or
            len(columns) != len(set(columns))):
        raise ValueError("Invalid matrix schema columns")
    return columns


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run", "manifest", "reference"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--fit", action="store_true", help="use a manifest containing training normals only")
    parser.add_argument("--output", type=Path, help="write a long-form feature TSV when applying a reference")
    parser.add_argument("--min-fragments", type=int, default=10)
    parser.add_argument("--min-normals", type=int, default=10)
    parser.add_argument("--prior-fragments", type=float, default=10.)
    parser.add_argument("--gc-fasta", type=Path, help="apply within-sample GC adjustment using this indexed FASTA")
    parser.add_argument("--resources", type=Path, help="original extraction resources for callable GC")
    parser.add_argument("--matrix", type=Path, help="also export one row per sample with modeling features only")
    parser.add_argument("--include-cnv", action="store_true", help="also include normalized candidate CNV in the matrix")
    schema = parser.add_mutually_exclusive_group()
    schema.add_argument("--write-matrix-schema", type=Path, help="save the training matrix column order")
    schema.add_argument("--matrix-schema", type=Path, help="apply the saved training matrix column order")
    args = parser.parse_args()
    if args.fit == bool(args.output):
        parser.error("use --fit to build the reference or --output to apply it")
    if bool(args.gc_fasta) != bool(args.resources) or (args.fit and (args.gc_fasta or args.matrix)):
        parser.error("--gc-fasta and --resources are paired, and GC and matrix options apply only when scoring")
    if (args.include_cnv or args.matrix_schema or args.write_matrix_schema) and not args.matrix:
        parser.error("CNV and matrix schema options require --matrix")
    destinations = [path.resolve() for path in (args.output, args.matrix, args.write_matrix_schema) if path]
    if len(destinations) != len(set(destinations)) or any(path.exists() for path in destinations):
        parser.error("choose distinct new files for output, matrix and schema")
    if args.min_fragments < 1 or args.min_normals < 2 or not math.isfinite(args.prior_fragments) or args.prior_fragments <= 0:
        parser.error("require positive fragment counts and prior, and at least two training normals")
    selected = samples(args.run, args.manifest)
    if args.fit:
        reference = {"version": 1, "min_fragments": args.min_fragments, "min_normals": args.min_normals,
                     "prior_fragments": args.prior_fragments,
                     "domains": fit(selected, args.min_fragments, args.min_normals, args.prior_fragments)}
        with args.reference.open("x") as handle:
            json.dump(reference, handle)
        return
    reference = json.loads(args.reference.read_text())
    if reference.get("version") != 1:
        raise ValueError("Unsupported fragment-ratio reference version")
    training = {sample for ref in reference["domains"].values() for sample in ref["training_aliases"]}
    output = []
    matrix = {}
    callable_gc = {}
    for sample, (domain, geometry, directory) in selected.items():
        if sample in training:
            raise ValueError(f"{sample}: evaluation alias is in the training-normal reference")
        domain_reference = reference["domains"][domain]
        match_reference(sample, geometry, domain_reference)
        if args.gc_fasta and domain not in callable_gc:
            callable_gc[domain] = gc_for_layout(args.gc_fasta, args.resources, domain.split("_", 1)[0],
                                                geometry, domain_reference["sites"])
        rows = list(ratio_features(counts(directory), domain_reference, reference["min_fragments"],
                                   reference["prior_fragments"], callable_gc.get(domain)))
        output.extend((sample, *row) for row in rows)
        if args.matrix:
            features = matrix_features(rows, bool(args.gc_fasta))
            if args.include_cnv:
                for row in input_rows(directory / "cnv/features.tsv"):
                    key = "|".join(("cnv_candidate", row["band"], row["region"], row["chrom"],
                                    row["window"] or "chromosome", row["statistic"]))
                    if key in features:
                        raise ValueError(f"{sample}: duplicate candidate CNV field {key}")
                    features[key] = row["value"]
            matrix[sample] = features
    settings = {"gc": bool(args.gc_fasta), "cnv": args.include_cnv}
    columns = matrix_columns(args.matrix_schema, settings, matrix) if args.matrix else []
    if args.matrix and not columns:
        raise ValueError("No candidate feature columns are available")
    with args.output.open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("sample", *RatioRow._fields))
        writer.writerows(output)
    if args.matrix:
        with args.matrix.open("x", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(("sample", *columns))
            for sample, features in matrix.items():
                writer.writerow((sample, *(features.get(column, "NA") for column in columns)))
    if args.write_matrix_schema:
        with args.write_matrix_schema.open("x") as handle:
            json.dump({"version": 1, "settings": settings, "columns": columns}, handle, indent=2)
            handle.write("\n")


if __name__ == "__main__":
    main()
