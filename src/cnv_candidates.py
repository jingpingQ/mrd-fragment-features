"""Prepare and normalize CNV length comparisons with matched training normals."""

import csv
import hashlib
import json
import math
import os
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from candidate_io import input_rows, match_reference, samples

BANDS = {"short": ("100_149",), "long": ("150_220",), "pooled_100_220": ("100_149", "150_220")}
CNV_COLUMNS = ("chromosome", "start", "end", "gene", "log2", "depth")
FEATURE_COLUMNS = ("band", "region", "chrom", "window", "statistic", "value", "bins")


def run_command(command, env, log):
    with log.open("a") as handle:
        result = subprocess.run(command, env=env, stdout=handle, stderr=subprocess.STDOUT)
    if result.returncode:
        details = "\n".join(log.read_text(errors="replace").splitlines()[-12:])
        raise RuntimeError(f"{command[0]} failed with exit code {result.returncode}\n{details}")


def write_inputs(directory, parent, keys, bands, min_callable_fraction, sample, fitting=False):
    starts = {(int(row["chrom"]), int(row["start0"])): row
              for row in input_rows(parent / "offtarget_readstarts.tsv")}
    wig = directory / f"{sample}.wig"
    eligible = set()
    with wig.open("w") as handle:
        for chrom, start in keys:
            if start == 0:
                handle.write(f"fixedStep chrom={chrom} start=1 step=1000000 span=1000000\n")
            row = starts[chrom, start]
            callable_bases, end = int(row["callable_bases"]), int(row["end0"])
            reads = sum(int(row[f"readstarts_{band}"]) for band in bands)
            if callable_bases >= min_callable_fraction * (end - start) and reads > 0:
                eligible.add((chrom, start))
                handle.write(f"{1_000_000 * reads / callable_bases:.12g}\n")
            else:
                handle.write("0\n")

    target = directory / f"{sample}.targetcoverage.cnn"
    with target.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(CNV_COLUMNS)
        for row in input_rows(parent / "panel_depth.tsv"):
            chrom, start, end = (row[key] for key in ("chrom", "start0", "end0"))
            bases = sum(int(row[f"aligned_bases_{band}"]) for band in bands)
            depth = bases / int(row["callable_bases"])
            # CNVkit reference construction expects the same coordinates in every normal.
            if depth or fitting:
                writer.writerow((chrom, start, end, f"bait_{chrom}_{start}_{end}", math.log2(depth) if depth else -20, depth))
    return target, wig, eligible


def cnv_summary(directory, band, eligible):
    chromosome = defaultdict(list)
    by_window = defaultdict(list)
    for row in input_rows(directory / "panel.cnr"):
        chrom = int(row["chromosome"].removeprefix("chr"))
        value, depth, weight = map(float, (row["log2"], row["depth"], row["weight"]))
        if depth > 0 and weight > 0 and math.isfinite(value) and math.isfinite(weight):
            chromosome["panel", chrom].append((value, weight))
    valid_offtarget = []
    for row in input_rows(directory / "offtarget.tsv"):
        chrom, start = int(row["chrom"].removeprefix("chr")), int(row["start0"])
        value = float(row["corrected_log2"]) if row["corrected_log2"] not in ("NA", "") else math.nan
        if (chrom, start) in eligible and math.isfinite(value):
            chromosome["offtarget", chrom].append((value, 1.))
            by_window[chrom, start // 5_000_000].append(value)
            valid_offtarget.append(row)
    # Mask low-callable or empty bins in the published per-bin output as well.
    with (directory / "offtarget.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=("chrom", "start0", "end0", "corrected_log2"))
        writer.writeheader()
        writer.writerows(valid_offtarget)
    for (region, chrom), rows in sorted(chromosome.items()):
        values, weights = np.asarray(rows).T
        center = np.average(values, weights=weights)
        rms = np.sqrt(np.average((values - center) ** 2, weights=weights))
        lo, med, hi = np.quantile(values, (.10, .50, .90))
        for statistic, value in zip(("mean", "std", "p10", "median", "p90"), (center, rms, lo, med, hi)):
            yield band, region, chrom, "", statistic, value, len(values)
    for (chrom, window), values in sorted(by_window.items()):
        yield band, "offtarget", chrom, window, "median", np.median(values), len(values)


def run_candidates(args, keys):
    selected = samples(args.run, args.manifest)
    references = args.reference_dir.resolve()
    bin_dir = (args.runtime / "bin").resolve()
    method_ref = (args.resources / "method_ref").resolve()
    seq_files = ("gc_hg19_1000kb.wig", "map_hg19_1000kb.wig", "GRCh37.p13_centromere_UCSC-gapTable.txt")
    hashes = {name: hashlib.sha256((method_ref / name).read_bytes()).hexdigest() for name in seq_files}
    env = {**os.environ, "PATH": os.pathsep.join((str(bin_dir), os.environ["PATH"])),
           "CONDA_PREFIX": str(bin_dir.parent)}
    env.pop("LD_LIBRARY_PATH", None)
    cnvkit = bin_dir / "cnvkit.py"
    ichor = (bin_dir / "Rscript", "--vanilla", Path(__file__).with_name("cnv_frozen_offtarget.R"), method_ref)

    if args.build_reference:
        if references.exists():
            raise FileExistsError(references)
        by_domain = defaultdict(dict)
        for sample, (domain, geometry, directory) in selected.items():
            by_domain[domain][sample] = (geometry, directory)
        settings = {"version": 1, "min_callable_fraction": args.min_callable_fraction, "min_normals": args.min_normals,
                    "reference_sha256": hashes, "domains": {}}
        with tempfile.TemporaryDirectory(dir=references.parent, prefix=".cnv-reference-") as temp:
            staging = Path(temp) / "reference"
            staging.mkdir()
            for domain, normals in sorted(by_domain.items()):
                geometry = next(iter(normals.values()))[0]
                if len(normals) < args.min_normals or any(item[0] != geometry for item in normals.values()):
                    raise ValueError(f"{domain}: need {args.min_normals} training normals with matching extraction settings")
                settings["domains"][domain] = {"geometry": geometry, "training_aliases": sorted(normals)}
                for name, bands in BANDS.items():
                    working = Path(temp) / f"{domain}_{name}"
                    working.mkdir()
                    bin_ref = staging / domain / name
                    bin_ref.mkdir(parents=True)
                    inputs = [write_inputs(working, directory, keys, bands, args.min_callable_fraction, sample, fitting=True)
                              for sample, (_, directory) in normals.items()]
                    wig_list = working / "normals.txt"
                    wig_list.write_text("".join(f"{wig}\n" for _, wig, _ in inputs))
                    log = bin_ref / "reference.log"
                    run_command([cnvkit, "reference", *(target for target, _, _ in inputs),
                                 "-f", method_ref / "hs37d5.fa", "-o", bin_ref / "panel.cnn"], env, log)
                    run_command([*ichor, wig_list, "--build-reference", bin_ref / "offtarget.rds", str(args.min_normals)], env, log)
            (staging / "metadata.json").write_text(json.dumps(settings, indent=2) + "\n")
            staging.rename(references)
        return

    metadata = (references / "metadata.json").read_bytes()
    settings = json.loads(metadata)
    if settings.get("version") != 1 or settings["reference_sha256"] != hashes:
        raise ValueError("Candidate CNV reference version or ichorCNA resources do not match")
    training = {sample for ref in settings["domains"].values() for sample in ref["training_aliases"]}
    for sample, (domain, geometry, _) in selected.items():
        if sample in training:
            raise ValueError(f"{sample}: evaluation alias is in the training-normal reference")
        match_reference(sample, geometry, settings["domains"][domain])
    reference_ids = {}
    for domain in sorted({domain for domain, _, _ in selected.values()}):
        digest = hashlib.sha256(metadata)
        for band in BANDS:
            for name in ("panel.cnn", "offtarget.rds"):
                digest.update(hashlib.sha256((references / domain / band / name).read_bytes()).digest())
        reference_ids[domain] = digest.hexdigest()

    def normalize(item):
        sample, (domain, _, directory) = item
        output = directory / "cnv"
        reference_id = reference_ids[domain]
        if output.exists():
            if (output / "reference.sha256").read_text().strip() == reference_id:
                return
            raise FileExistsError(f"{output} contains results from a different reference")
        with tempfile.TemporaryDirectory(dir=directory, prefix=".cnv-") as temp:
            staging = Path(temp) / "output"
            staging.mkdir()
            features = []
            for name, bands in BANDS.items():
                band_dir = staging / name
                band_dir.mkdir()
                target, wig, eligible = write_inputs(band_dir, directory, keys, bands, settings["min_callable_fraction"], sample)
                anti = band_dir / "empty.antitargetcoverage.cnn"
                with anti.open("w", newline="") as handle:
                    csv.writer(handle, delimiter="\t").writerow(CNV_COLUMNS)
                if not eligible or not input_rows(target):
                    raise ValueError(f"{sample} {name}: no usable target or off-target depth")
                ref = references / domain / name
                log = band_dir / "normalization.log"
                run_command([cnvkit, "fix", target, anti, ref / "panel.cnn", "-o", band_dir / "panel.cnr"], env, log)
                run_command([*ichor, wig, ref / "offtarget.rds", band_dir / "offtarget.tsv"], env, log)
                features.extend(cnv_summary(band_dir, name, eligible))
            with (staging / "features.tsv").open("w", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(FEATURE_COLUMNS)
                writer.writerows(features)
            (staging / "reference.sha256").write_text(reference_id + "\n")
            staging.rename(output)

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(normalize, selected.items()))
