"""Match candidate feature samples to their technical domain and extraction settings."""

import csv
import json
import re


def input_rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def platform(value):
    value = value.split("|")[-1].strip().lower()
    if value not in ("t7", "illumina"):
        raise ValueError("Candidate manifests require T7 or Illumina in the tech column")
    return "T7" if value == "t7" else "Illumina"


def samples(run, manifest):
    extracted = {row["sample"]: row for row in json.loads((run / "run-summary.json").read_text())}
    selected = {}
    for row in input_rows(manifest):
        sample = row.get("sample", "")
        status = extracted.get(sample, {})
        if not re.fullmatch(r"[A-Za-z][0-9]{1,9}", sample) or sample in selected:
            raise ValueError(f"Invalid or repeated sample alias {sample}")
        if status.get("status") != "complete" or "candidate_geometry" not in status:
            raise ValueError(f"{sample}: run candidate extraction before fitting or applying a reference")
        panel = row.get("panel")
        tech = platform(row.get("tech", ""))
        if panel not in ("v2", "v3") or panel != status["panel"]:
            raise ValueError(f"{sample}: panel differs from the extraction manifest")
        if status.get("tech") and platform(status["tech"]) != tech:
            raise ValueError(f"{sample}: platform differs from the extraction manifest")
        selected[sample] = (f"{panel}_{tech}", status["candidate_geometry"], run / "results" / sample / "candidates")
    if not selected:
        raise ValueError("The manifest has no samples")
    return selected


def match_reference(sample, geometry, reference):
    if geometry != reference["geometry"]:
        raise ValueError(f"{sample}: reference was built with different candidate extraction settings")
    if sample in reference["training_aliases"]:
        raise ValueError(f"{sample}: evaluation alias is in the training-normal reference")
