#!/usr/bin/env python3
"""Check final receipts and compare regenerated mathematical data with the input.

This is an integrity/assembly check, not a substitute for the source audits or
the exhaustive generators. Run without -O after all generators have finished.
"""
from pathlib import Path
import gzip
import hashlib
import json
from fractions import Fraction
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parents[2]
SOURCE = PROJECT / "research/eccentric-annuli/2026-10-18-eccentric-proof-simplification/verification"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(directory, name):
    return json.loads((ROOT / directory / name).read_text())


def main():
    assert __debug__
    manifest = []
    for line in (SOURCE / "MANIFEST.sha256").read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        checksum, name = line.split(maxsplit=1)
        name = name.lstrip("*")
        assert sha(SOURCE / name) == checksum, name
        manifest.append(name)
    assert len(manifest) == 71
    main_source = SOURCE.parent / "eccentric_annuli_simplified.tex"
    assert sha(main_source) == "cba9bc4dedfb5d2dd03ee259cd72cba8535d121915b00f484e544a23dde2e272"
    disk = read("disk-compact", "completion.json")
    assert disk["status"] == "pass" and disk["original_sources_unchanged"]
    for name, checksum in disk["files"].items():
        assert sha(ROOT / "disk-compact" / name) == checksum, name
    phase = read("phase-reflection", "phase-result.json")
    reflection = read("phase-reflection", "reflection-result.json")
    assert phase["status"] == reflection["status"] == "pass"
    assert phase["cells"] == 13816 and reflection["cells"] == 30720
    low = read("operator-audit", "low_exact_replay.json")
    assert low["status"] == "passed"
    assert low["counts"] == {"disk": 716, "phase": 322}
    assert low["exact_phase_lift_comparisons"] == 90484
    rectangle = read("disk-compact", "certification_rectangles_20_200_slope_3-5_summary.json")
    assert rectangle["total"] == 1138336 and rectangle["anchor_count"] == 1505
    replay = (ROOT / "disk-compact/rectangle_recompute.log").read_text()
    assert "PASS all directed MPFR circle enclosures 1505 anchors" in replay
    assert "'all_correlations_recomputed': True" in replay
    comparisons = {}
    for directory in ("disk-compact", "phase-reflection"):
        for fresh in sorted((ROOT / directory).iterdir()):
            original = SOURCE / fresh.name
            if not original.is_file() or fresh.suffix not in (".gz", ".npz", ".jsonl", ".csv"):
                continue
            entry = {"original_sha256": sha(original), "regenerated_sha256": sha(fresh)}
            if fresh.suffix == ".gz":
                a, b = gzip.decompress(original.read_bytes()), gzip.decompress(fresh.read_bytes())
                entry.update(comparison="uncompressed bytes", equal=a == b,
                             original_data_sha256=hashlib.sha256(a).hexdigest(),
                             regenerated_data_sha256=hashlib.sha256(b).hexdigest())
            elif fresh.suffix == ".jsonl":
                a = [json.loads(line) for line in original.read_text().splitlines()]
                b = [json.loads(line) for line in fresh.read_text().splitlines()]
                assert len(a) == len(b) == 1038
                differences, largest_changes = {}, {}
                for x, y in zip(a, b):
                    assert x.keys() == y.keys()
                    for key in x:
                        if x[key] != y[key]:
                            assert key in ("margin_lower", "excess_upper")
                            differences[key] = differences.get(key, 0) + 1
                            delta = abs(Fraction(x[key]) - Fraction(y[key]))
                            largest_changes[key] = max(largest_changes.get(key, Fraction(0)), delta)
                entry.update(comparison="bytes and parsed anchor fields", equal=original.read_bytes() == fresh.read_bytes(),
                             same_anchors_geometry_and_methods=True, changed_fields=differences,
                             largest_absolute_changes={k: str(v) for k, v in largest_changes.items()},
                             largest_absolute_changes_approx={k: float(v) for k, v in largest_changes.items()})
            elif fresh.suffix == ".npz":
                with np.load(original) as a, np.load(fresh) as b:
                    assert set(a.files) == set(b.files)
                    differences = [key for key in a.files if not np.array_equal(a[key], b[key])]
                    entry.update(comparison="all named arrays", equal=not differences,
                                 arrays=len(a.files), differing_arrays=differences)
            else:
                entry.update(comparison="bytes", equal=original.read_bytes() == fresh.read_bytes())
            comparisons[f"{directory}/{fresh.name}"] = entry
    assert len(comparisons) == 10, sorted(comparisons)
    report = {
        "status": "pass", "original_manifest_entries_verified": len(manifest),
        "maintained_source_sha256": sha(main_source),
        "disk_audit": read("disk-compact", "regenerated_disk_audit.json"),
        "phase_cells": phase["cells"], "reflection_cells": reflection["cells"],
        "rectangle_cells": rectangle["total"], "rectangle_anchors": rectangle["anchor_count"],
        "exact_low_anchors": sum(low["counts"].values()),
        "exact_phase_lift_comparisons": low["exact_phase_lift_comparisons"],
        "comparisons": comparisons,
        "comparison_limit": "Identity is provenance evidence; correctness rests on the analytic/source audits and fresh exhaustive acceptance checks.",
    }
    (ROOT / "VERIFICATION.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS all final receipts; original manifest and maintained source unchanged")
    for name, item in comparisons.items():
        print("MATCH" if item["equal"] else "DIFF", name, item["comparison"])


if __name__ == "__main__":
    main()
