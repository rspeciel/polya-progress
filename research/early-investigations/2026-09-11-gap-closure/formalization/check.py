#!/usr/bin/env python3
"""Recheck Elimination and CrossingDensity against prepared pinned dependencies.

This script downloads nothing and deletes nothing. It writes verification logs
beside itself and allows Lake to update build products in the supplied project.
"""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--lake", type=Path, required=True)
    parser.add_argument("--full-project", action="store_true",
                        help="Build the current entry and audit the retained cohort of 99 declarations.")
    args = parser.parse_args()
    project = args.project.resolve()
    lake = args.lake.resolve()
    out = Path(__file__).resolve().parent
    lean_root = out.parents[3] / "lean"
    source = lean_root / "Polya" / "Elimination.lean"
    project_source = project / "Polya" / "Elimination.lean"
    if source.read_bytes() != project_source.read_bytes():
        raise SystemExit("The prepared project does not contain the delivered source.")
    crossing_source = lean_root / "Polya" / "CrossingDensity.lean"
    if crossing_source.read_bytes() != (project / "Polya/CrossingDensity.lean").read_bytes():
        raise SystemExit("The prepared project does not contain CrossingDensity.")

    def run(label, command):
        log = out / (label + ".txt")
        with log.open("w") as stream:
            result = subprocess.run(command, cwd=project, text=True,
                                    stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit(f"{label} failed; see {out / (label + '.txt')}")
        return log.read_text()

    compiler = run("compiler", [str(lake), "env", "lean", "--version"])
    if "version 4.29.1," not in compiler:
        raise SystemExit("Unexpected Lean version.")
    revision = subprocess.check_output(
        ["git", "-C", str(project / ".lake/packages/mathlib"), "rev-parse", "HEAD"],
        text=True).strip()
    expected_revision = "5e932f97dd25535344f80f9dd8da3aab83df0fe6"
    if revision != expected_revision:
        raise SystemExit("Unexpected mathlib revision.")
    tracked_changes = subprocess.check_output(
        ["git", "-C", str(project / ".lake/packages/mathlib"),
         "status", "--porcelain", "--untracked-files=no"], text=True)
    if tracked_changes:
        raise SystemExit("The prepared mathlib checkout has tracked changes.")
    fresh = run("fresh-check", [str(lake), "env", "lean", "Polya/Elimination.lean"])
    crossing_fresh = run("crossing-fresh-check", [str(lake), "env", "lean", "Polya/CrossingDensity.lean"])
    build = run("build", [str(lake), "build", "Polya.CrossingDensity"])
    if any("warning:" in log for log in [fresh, crossing_fresh, build]):
        raise SystemExit("Unexpected warning; inspect the check logs.")
    axioms = run("axioms", [str(lake), "env", "lean", str(out / "AxiomAudit.lean")])
    names = ["Elimination." + name for name in
             re.findall(r"^theorem (\w+)", source.read_text(), flags=re.MULTILINE)]
    names += ["CrossingDensity." + name for name in
              re.findall(r"^theorem (\w+)", crossing_source.read_text(), flags=re.MULTILINE)]
    inspected = re.findall(r"'Polya\.([^']+)' depends on axioms:", axioms)
    if names != inspected:
        raise SystemExit("Axiom audit does not cover every theorem in declaration order.")
    dependencies = set()
    for group in re.findall(r"depends on axioms: \[([^]]*)\]", axioms):
        dependencies.update(x.strip() for x in group.split(",") if x.strip())
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    if not dependencies <= allowed:
        raise SystemExit(f"Unexpected axiom dependencies: {dependencies - allowed}")
    record = {
        "status": "PASS",
        "lean": compiler.strip(),
        "mathlib_revision": revision,
        "mathlib_tracked_tree": "clean",
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "crossing_source_sha256": hashlib.sha256(crossing_source.read_bytes()).hexdigest(),
        "theorem_count": len(names),
        "theorems": names,
        "axiom_dependencies": sorted(dependencies),
        "fresh_source_check": "passed without warnings",
        "library_build": "passed without warnings",
        "axiom_audit": "every theorem inspected",
        "scope": "finite matrix density identity, finite weighted frame AVP, and skew radial control; no proof of PlanarDirichletPolya",
    }
    if args.full_project:
        full_build = run("full-build", [str(lake), "build"])
        if "warning:" in full_build:
            raise SystemExit("Unexpected warning in the full project build.")
        full_audit = out / "FullAxiomAudit.lean"
        full_axioms = run("full-axioms", [str(lake), "env", "lean", str(full_audit)])
        full_names = re.findall(r"^#print axioms (\S+)", full_audit.read_text(), re.MULTILINE)
        full_inspected = re.findall(r"'(Polya\.[^']+)' depends on axioms:", full_axioms)
        if full_names != full_inspected or len(full_names) != 99:
            raise SystemExit("Incomplete full-project axiom audit.")
        full_dependencies = set()
        for group in re.findall(r"depends on axioms: \[([^]]*)\]", full_axioms):
            full_dependencies.update(x.strip() for x in group.split(",") if x.strip())
        if not full_dependencies <= allowed:
            raise SystemExit(f"Unexpected full-project axioms: {full_dependencies - allowed}")
        project_root = lean_root.parent
        paths = sorted((lean_root / "Polya").glob("*.lean"))
        paths += [lean_root / name for name in
                  ("Polya.lean", "README.md", "lean-toolchain", "lakefile.toml", "lake-manifest.json")]
        hashes = {}
        for path in paths:
            relative = path.relative_to(project_root).as_posix()
            hashes[relative] = hashlib.sha256(path.read_bytes()).hexdigest()
            if path.name != "README.md":
                prepared_path = project / path.relative_to(lean_root)
                if prepared_path.read_bytes() != path.read_bytes():
                    raise SystemExit(f"Prepared-project source mismatch: {relative}")
        record["full_project"] = {
            "build": "passed without warnings",
            "audited_declarations": len(full_names),
            "proved_theorems": 97,
            "conjecture_proposition_definitions": 2,
            "axiom_dependencies": sorted(full_dependencies),
            "source_sha256": hashes,
            "source_comparison": "Prepared mathematical sources and dependency pins match the current checkout.",
            "audit_scope": "Retained declaration cohort; later theorem additions require the latest full-project checker.",
        }
    (out / "verification.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
