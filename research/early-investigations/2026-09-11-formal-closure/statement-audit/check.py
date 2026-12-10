#!/usr/bin/env python3
"""Freshly compile TrialSpace and audit its exact source and all theorem axioms.

The supplied project must already contain the delivered sources and pinned,
compiled dependencies. This script downloads nothing and changes no source.
It writes logs beside itself and compiler artifacts in that prepared project.
"""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--lake", type=Path, required=True)
    args = parser.parse_args()
    project = args.project.resolve()
    lake = args.lake.resolve()
    out = Path(__file__).resolve().parent
    root = out.parents[3]
    source = root / "lean/Polya/TrialSpace.lean"
    integrated = root / "lean/Polya/IntegratedAVP.lean"
    for src in [source, integrated]:
        prepared = project / "Polya" / src.name
        if src.read_bytes() != prepared.read_bytes():
            raise SystemExit(f"Prepared source differs from delivery: {src.name}")
    text = source.read_text()
    if re.search(r"^\s*(axiom|sorry)\b|:=\s*sorry\b", text, re.MULTILINE):
        raise SystemExit("Unexpected axiom declaration or placeholder.")
    names = ["Polya." + n for n in re.findall(r"^theorem (\S+)", text, re.MULTILINE)]
    audit = out / "AxiomAudit.lean"
    expected = "import Polya.TrialSpace\n\n" + "".join(
        "#print axioms " + n + "\n" for n in names)
    if audit.read_text() != expected:
        raise SystemExit("The axiom audit does not list exactly every delivered theorem.")

    def run(label, command):
        log = out / (label + ".txt")
        with log.open("w") as stream:
            result = subprocess.run(command, cwd=project, text=True, stdout=stream,
                                    stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit(f"{label} failed; inspect {log}.")
        content = log.read_text()
        if "warning:" in content:
            raise SystemExit(f"{label} emitted a warning; inspect {log}.")
        return content

    compiler = run("compiler", [str(lake), "env", "lean", "--version"])
    if "version 4.29.1," not in compiler:
        raise SystemExit("Unexpected Lean version.")
    mathlib = project / ".lake/packages/mathlib"
    revision = subprocess.check_output(
        ["git", "-C", str(mathlib), "rev-parse", "HEAD"], text=True).strip()
    if revision != "5e932f97dd25535344f80f9dd8da3aab83df0fe6":
        raise SystemExit("Unexpected mathlib revision.")
    dirty = subprocess.check_output(
        ["git", "-C", str(mathlib), "status", "--porcelain", "--untracked-files=no"],
        text=True)
    if dirty:
        raise SystemExit("The mathlib tracked tree is not clean.")
    for name in ("lean-toolchain", "lakefile.toml", "lake-manifest.json"):
        if (root / "lean" / name).read_bytes() != (project / name).read_bytes():
            raise SystemExit(f"Prepared-project dependency mismatch: {name}")

    build = project / ".lake/build/lib/lean/Polya"
    build.mkdir(parents=True, exist_ok=True)
    # Recompile the new direct dependency so its source and object match.
    run("integrated-dependency-check", [str(lake), "env", "lean",
        "-o", str(build / "IntegratedAVP.olean"), "Polya/IntegratedAVP.lean"])
    run("fresh-check", [str(lake), "env", "lean",
        "-o", str(build / "TrialSpace.olean"), "Polya/TrialSpace.lean"])
    axioms = run("axioms", [str(lake), "env", "lean", str(audit)])
    inspected = re.findall(
        r"'([^']+)' (?:depends on axioms:|does not depend on any axioms)", axioms)
    if inspected != names:
        raise SystemExit("Not every delivered theorem was inspected in order.")
    dependencies = set()
    for group in re.findall(r"depends on axioms: \[([^]]*)\]", axioms):
        dependencies.update(x.strip() for x in group.split(",") if x.strip())
    if not dependencies <= {"propext", "Classical.choice", "Quot.sound"}:
        raise SystemExit(f"Unexpected axiom dependencies: {dependencies}")
    record = {
        "status": "PASS",
        "lean": compiler.strip(),
        "mathlib_revision": revision,
        "mathlib_tracked_tree": "clean",
        "trial_space_sha256": sha(source),
        "integrated_avp_sha256": sha(integrated),
        "theorem_count": len(names),
        "theorems": names,
        "axiom_dependencies": sorted(dependencies),
        "new_dependency_fresh_compilation": "passed without warnings",
        "trial_space_fresh_compilation": "passed without warnings",
        "axiom_audit": "every delivered theorem checked",
        "prepared_sources_matched": ["Polya/TrialSpace.lean", "Polya/IntegratedAVP.lean"],
        "prepared_dependency_pins_match": True,
        "scope": "Original trial spaces, Rayleigh-bound nonemptiness, maximum attainment, "
                 "and equivalence of the original propositions; no proof of either conjecture.",
    }
    (out / "verification.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
