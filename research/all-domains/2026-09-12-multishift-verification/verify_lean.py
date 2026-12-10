#!/usr/bin/env python3
"""Compile and axiom-audit the actual multishift modules in isolated storage.

Use --project with an already prepared temporary project, or --prepare to copy
the pinned local package sources into a new temporary project. Public cache
downloads require the additional --download-cache flag. No original project
source, package source, or credential is modified. Evidence is saved here.

Direct source compilation avoids the optional ProofWidgets browser-asset build.
Every new module is recompiled, its byte identity checked, and every top-level
theorem's actual axiom dependencies inspected. This does not assert that the
unproved all-domain proposition has become a theorem.
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
# Keep the exact pin visible; no branch name is used.
REVISION = "5e932f97dd25535344f80f9dd8da3aab83df0fe6"
DEFAULT_LAKE = Path.home() / Path(".elan/toolchains/leanprover--lean4---v4.29.1/bin/lake")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
ORDER = ["Witness", "SplineCost", "Interval", "Frame", "FourierBessel", "Dual", "Spline", "Assembly"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def strip_lean_comments(text):
    """Remove nested block comments, line comments and strings for inventory."""
    out, i, depth, quoted = [], 0, 0, False
    while i < len(text):
        pair = text[i:i+2]
        char = text[i]
        if depth:
            if pair == "/-":
                depth += 1; out.extend("  "); i += 2
            elif pair == "-/":
                depth -= 1; out.extend("  "); i += 2
            else:
                out.append("\n" if char == "\n" else " "); i += 1
        elif quoted:
            if char == "\\":
                out.extend("  "); i += 2
            else:
                if char == '"': quoted = False
                out.append("\n" if char == "\n" else " "); i += 1
        elif pair == "/-":
            depth = 1; out.extend("  "); i += 2
        elif pair == "--":
            end = text.find("\n", i)
            if end < 0: end = len(text)
            out.extend(" " * (end-i)); i = end
        elif char == '"':
            quoted = True; out.append(" "); i += 1
        else:
            out.append(char); i += 1
    require(depth == 0 and not quoted, "Unclosed Lean comment or string")
    return "".join(out)


def run(command, project, name, env, evidence):
    path = evidence / (name + ".txt")
    start = time.monotonic()
    with path.open("w") as stream:
        result = subprocess.run([str(x) for x in command], cwd=project,
                                env=env, stdout=stream, stderr=subprocess.STDOUT)
    output = path.read_text()
    require(result.returncode == 0, f"{name} failed; see {path}\n{output[-2500:]}")
    require("warning:" not in output, f"Unexpected warning in {path}")
    return {"command": [str(x) for x in command], "exit_code": result.returncode,
            "seconds": time.monotonic() - start, "log": str(path.relative_to(HERE))}, output


def check_witness():
    data_path = ROOT / "research/all-domains/2026-09-11-proof-synthesis/data/polya_multishift_data.json"
    data = json.loads(data_path.read_text())
    source = (HERE / "lean/Witness.lean").read_text()
    rows = re.search(r"def values : Array \(Array Nat\) := (#\[.*?\n\])", source, re.S)
    mu = re.search(r"def multiplier : Array Nat := (#\[[^\n]+\])", source)
    shifts = re.search(r"def shifts16 : Array Nat := (#\[[^\n]+\])", source)
    require(rows and mu and shifts, "Cannot locate exact Lean witness arrays")
    require(ast.literal_eval(rows.group(1).replace("#", "")) == data["values"], "Lean spline-data drift")
    require(ast.literal_eval(mu.group(1).replace("#", "")) == data["mu"], "Lean multiplier-data drift")
    require(ast.literal_eval(shifts.group(1).replace("#", "")) == data["shifts_numerators_over_16"], "Lean shift-data drift")
    return {"input_sha256": digest(data_path), "all_lean_arrays_match_original": True}


def verify(project, lake, env, evidence):
    require(project.resolve() != (ROOT / "lean").resolve(), "Refusing to use the canonical Lean directory as scratch")
    # Protect the actual inputs during this run; historical versions live in Git.
    input_paths = list((ROOT / "lean/Polya").glob("*.lean"))
    input_paths += [ROOT / "lean" / name for name in
                    ("Polya.lean", "lakefile.toml", "lake-manifest.json", "lean-toolchain")]
    input_paths += [path for path in (ROOT / "research/all-domains/2026-09-11-proof-synthesis").rglob("*")
                    if path.is_file() and path.suffix in (".tex", ".py", ".cpp", ".json")]
    input_hashes = {path.relative_to(ROOT).as_posix(): digest(path) for path in input_paths}
    mathlib = project / ".lake/packages/mathlib"
    revision = subprocess.check_output(["git", "-C", str(mathlib), "rev-parse", "HEAD"], text=True).strip()
    require(revision == REVISION, "Unexpected mathlib revision")
    tracked = subprocess.check_output(["git", "-C", str(mathlib), "status", "--porcelain", "--untracked-files=no"], text=True)
    require(not tracked, "Pinned mathlib source has tracked modifications")
    receipt = {"status": "INCOMPLETE", "mathlib_revision": revision,
               "mathlib_tracked_source_clean": True, "witness": check_witness(), "runs": []}
    entry, version = run([lake, "env", "lean", "--version"], project, "compiler", env, evidence)
    require("version 4.29.1," in version, "Wrong compiler")
    receipt["compiler"] = version.strip()
    receipt["runs"].append(entry)
    source_dir = project / "MultishiftAudit"
    if source_dir.is_symlink():
        require(source_dir.resolve() == (HERE / "lean").resolve(), "Unrecognized source symlink")
        source_dir.unlink()
    source_dir.mkdir(exist_ok=True)
    for module in ORDER:
        original = HERE / "lean" / (module + ".lean")
        require(original.is_file(), f"Missing required module: {original}")
        shutil.copy2(original, source_dir / original.name)
    library = project / ".lake/build/lib/lean"
    (library / "Polya").mkdir(parents=True, exist_ok=True)
    (library / "MultishiftAudit").mkdir(parents=True, exist_ok=True)
    # Compile the concrete original variational definition used by Assembly.
    original_statement = ROOT / "lean/Polya/Statement.lean"
    require(digest(project / "Polya/Statement.lean") == digest(original_statement), "Statement source changed in scratch")
    entry, _ = run([lake, "env", "lean", "-o", library / "Polya/Statement.olean", "Polya/Statement.lean"],
                   project, "statement", env, evidence)
    receipt["runs"].append(entry)
    names, source_hashes, counts = [], {}, {}
    for module in ORDER:
        path = HERE / "lean" / (module + ".lean")
        text = strip_lean_comments(path.read_text())
        namespaces = re.findall(r"^namespace (\S+)", text, re.M)
        require(len(namespaces) == 1, f"Audit requires one top-level namespace in {module}")
        declarations = re.findall(r"^(?:theorem|lemma) ([\w.]+)", text, re.M)
        qualified = [namespaces[0] + "." + x for x in declarations]
        require(len(set(qualified)) == len(qualified), f"Duplicate declaration in {module}")
        names.extend(qualified)
        counts[module] = len(qualified)
        source_hashes[module + ".lean"] = digest(path)
        entry, _ = run([lake, "env", "lean", "-o", library / "MultishiftAudit" / (module + ".olean"),
                        "MultishiftAudit/" + module + ".lean"], project, "module-" + module, env, evidence)
        receipt["runs"].append(entry)
        require(digest(path) == digest(source_dir / path.name), f"Source edited during compile: {module}")
    proposition = "Polya.MultishiftAssembly.UniversalMultishiftBound"
    audit_path = project / "MultishiftAxiomAudit.lean"
    audit_text = "\n".join("import MultishiftAudit." + m for m in ORDER) + "\n\n"
    audit_text += "\n".join("#print axioms " + n for n in names + [proposition]) + "\n"
    audit_path.write_text(audit_text)
    (evidence / "AxiomAudit.lean").write_text(audit_text)
    entry, output = run([lake, "env", "lean", audit_path], project, "all-axioms", env, evidence)
    receipt["runs"].append(entry)
    entries = re.findall(r"'([^']+)' (?:depends on axioms: \[([^]]*)\]|does not depend on any axioms)", output)
    require([n for n, _ in entries] == names + [proposition], "Incomplete or reordered axiom audit")
    dependencies = set()
    for _, group in entries:
        dependencies.update(x.strip() for x in group.split(",") if x.strip())
    require(dependencies <= ALLOWED, "Unexpected axioms: " + str(dependencies - ALLOWED))
    for module, sha in source_hashes.items():
        require(digest(HERE / "lean" / module) == sha, "Source edited during final audit")
    preserved = {name: digest(ROOT / name) == sha for name, sha in input_hashes.items()}
    require(all(preserved.values()), "A proof/certificate/Lean input changed during verification")
    receipt.update({"status": "PASS", "proved_theorems": len(names), "module_counts": counts,
                    "theorems": names, "axiom_dependencies": sorted(dependencies),
                    "source_sha256": source_hashes, "target_definition": proposition,
                    "target_is_proved": False, "verification_inputs_unchanged": preserved,
                    "scope": "Checked formal components; full Dirichlet realization and complete finite-certificate kernel replay remain unproved",
                    "validation_method": "Fresh direct Lean source compilation of every module and all-theorem axiom audit; no optional browser-asset build"})
    (HERE / "lean-verification.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({k: receipt[k] for k in ["status", "proved_theorems", "module_counts", "axiom_dependencies", "target_is_proved"]}, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--project", type=Path)
    group.add_argument("--prepare", action="store_true")
    parser.add_argument("--download-cache", action="store_true")
    parser.add_argument("--lake", type=Path, default=DEFAULT_LAKE)
    args = parser.parse_args()
    evidence = HERE / "lean/final-evidence"
    evidence.mkdir(exist_ok=True)
    env = os.environ.copy()
    env["PATH"] = str(args.lake.parent) + os.pathsep + env.get("PATH", "")
    if args.project:
        require(not args.download_cache, "Use --prepare for new cache downloads")
        verify(args.project.resolve(), args.lake, env, evidence)
        return
    with tempfile.TemporaryDirectory(prefix="polya-multishift-recheck-") as temporary:
        base = Path(temporary)
        project = base / "project"
        project.mkdir()
        for name in ["lakefile.toml", "lake-manifest.json", "lean-toolchain"]:
            shutil.copy2(ROOT / "lean" / name, project / name)
        with (project / "lakefile.toml").open("a") as stream:
            stream.write('\n[[lean_lib]]\nname = "MultishiftAudit"\n')
        shutil.copytree(ROOT / "lean/Polya", project / "Polya")
        shutil.copytree(ROOT / "lean/.lake/packages", project / ".lake/packages")
        env["MATHLIB_CACHE_DIR"] = str(base / "cache")
        if args.download_cache:
            command = [args.lake, "exe", "cache", "--skip-proofwidgets", "get",
                       "Mathlib.Analysis.InnerProductSpace.Adjoint",
                       "Mathlib.Analysis.SpecialFunctions.Integrals.Basic",
                       "Mathlib.Analysis.Distribution.SchwartzSpace.Fourier", "Mathlib.Tactic",
                       "Mathlib.MeasureTheory.Function.L2Space"]
            run(command, project, "cache", env, evidence)
        verify(project, args.lake, env, evidence)


if __name__ == "__main__":
    main()
