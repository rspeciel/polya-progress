#!/usr/bin/env python3
"""Recheck the integral AVP and optional full project against pinned dependencies.

No network requests or deletions. Logs are written beside this script; Lake may
update build products in the explicitly supplied prepared project. A full check
discovers every top-level theorem in the delivered single-namespace modules and
also audits the two original conjecture proposition definitions.
"""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def theorem_names(path):
    source = path.read_text()
    namespaces = re.findall(r"^namespace (\S+)", source, re.MULTILINE)
    if len(namespaces) != 1:
        raise SystemExit(f"Expected one namespace in {path}")
    return [namespaces[0] + "." + name for name in
            re.findall(r"^theorem ([\w.]+)", source, re.MULTILINE)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--lake", type=Path, required=True)
    parser.add_argument("--full-project", action="store_true")
    args = parser.parse_args()
    project, lake = args.project.resolve(), args.lake.resolve()
    out = Path(__file__).resolve().parent
    lean_root, project_root = out.parents[3] / "lean", out.parents[3]
    source = lean_root / "Polya/IntegratedAVP.lean"
    if source.read_bytes() != (project / "Polya/IntegratedAVP.lean").read_bytes():
        raise SystemExit("Prepared project does not contain the delivered source.")

    def run(label, command):
        log = out / (label + ".txt")
        with log.open("w") as stream:
            result = subprocess.run(command, cwd=project, text=True,
                                    stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit(f"{label} failed; see {log}")
        result_text = log.read_text()
        if "warning:" in result_text:
            raise SystemExit(f"Unexpected warning; inspect {log}")
        return result_text

    compiler = run("compiler", [str(lake), "env", "lean", "--version"])
    if "version 4.29.1," not in compiler:
        raise SystemExit("Unexpected Lean version.")
    revision = subprocess.check_output(
        ["git", "-C", str(project / ".lake/packages/mathlib"), "rev-parse", "HEAD"],
        text=True).strip()
    if revision != "5e932f97dd25535344f80f9dd8da3aab83df0fe6":
        raise SystemExit("Unexpected mathlib revision.")
    tracked_changes = subprocess.check_output(
        ["git", "-C", str(project / ".lake/packages/mathlib"),
         "status", "--porcelain", "--untracked-files=no"], text=True)
    if tracked_changes:
        raise SystemExit("The mathlib tracked checkout has changed.")
    run("fresh-check", [str(lake), "env", "lean", "Polya/IntegratedAVP.lean"])
    run("build", [str(lake), "build", "Polya.IntegratedAVP"])
    allowed = {"propext", "Classical.choice", "Quot.sound"}

    def audit(label, imports, names):
        audit_path = out / ("FullAxiomAudit.lean" if label == "full-axioms" else "AxiomAudit.lean")
        audit_path.write_text("\n".join("import " + name for name in imports) +
                              "\n\n" + "\n".join("#print axioms " + name for name in names) + "\n")
        result = run(label, [str(lake), "env", "lean", str(audit_path)])
        inspected = re.findall(r"'(Polya\.[^']+)' depends on axioms:", result)
        if names != inspected:
            raise SystemExit(f"Incomplete or reordered {label} audit.")
        dependencies = set()
        for group in re.findall(r"depends on axioms: \[([^]]*)\]", result):
            dependencies.update(item.strip() for item in group.split(",") if item.strip())
        if not dependencies <= allowed:
            raise SystemExit(f"Unexpected dependencies: {dependencies - allowed}")
        return sorted(dependencies)

    names = theorem_names(source)
    dependencies = audit("axioms", ["Polya.IntegratedAVP"], names)
    record = {
        "status": "PASS",
        "lean": compiler.strip(),
        "mathlib_revision": revision,
        "mathlib_tracked_tree": "clean",
        "source_sha256": sha256(source),
        "theorem_count": len(names),
        "theorems": names,
        "axiom_dependencies": dependencies,
        "fresh_source_check": "passed without warnings",
        "library_build": "passed without warnings",
        "scope": "arbitrary-measure AVP, actual differentiable-density integral control, and actual Schwartz Fourier frame AVP; no proof of PlanarDirichletPolya",
    }
    if args.full_project:
        modules = sorted((lean_root / "Polya").glob("*.lean"))
        for module in modules:
            if module.read_bytes() != (project / "Polya" / module.name).read_bytes():
                raise SystemExit(f"Prepared-project mismatch: {module.name}")
        if (lean_root / "Polya.lean").read_bytes() != (project / "Polya.lean").read_bytes():
            raise SystemExit("Prepared project has a different entry module.")
        run("full-build", [str(lake), "build"])
        full_names = ["Polya.PlanarDirichletPolya", "Polya.PlanarDirichletPolyaVariational"]
        for module in modules:
            full_names.extend(theorem_names(module))
        full_dependencies = audit("full-axioms", ["Polya"], full_names)
        for name in ("lean-toolchain", "lakefile.toml", "lake-manifest.json"):
            if (lean_root / name).read_bytes() != (project / name).read_bytes():
                raise SystemExit(f"Prepared-project dependency mismatch: {name}")
        paths = modules + [lean_root / name for name in
                          ["Polya.lean", "README.md", "lean-toolchain", "lakefile.toml", "lake-manifest.json"]]
        hashes = {str(path.relative_to(project_root)): sha256(path) for path in paths}
        record["full_project"] = {
            "build": "passed without warnings",
            "audited_declarations": len(full_names),
            "proved_theorems": len(full_names) - 2,
            "conjecture_proposition_definitions": 2,
            "axiom_dependencies": full_dependencies,
            "source_sha256": hashes,
            "source_comparison": "Prepared mathematical sources and dependency pins match the current checkout.",
        }
    (out / "verification.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
