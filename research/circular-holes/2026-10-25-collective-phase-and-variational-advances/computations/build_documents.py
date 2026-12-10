#!/usr/bin/env python3
"""Build the selected standalone notes; retain PDFs and a scoped build receipt."""
from pathlib import Path
import hashlib
import json
import re
import shutil
import subprocess
import tempfile


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    package = Path(__file__).resolve().parents[1]
    engine = shutil.which("pdflatex")
    if engine is None:
        fallback = Path("/Library/TeX/texbin/pdflatex")
        if fallback.exists():
            engine = str(fallback)
    if engine is None:
        raise SystemExit("pdfLaTeX is required to build these notes.")
    records = []
    for source in sorted(package.glob("*.tex")):
        with tempfile.TemporaryDirectory(prefix="polya-selected-build-") as scratch:
            command = [
                engine, "-no-shell-escape", "-interaction=nonstopmode",
                "-halt-on-error", "-file-line-error",
                "-output-directory", scratch, str(source),
            ]
            for number in range(1, 4):
                run = subprocess.run(command, cwd=package, text=True,
                                     stdout=subprocess.PIPE,
                                     stderr=subprocess.STDOUT)
                if run.returncode:
                    raise SystemExit(source.name + ": build failed\n" + run.stdout[-7000:])
            log = (Path(scratch) / (source.stem + ".log")).read_text(errors="replace")
            errors = [
                line for line in log.splitlines()
                if "undefined references" in line
                or "undefined citations" in line
                or "multiply defined" in line
                or "Missing character:" in line
                or re.search(r"LaTeX Warning: (Reference|Citation).*undefined", line)
            ]
            if errors:
                raise SystemExit(source.name + ": unresolved diagnostics\n" + "\n".join(errors))
            pdf = Path(scratch) / (source.stem + ".pdf")
            if not pdf.exists() or not pdf.stat().st_size:
                raise SystemExit(source.name + ": missing PDF")
            shutil.copyfile(pdf, package / pdf.name)
            warnings = [line for line in log.splitlines()
                        if "Warning:" in line or "Overfull" in line or "Underfull" in line]
            pages = re.search(r"Output written on .*?\((\d+) pages?", log, re.S)
            records.append({
                "source": source.name,
                "source_sha256": digest(source),
                "pdf": pdf.name,
                "pdf_sha256": digest(package / pdf.name),
                "pages": int(pages.group(1)) if pages else None,
                "passes": 3,
                "unresolved_diagnostics": errors,
                "warnings": warnings,
            })
    receipt = {
        "prepared": "2026-10-25",
        "scope": "Compilation and final-pass diagnostics only; not mathematical verification.",
        "engine": engine,
        "engine_version": subprocess.check_output([engine, "--version"], text=True).splitlines()[0],
        "shell_escape": False,
        "documents": records,
    }
    (package / "computations" / "build.json").write_text(json.dumps(receipt, indent=2) + "\n")
    for item in records:
        print(item["source"], item["pages"], "pages;", len(item["warnings"]), "warnings")


if __name__ == "__main__":
    main()
