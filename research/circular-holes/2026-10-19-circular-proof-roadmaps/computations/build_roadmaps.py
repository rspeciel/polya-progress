#!/usr/bin/env python3
"""Build the standalone handoffs in scratch and retain a compact build receipt."""
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
ENGINE = "/Library/TeX/texbin/pdflatex"
INFO = shutil.which("pdfinfo")


def build(source):
    content = source.read_text()
    forbidden = re.findall(r"\\(?:input|include|bibliography|includegraphics)\s*\{[^}]*\}", content)
    if forbidden:
        raise RuntimeError(f"External file dependencies in {source}: {forbidden}")
    with tempfile.TemporaryDirectory(prefix="polya-roadmap-") as scratch:
        work = Path(scratch)
        local_source = work / source.name
        local_source.write_text(content)
        for iteration in range(3):
            proc = subprocess.run(
                [ENGINE, "-no-shell-escape", "-interaction=nonstopmode", "-halt-on-error", source.name],
                cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            )
            if proc.returncode:
                raise RuntimeError(f"Build failed for {source}, pass {iteration + 1}:\n{proc.stdout[-8000:]}")
        log = local_source.with_suffix(".log").read_text(errors="replace")
        diagnostics = [line for line in log.splitlines() if re.search(
            r"Warning|Overfull|Underfull|undefined|multiply defined", line
        )]
        pdf = local_source.with_suffix(".pdf")
        pages = None
        if INFO:
            info = subprocess.run([INFO, str(pdf)], check=True, capture_output=True, text=True).stdout
            match = re.search(r"^Pages:\s+(\d+)", info, re.MULTILINE)
            pages = int(match.group(1)) if match else None
        shutil.copyfile(pdf, source.with_suffix(".pdf"))
    return {
        "source": str(source.relative_to(ROOT)),
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "pdf_sha256": hashlib.sha256(source.with_suffix(".pdf").read_bytes()).hexdigest(),
        "pages": pages,
        "passes": 3,
        "diagnostics": diagnostics,
        "external_file_dependencies": forbidden,
    }


if __name__ == "__main__":
    sources = [ROOT / route / f"{route}_roadmap.tex" for route in ("mobius", "scattering", "multiscale")]
    existing = [source for source in sources if source.exists()]
    receipt = {
        "scope": "Compilation, file independence, and TeX diagnostics only; not proof verification or visual inspection.",
        "engine": ENGINE,
        "documents": [build(source) for source in existing],
        "missing_sources": [str(source.relative_to(ROOT)) for source in sources if not source.exists()],
    }
    path = ROOT / "computations" / "build_receipt.json"
    path.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))
