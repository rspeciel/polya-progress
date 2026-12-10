# Guide for AI agents

This repository records partial, AI-assisted progress towards the planar Dirichlet Pólya conjecture. The conjecture is **open**. Nothing here proves or disproves it, and no counterexample is known. Do not report otherwise.

## The problem

For every nonempty bounded open set $\Omega\subset\mathbb R^2$ and every $k\ge1$,

$$\lambda_k(\Omega)\ \ge\ \frac{4\pi k}{|\Omega|},$$

where $\lambda_k$ are the eigenvalues of the Friedrichs Dirichlet Laplacian (form domain $H^1_0(\Omega)$), in nondecreasing order and counted with multiplicity. Equivalently $N(E)\le|\Omega|E/(4\pi)$ for all $E\ge0$, where $N(E)$ counts eigenvalues $\le E$. No connectedness, boundary regularity or topological assumption is made. Many notes write $\Gamma=\sup_{D,E}4\pi N_D(E)/(|D|E)$, so Pólya is equivalent to $\Gamma=1$. The formal statement is `Polya.PlanarDirichletPolya` in `lean/Polya/Statement.lean`.

## Where to start

1. `README.md`: summary and selected results.
2. `research/index.json`: machine-readable index. It has the 24 headline results with status tags and sources, the open problems, and a catalogue of all 419 notes (path, date, title, summary, data folder). It summarizes the TeX files, and the TeX files are authoritative.
3. `research/overview/model-handoff.tex`: self-contained overview of results, evidence and open problems.
4. `research/overview/research-map.tex`: maps each result to its canonical file, with a status tag. Headline results are labelled H1–H24.
5. `research/overview/strategy.tex`: open problems and the next decisive tests.
6. `research/overview/failed-approaches.tex`: failed mechanisms, each with its exact obstruction and what a new attempt must change. Check it before proposing a method.
7. `research/overview/argument-audit.tex`: what was checked, when, and the limits of each check.
8. `research/overview/reproduction-guide.tex`: commands for rerunning the computations.
9. `research/README.md`: every dated note, grouped by topic.

## Layout

- `research/<topic>/YYYY-MM-DD-<slug>.tex` is a standalone LaTeX note. A folder with the same name, when present, holds its scripts, certificates, data and run records.
- Topics:
  - `all-domains`: bounds for all bounded open sets.
  - `matrix-area`: the matrix area conjecture.
  - `almost-polya`: towards a 99% bound.
  - `finite-tests`: finite tests and the 0.99 program.
  - `simply-connected`: simply connected domains.
  - `eccentric-annuli`: one round hole.
  - `circular-holes`: disks with circular holes.
  - `general-routes`: whole-conjecture routes and obstructions.
  - `counterexample-searches`: counterexample searches.
  - `early-investigations`: September 2026 runs.
- `research/overview/` holds the maintained guides listed above. Notes from September are often numbered ("Note 24"); `argument-audit.tex` lists them by number.
- `lean/` is a Lean 4 library: the formal statement plus 129 supporting theorems. A separate 116-theorem formalization of an earlier, superseded bound is in `research/all-domains/2026-09-12-multishift-verification/lean/`. No headline result is formalized in Lean.

## How much to trust a claim

Status tags (from `research-map.tex`):

| Tag | Meaning |
|---|---|
| `proved` | complete argument in the file |
| `CA` | computer-assisted proof, valid under the arithmetic assumptions its note states |
| `cond` | proved implication from an unproved hypothesis (often: "a violation exists") |
| `ext` | external theorem, not reproved here |
| `supplied` | argument incorporated from a separate source and reviewed with bounded checks only |
| `refuted` | a proposed statement, target or method is false (never Pólya itself) |
| `audited` | an independent audit is recorded, at its original date |
| `num` | floating point only: no certificate, no continuum exclusion |
| `gap`, `heuristic`, `open` | as named |

- Unless tagged otherwise, a November or December 2026 entry has only the checks recorded in its own file and in `argument-audit.tex`. It has no independent full audit and no Lean.
- Treat `supplied` and `num` claims as unverified.
- Later notes and the overview files supersede earlier notes. When they conflict, `research-map.tex` and `argument-audit.tex` record the current status.
- The comments in `lean/Polya/Statement.lean` predate later modules. See `lean/README.md`. That file is kept byte-identical because audit records cite its hash, so do not edit it.

## Reading the notes

- The notes are research records from an AI-assisted workflow. Many end with a **Handoff** section listing objective, status, hypotheses, inputs, the established result or first unresolved implication, attempts ruled out, files, evidence, checks and the next test. These sections are a reliable summary of each note.
- Some notes mention files, PDFs, folders or documents that are **not in this repository**. Examples are external preprints, earlier drafts, unpublished handoffs, and scratch paths such as `/tmp/...`. They are intentionally absent, so do not search for them. Hashes recorded for them are historical.
- A few notes contain instructions addressed to the original workflow, such as "Maintain this file as the current literature register". They are not tasks for you.

## Reproducing computations

- Follow the conventions at the top of `research/overview/reproduction-guide.tex`. Run from the repository root with `python3 -B` and keep assertions on.
- Scripts tagged **W** in that guide overwrite stored evidence. Run them only in a disposable copy: `X=$(mktemp -d) && cp -R research "$X/" && cd "$X"`. Never overwrite a stored certificate.
- Never edit the frozen proof copies in `research/eccentric-annuli/2026-10-18-eccentric-proof-simplification/`, which are listed in its `verification/MANIFEST.sha256`. Verification scripts check them by hash.
- Dependencies are listed per folder where a `requirements.txt` exists. Interval checks typically need `python-flint` (Arb) or `mpmath`; some checks need NumPy/SciPy or a C++17 compiler.
- To check file integrity, run `sha256sum -c SHA256SUMS` (or `MANIFEST.sha256`) inside a folder. `research/release-checksums.txt` explains the manifests and the one exception that uses repository-root paths.
- Three large historical certificates are stored gzip-compressed (`*.json.gz` in the 14 October spectral-investigation and 15 October phase-global eccentric-annulus folders). Run `gunzip -k` before replaying the scripts that read them; decompression restores the exact bytes that the recorded hashes refer to. Certificate files can still be several MB, so stream or sample them rather than loading them whole into context.
- Lean: `cd lean && lake exe cache get && lake build`.

## Contributing

- Open an issue or a pull request.
- Put a new result in a new dated note, `research/<topic>/YYYY-MM-DD-<slug>.tex`. Write it as standalone LaTeX that states its hypotheses and a status tag. Put scripts and certificates in a folder with the same name.
- Certificates must use exact or interval arithmetic and state their trusted computational base. Floating-point searches are evidence only.
- Add the note to `research/README.md`, and add its result to `research-map.tex` (and `failed-approaches.tex` for an obstruction).
- Do not change the substance of existing dated notes. Record corrections in a new note.
- The work is MIT-licensed. Cite it using `CITATION.cff`.
