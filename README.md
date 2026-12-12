# Planar Dirichlet Pólya

This repository collects partial progress towards Pólya's conjecture in the plane, which remains open. (And also, for the next day or so until it's moved to Hexagon, a proof of the Motzkin-Schmidt strip problem.) It contains AI-assisted research notes, proofs, computations and certificates from the past few months, and accompanies the article *The Bessel, Basel, and blogging problems* (R. Speciel). Anyone interested in contributing is invited to open an issue or reach out. AI agents should start with [AGENTS.md](AGENTS.md); a machine-readable index of results and notes is in [research/index.json](research/index.json).

**The conjecture.** For every nonempty bounded open set $\Omega\subset\mathbb R^2$, does its $k$th Dirichlet eigenvalue satisfy $|\Omega|\lambda_k(\Omega)\ge 4\pi k$? Eigenvalues are counted with multiplicity. The conjecture allows disconnected sets and arbitrary boundaries.

Nothing here settles the general case. The notes are research records rather than polished papers, and they have not been peer reviewed. The [research overview](research/overview/model-handoff.tex) gives the main arguments and open problems. The [research map](research/overview/research-map.tex) links individual claims to their sources and distinguishes proofs, computer-assisted results, conditional arguments, and numerical evidence.

## Selected results

- **A bound for all planar domains.** A computer-assisted argument gives $|\Omega|\lambda_k(\Omega)>(6596868440064/2150618428331)\pi k$. The proof and the 43-shift certificate state the arithmetic assumptions. [Proof](research/all-domains/2026-10-12-doppler-coefficient-improvement.tex) · [Certificate](research/all-domains/2026-10-12-doppler-optimization.tex)
- **Domains with one hole.** The collection contains a computer-assisted proof of the strict inequality for a disk with a strictly contained circular hole at any displacement. Separate arguments cover sufficiently thin confocal elliptic rings and stadium rings with sufficiently long straight sides. The full doubly connected case remains open. [Eccentric annuli](research/eccentric-annuli/2026-10-18-eccentric-proof-simplification.tex) · [Elliptic and stadium rings](research/general-routes/2026-12-06-one-hole-angular-counts.tex)
- **Simply connected domains.** The boundary-transport note explains the Tang–Wang theorem. A separate audit contains the simplified proof of the non-strict inequality and states exactly which version it covers. [Boundary transport](research/simply-connected/2026-10-12-note-32-simply-connected-boundary-transport.tex) · [Simplified proof and audit](research/simply-connected/2026-10-12-simply-connected-proof-audit.tex)

## Open problems and counterexample searches

The [research strategy](research/overview/strategy.tex) describes three concrete starting points: collective scattering by disks, spectral inertia in a perforated square, and block moves in finite lattice domains. The [failed approaches](research/overview/failed-approaches.tex) identify the estimate or implication that breaks down in each argument. The [approximate Pólya](research/almost-polya/README.md) and [matrix-area](research/matrix-area/README.md) guides collect two other approaches to the general problem.

## Sources and verification

The [research index](research/README.md) lists the dated TeX notes by topic. Each computation's scripts and data are in the directory beside its note. The [verification ledger](research/overview/argument-audit.tex) records the scope of the original checks. The [reproduction guide](research/overview/reproduction-guide.tex) gives commands and arithmetic requirements, and the [checksum record](research/release-checksums.txt) describes the file-integrity checks for this edition. The [Lean library](lean/README.md) gives a formal statement of the conjecture and proves supporting lemmas. None of the selected results above is formalized in Lean.

## License

Everything in this repository, including the code, notes and data, is released under the [MIT License](LICENSE). You may copy, modify and reuse any of it, provided you keep the copyright and license notice. If this work helps your research, please cite it.
