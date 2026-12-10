# Lean library

This library holds the formal statement of planar Dirichlet Pólya and supporting theorems. It does not prove the conjecture, and no axiom asserts it.

- `Polya/Statement.lean` defines `Polya.PlanarDirichletPolya`: λ_k(Ω) ≥ 4πk/|Ω| for every nonempty bounded open Ω ⊂ ℝ² and k ≥ 1. Eigenvalues are defined by min–max over real smooth functions compactly supported in Ω. The file also defines the equivalent `Polya.PlanarDirichletPolyaVariational`, stated with finite-dimensional test spaces only. Its comments explain the conventions. The file is kept byte for byte as audited on 11 September 2026 (SHA-256 `5a6472e6f6d70864a4d495119df4ca863982a05bd65604a4792028658d9a34c1`, cited in several audit records), so a few of its closing comments are out of date. The equivalence of the two statements and the foundational lemmas it lists as remaining are now proved in `Polya/TrialSpace.lean` and `Polya/Foundations.lean`. Its pointer to a section of the root README no longer applies; this file documents the library.
- The statement uses every finite differentiability order on purpose: in this mathlib, `ContDiff ℝ ⊤` means analytic, which would trivialize the compactly supported test class.
- The library proves 129 supporting theorems, including trial-space existence and equivalence of the two statements. The latest full audit is recorded in `research/early-investigations/2026-09-11-formal-closure.tex`. Identification with the Friedrichs operator spectrum is argued mathematically, not formalized. A successful build checks the definitions and proofs, not the comments.

| File | Contents |
|---|---|
| `Polya/Statement.lean` | Definitions, the two conjecture statements, annotations |
| `Polya/Foundations.lean` | Integrability, positivity, variational comparisons |
| `Polya/Localization.lean` | Common-support localization and full-family reduction |
| `Polya/ScalarWitness.lean` | Scalar-relaxation obstruction (not a domain counterexample) |
| `Polya/Mechanisms.lean` | Finite transport budget, density energy, Schur positivity, canonical occupation |
| `Polya/Elimination.lean` | Matrix Schur density identity, finite weighted averaged variational principle |
| `Polya/CrossingDensity.lean` | Skew-matrix cancellation, zero-safe radial energy estimates |
| `Polya/IntegratedAVP.lean` | Integral AVP, regularized density derivatives, Schwartz Fourier frame estimates |
| `Polya/TrialSpace.lean` | Trial spaces, finite Rayleigh bounds, attained maxima, equivalence of the statements |
| `Polya.lean` | Imports everything |

The toolchain is Lean 4.29.1 (`lean-toolchain`), with mathlib pinned to `5e932f97dd25535344f80f9dd8da3aab83df0fe6`, release v4.29.1 (`lakefile.toml`, `lake-manifest.json`).

To build, run these from this folder. The first command downloads dependencies into the git-ignored `.lake/` (about 650 MB) and needs internet.

```sh
lake exe cache get
lake build
lake env lean Polya/Statement.lean
```

A clean `lake build` shows no errors and no `sorry` warnings.

Some Lean code lives outside this library:

- The Lean modules and axiom audits of the September 11 investigations are in their data folders, `research/early-investigations/2026-09-11-*/`.
- The September 12 multishift formalization (116 supporting theorems) is in `research/all-domains/2026-09-12-multishift-verification/lean/`.

The scope of each is stated in the matching `.tex` file. The counts of 129 and 116 theorems refer to different libraries and should not be added.
