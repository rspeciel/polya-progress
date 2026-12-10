# Toward 99% planar Dirichlet Pólya

Let $N_D(E)$ count Dirichlet eigenvalues at or below $E$, and set
$\Gamma=\sup_{D,E>0}4\pi N_D(E)/(|D|E)$ over bounded nonempty planar open sets. The goal here is $\Gamma\le100/99$. A [finite decision theorem](2026-11-17-finite-polya-test.tex) reduces any positive rational tolerance to a calculation that certifies the bound or produces a strict counterexample to full Pólya. The search at one percent remains open. The construction also [extends to each fixed dimension](2026-11-27-finite-test-in-fixed-dimension.tex).

The common question is how much spectral information must survive when we cut, periodize, or discretize a domain. The side-128 route seeks a reduction before discretization. The periodic route divides the continuum problem into scales. Weighted cells and lattice masks provide finite tests with different losses and search spaces.

## Side-128 square and four round holes

A positive-excess localization estimate at child energy $1.001$, with allowance $96/128^2$ per unit area, would reduce the one-percent goal to a local ratio bound of $1.003$ on a side-128 square. Together these two bounds give $\Gamma\le1.009862375$. The exact local rank ceiling is $1262$. The [localization return](2026-11-28-side-128-localization-return.tex) shows that raw count loss and a separate harmonic-interface charge each exceed the allowance. The open comparison has to account for the interface and the spectral subspace together.

The [geometry return](2026-11-28-four-hole-geometry-return.tex) gives an exact local matrix and a finite-list reduction with an unspecified number of disks. The proposed four-disk reduction remains open. The [trace return](2026-11-28-four-hole-trace-return.tex) bounds the omitted positive resolvent tail and gives a one-sided test for a fixed configuration. The two near-pole margins are floating-point.

## Periodic hard counts

The [twelve-doubling route](2026-11-28-twelve-period-doublings.tex) would give $\Gamma<1.009700$ using shifted energies and the [paid square-localization theorem](../all-domains/2026-11-20-localization-of-counting-excess.tex). The [sharp hard count at period four](../circular-holes/2026-11-20-hard-count-through-the-square-corner.tex) supplies the base case. At period eight and $E=0.9999$, the [hard-count return](2026-11-28-hard-period-eight-partial-results.tex) gives the sharp bound through material fraction $0.492$. Together with the earlier bound from $0.964$ upwards, this leaves $0.492<a<0.964$ for arbitrary geometry. The [standalone problem](2026-11-28-hard-period-eight-handoff.tex) sets out the first open step.

The [period-four Fourier cap](2026-11-28-four-wave-periodic-bound.tex) has a certified $1.003$ bound. At period eight it counts a mode at every twist on a disk with zero hard count, as shown in the twelve-doubling note. The [two signed counterexamples](2026-11-28-period-eight-signed-counterexamples.tex) separately rule out the signed comparison with cutoff $4$ at $1.0031$ and $1.0032$. A higher-cutoff, pole-free comparison controls the hard count on both examples, but there is no effective uniform cutoff for the open interval.

## Weighted cells and translated cuts

The [weighted-cell transfer](2026-11-24-cell-fractions-and-neumann-cuts.tex) reduces the goal to one inequality for fraction fields on a side-$23{,}000$ square. The [weighted Faber–Krahn proof](2026-11-28-short-boundary-contacts.tex) handles every real field and boundary placement at the first eigenvalue. Nodal splitting pays for two modes per occupied component. The first open component bound is weight $12\pi/g$ when $\lambda_3\le g$. The proof uses the [original-cutoff radial estimate](2026-11-28-original-cutoff-interior-mass.tex) and the [raised-cutoff estimate and boundary reduction](2026-11-28-weighted-faber-krahn-interior.tex).

The [mean-cut calculation](2026-11-28-mean-loss-square-cuts.tex) covers one-mode domains and rectangles without shifting energy. The proposed rank ceiling of $96{,}385$ needs a shifted count estimate for general multimode domains.

## Lattice masks and collective loss

The [regular-witness reductions](2026-11-24-regular-witness-lattice-test.tex) give a $2{,}880{,}000$-side conforming test and a $5{,}250{,}000$-side ordinary graph test. The conforming calculation uses the consistent mass matrix and the area of the incident triangles. The graph test charges a mask $J$ by $\#J+7P(J)/4$. The [perimeter-bounded test](2026-11-24-perimeter-bounded-polya-test.tex) sharpens the [wired-forest lattice transfer](../all-domains/2026-11-19-wired-forest-count.tex) and explains the error at fixed lattice threshold.

In the benchmark with five billion separated $7$-by-$8$ holes, losing $1{,}841$ modes suffices. The [outer-strip report](2026-11-28-collective-loss-from-separated-holes.tex) gives exact loss formulas and certificates for confined placements. The [signed graph window](2026-11-28-signed-window-partial-results.tex) certifies at least $1{,}853$ lost modes under a Fourier-energy condition and at least $2{,}685$ for specified band-limited profiles with independent vertical hole shifts. The uniform placement bound is open. The [earlier signed-resolvent estimates](2026-11-28-signed-resolvent-conjectures-handoff.tex) give restricted graph placements and the small-obstacle bound at period eight.

The [cluster and dispersion estimates](2026-11-24-count-loss-around-hole-clusters.tex), [fixed-threshold pruning](2026-11-24-fixed-threshold-mask-pruning.tex), and [two-scale block bounds](2026-11-24-pinned-block-certificates.tex) certify restricted families. [Finite masks and the lattice edge](2026-11-24-finite-masks-and-lattice-edge.tex) gives the inclusive complementary Green inertia formula and conforming block moves. The [discrete reductions](2026-11-24-discrete-reductions.tex) also give a trace-pole obstruction and annular holonomy.

## Limits of the reductions

- [Unbounded same-energy localization](2026-11-28-dyadic-localization-equivalence.tex) with vanishing loss relative to area is equivalent to sharp planar Pólya.
- [Optimized conforming mesh scores](2026-11-28-quadratic-mesh-refinement-obstruction.tex) converge, but their dyadic gains admit no uniform $Ch^2$ bound. A direct single-scale error estimate remains open.
- [Scalar spectral cutoffs](2026-11-24-spectral-cutoff-in-the-moment-test.tex) and [mixed moments on the full square](2026-11-24-local-tests-on-the-full-square.tex) identify distinct relaxations that still permit spurious excess.

The [reproduction guide](../overview/reproduction-guide.tex) records checker commands and evidence. The [timeline](../overview/timeline.tex) summarizes selected mathematical developments. The [research index](../README.md) includes the other finite tests and the broader Pólya program.
