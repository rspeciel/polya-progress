STRICT DIRICHLET POLYA INEQUALITY FOR ECCENTRIC ANNULI
Verification bundle -- 19 October 2026

THE THEOREM

Let Omega = B(0,R) \ closed(B(c,rho)), where 0 < rho < R and
|c|+rho < R. Let lambda_j be the positive Dirichlet Laplacian
eigenvalues of Omega, in increasing order and with multiplicity.
The result is

    (R^2-rho^2) lambda_j > 4j                  for every j >= 1.

Equivalently, with the inclusive count N(E) = #{j : lambda_j <= E},

    N(E) < (R^2-rho^2)E/4                    for every E > 0.

Thus |Omega| lambda_j > 4 pi j. The result includes the concentric
case. It assumes that the closed inner disk is strictly inside the
outer disk; boundary tangency is not part of the stated theorem.

proof_main.tex and its included proof sources give the mathematical
argument and explain how the parameter regions fit together. The
proof is computer-assisted: explicit analytic estimates handle the
unbounded parameter ranges, and rigorous interval calculations and
exact integer/rational comparisons handle the remaining compact
ranges. This is not a proof-assistant formalization. The scripts
verify the numerical propositions and covers specified in the
manuscript; they do not formalize its operator-theoretic arguments.

QUICK START

Keep the supplied files together in their flat bundle directory;
proof_parts/ contains the manuscript's included proof sections.
The driver locates files relative to itself, so it can be called
from another working directory. Use Python without -O or -OO:
assertions are part of the certificate checks.

    python reproduce.py                 # same as --audit
    python reproduce.py --audit
    python reproduce.py --build
    python reproduce.py --full
    python reproduce.py --full --dry-run

--audit checks MANIFEST.sha256 first, including complete coverage of
all Python and C source files. It then runs the checks described
below. It does not overwrite accepted certificate data.

--build verifies the manifest and builds the two disk shared libraries,
the circular-phase shared library, and the finite phase-derivative
executable in this directory. It does not regenerate the data.

--full first performs the accepted-data audit. Only after that passes
does it create a new reproduction_* child directory, copy the source
and current data needed there, build fresh native targets there, and
regenerate the certificates. Accepted files in the original bundle
remain unchanged. Progress and persistent logs identify the child
directory. An interrupted or failed run leaves its partial files in
that directory for inspection. Full regeneration can take many minutes,
depending on the machine; it is substantially more expensive than
checking stored coverage and inequalities.

--dry-run prints the selected workflow without running subprocesses,
checking dependencies, or changing files. --help is also available.

VERIFIED RUNTIME AND COMPILATION ASSUMPTIONS

The completed calculations used:

    Python 3.12.14
    NumPy 2.3.5
    SciPy 1.17.0 (low-radius partition proposals only)
    GCC 13.3.0
    MPFR 4.2.1, shared library libmpfr.so.6
    Linux x86_64, glibc 2.39, LP64, IEEE binary64

The supplied build targets Linux and requires a 64-bit C long, a
binary64 double, gcc's __int128 support, libm, and the MPFR 4.x shared
library. The source supplies its MPFR declarations, so an MPFR header
development package is not needed. The driver checks the ABI and
required MPFR Bessel symbols before building. MPFR/GMP must be
available to the system dynamic loader. No network access is needed.

The default audit needs Python and NumPy, but not SciPy, gcc, or a
loaded MPFR library. Full regeneration additionally needs the native
dependencies and SciPy. The low-radius search uses SciPy only to
propose subdivisions; every accepted anchor is subsequently checked
by the outward Decimal implementation. Proposal values never decide
acceptance without the rigorous check.

Disk interval arithmetic must be compiled without fast-math or
floating-point contraction. The full build commands for the verified
MPFR soname are:

    gcc -std=c11 -O2 -frounding-math -fno-fast-math -ffp-contract=off -shared -fPIC certification_disk.c -Wl,-l:libmpfr.so.6 -lm -o certification_disk.so
    gcc -std=c11 -O2 -frounding-math -fno-fast-math -ffp-contract=off -shared -fPIC certification_disk_poly.c -Wl,-l:libmpfr.so.6 -lm -o certification_disk_poly.so
    gcc -std=c11 -O2 -shared -fPIC weighted_phase_quantize.c -Wl,-l:libmpfr.so.6 -lm -o weighted_phase_quantize.so
    gcc -std=c11 -O2 root_bprime_stable.c -Wl,-l:libmpfr.so.6 -lm -o root_bprime_stable

root_bprime_stable.c and weighted_phase_quantize.c include
root_bprime_verify.c. certification_disk_poly.c includes
certification_disk.c. Keep these source files in the same directory.
The driver uses the MPFR soname reported by the system loader.

WHAT THE DEFAULT AUDIT DOES

1. Verify every file listed in MANIFEST.sha256 and require that every
   Python/C source in the original bundle is listed. Native build
   products and reproduction_* child directories are excluded from
   this source-coverage requirement. The manifest identifies the
   accepted source and data; it does not certify the mathematics by
   itself.

2. Run the exact rational analytic checks and the explicit outward
   Decimal integral calculation:

       python verify_analytic_constants.py
       python weighted_p4_factorization.py
       python weighted_evanescent_constants.py
       python weighted_macro_budget_check.py
       python weighted_bprime_certificate.py

   The last script verifies the universal integral inequalities used
   for B'(t) <= t/2+3/5 when t>=1728, with explicit quadrature and
   tail bounds. It uses no Bessel-function approximation.

3. Check the accepted low-radius data hash, rational adjacency,
   upward/downward anchor directions, rank endpoints, and the saved
   positive spectral comparisons. This is a stored-data check; the
   default mode does not recompute its Bessel/phase values.

4. Run the exact disk-envelope and running-prefix audit:

       python certification_disk_audit.py

   This verifies accepted hashes, gapless intervals, every saved
   integer inequality, and the disk-deficit exclusions. It uses the
   stored directed disk-count brackets rather than recomputing them.

5. Audit all 30,720 reflection cells directly:

       python weighted_reflection_merge_audit.py --final-only

   This verifies consecutive indices, closed interval coverage,
   every saved rational lower bound, and the least margin. It does
   not recompute the MPFR phases or integer convolutions.

6. Audit the closed rectangle partition and its exact comparisons:

       python certification_rectangles_audit.py 20_200_slope_3-5

   This checks hashes against the rectangle summary, the saved circle
   arrays' structure, complete subdivision of every initial rectangle,
   disk tests, and all saved phase-budget comparisons. The default
   mode does not regenerate circle coordinates or correlations.

These checks are useful for validating the accepted source/data and
the global coverage argument. Fresh numerical regeneration of every
underlying special-function enclosure is performed by --full, not
by the default stored-data audit. In particular, the default audit
does not replay the finite B' calculation on [1,1728].

INDIVIDUAL REPLAY AND GENERATION COMMANDS

Run the following generation commands in a disposable copy or in the
child directory created by --full. Directly invoking a generator in
the accepted bundle would overwrite that generator's output files.

A. Low-radius/rank cover, all exact shells with outer k<=20:

       python certification_cover.py 20

   The output is certification_cover_20.jsonl. The original accepted
   cover has 1,038 cells, including 716 disk and 322 phase anchors.
   To numerically replay every anchor in the accepted cover:

       python certification_low_audit.py

   This recomputes its Bessel functions, lifted phases, angular tails,
   disk counts and all-shift correlation tests with outward Decimal
   arithmetic. In --full, the driver applies the same spectral tests
   to every regenerated anchor and checks exact coverage, allowing a
   different valid subdivision or number of cells.

B. Finite phase derivative, 13,816 closed cells on [1,1728]:

       ./root_bprime_stable 13824 8

   The two integer arguments are the right and left endpoint indices
   on the 1/8 grid. The executable checks B'(t)<=t/2+3/5 using
   directed MPFR arithmetic, a stable recurrence energy bound, and
   an explicit angular tail. The analytic tail t>=1728 is checked by:

       python weighted_bprime_certificate.py

C. Directed disk bands/envelopes, followed by the running prefix:

       python certification_disk_envelope.py 3 500 none 4/25 1 1/8 fast
       python certification_disk_envelope.py 330 500 none 1/25 4 1/8 fast
       python certification_disk_envelope.py 500 1000 3/50 1/25 4 1/8 fast
       python certification_disk_band.py 1000 5000 1 20
       python certification_disk_envelope.py 5000 65536 4/25 4/25 1 1/4 coarse
       python root_disk_width_certificate.py

   The band generator has an internal maximum cell width of 1/8.
   The last command regenerates the 64,001 disk nodes on the 1/128
   grid through 500 and checks the middle-frequency prefix exclusion.
   Run it before regenerating the rectangle certificate.

D. Closed rectangles, including every remaining exact shell on
   20<=k<=200:

       python certification_rectangles.py 3/5 20 200
       python certification_rectangles_audit.py 20_200_slope_3-5 recompute

   The first command writes the rectangle CSV, quantized circle NPZ,
   and matching summary hashes. The stronger audit regenerates every
   saved circle anchor and recomputes every phase-correlation numerator,
   in addition to checking the entire partition. In the accepted
   certificate this includes 1,138,336 closed leaf rectangles, 1,505
   circle anchors, and 265,994 all-shift phase tests. The strongest
   replay has passed for the supplied data.

E. Reflection for every nonzero even shift and every 20<=t<=500:

       python weighted_reflection_certificate.py --start 20 --stop 500 --csv weighted_reflection_cells_complete.csv
       python weighted_reflection_merge_audit.py --final-only

   This proves Q_n(t)>=(27/20)t-5 for all nonzero even n. The
   manuscript's reflection argument then bounds every nonzero mixed
   shift. The full driver uses a single complete output CSV, so
   reproduction does not need the historical intermediate shards.

HASHES, COMPRESSION, AND REGENERATED PARTITIONS

MANIFEST.sha256 and the embedded accepted-data hashes identify the
supplied files. They must be checked before regeneration. A newly
written gzip file can have a different hash solely because its header
contains a new timestamp. A regenerated partition can also differ
while proving the same inequalities. In particular, the accepted
[1000,5000] disk band predates the current faster, rigorously enclosed
arctangent-table implementation.

For these reasons, --full does not require new gzip hashes, disk cell
counts, or low-radius partition sizes to equal the old values. Its
regenerated disk audit checks the actual integer envelope inequalities,
gapless coverage, and strictly positive prefix exclusions. Its
regenerated low-radius audit recomputes every spectral test. Rectangle
generation writes new hashes into its own summary, and the subsequent
rectangle replay verifies those new bindings.

Do not apply the original pinned-hash audit to regenerated data and
interpret a timestamp/hash mismatch as a failed mathematical bound.
The --full driver handles this distinction and reports mathematical
failures as failures. It does not edit the accepted manifest, relax
any spectral inequality, or replace accepted source files.

BUILDING THE MANUSCRIPT

The standalone eccentric_annuli_proof.tex contains the complete text,
including every analytic appendix and finite-certificate specification.
With a standard LaTeX installation, compile it twice:

    pdflatex -interaction=nonstopmode -halt-on-error eccentric_annuli_proof.tex
    pdflatex -interaction=nonstopmode -halt-on-error eccentric_annuli_proof.tex

The modular source is proof_main.tex with proof_foundations.tex,
proof_finite_certificates.tex and proof_parts/. Its build_proof.py uses
Pandoc to rebuild the analytic appendix snippets from their source notes;
no Pandoc run is needed to compile the supplied standalone manuscript.

FILE ORGANIZATION

The flat directory contains the Python/C sources, accepted JSONL,
CSV/CSV.GZ/NPZ data, summaries, completed logs, and manuscript sources.
proof_parts/ contains included manuscript sections. MANIFEST.sha256
lists the accepted files and is written after the bundle is finalized.
Generated .so files, root_bprime_stable, Python caches and reproduction_*
directories are not accepted certificate inputs and are not pinned
build products. Keep README.txt and reproduce.py with the bundle.
