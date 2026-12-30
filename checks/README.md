# Nineteen unitary conjugations at Choi rank five

This is the computational part of the proof of the lower bound $M(5)\ge 19$. The verifier constructs a supporting Hermitian form on closed labeled hexagons of side lengths $(615,622,611,1974,1994,1963)$. It proves that exactly nineteen hexagons, up to rotation, maximize the form and that their nineteen rank-one Hermitian matrices are linearly independent over the reals. The article explains the deduction for channels and the upper bound.

The main theorem and the two further geometry tests have separate commands. Version 03 retains the proof verifier, the witness, the trace and the regeneration route of version 02. The new file is `src/geometry.py` and its output is in `reference/geometry.txt`.

## Minimal replay

From this directory, in a Python environment with pip, run

```sh
python3 -m pip install -r requirements.txt
python3 run.py
```

The only package needed is **python-flint 0.9.0**. The default route requires no C++ compiler, NumPy or SciPy. After installation, the replay runs offline. Keep Python assertions enabled. Both the launcher and the verifier refuse optimized mode. To use one worker, append `--jobs 1`. To check the integrity of the distributed files as well, append `--hashes`.

The last two messages on success are

```text
VERIFIED: exactly 19 maximizers with independent matrices.

All requested checks passed.
```

Any failed assertion, missing message or nonzero exit code calls for investigation. The proof uses the comparisons of interval enclosures in the program. The printed bounds are rounded for readability.

## Short additional checks for Sections 7 and 8

After the default proof, use the same environment to run

```sh
python3 src/geometry.py
```

This rechecks the local enclosures at 330 bits. The terminal success message is `Additional geometry checks passed.` The two replay commands are independent. In particular `--all` runs the main proof with regeneration and fault tests. Run the command above separately for the geometry.

* `angular_minor` uses rows 1, 2 and 3 of each of the first six four-row blocks in the Jacobian (zero-based offsets) and the first eighteen columns. The determinant lies in (386,387) on the radius 2^-39 box around the printed center. The probability projection in Section 8 uses this fact. The sphere of dimension 56 and the proof of the maximum do not need this extra computation.
* `nearest_boundary` uses the refined enclosure to project the uniform weights onto the hyperplanes where one weight vanishes. It checks the strictly closest omitted index and positivity of all other probabilities. This optimization is confined to the simplex facet.
* `nearby_symbol` reconstructs a different rank-five symbol admitting eighteen terms from the integer rows of `POINTS`. Divide every entry by 10^19. The first entry in each row is the weight, the next three entries are angles in radians. The first sign is positive, all other signs are negative. This gives an upper bound on the distance to the set admitting at most eighteen terms. The geometry program makes no claim to have found its minimum.

## Files and scope

| File | Role |
|---|---|
| `src/geometry.py` | Supplementary minor and distance checks |
| `reference/geometry.txt` | Example output from the geometry tests |
| `src/verify.py` | Self-contained verification of the local equations, the ranks and the global bound, using Arb balls |
| `data/table.txt` | The 76 decimal entries in the printed definition, in system order |
| `data/example.json` | Longer approximations, length vector, coordinate labels and angles |
| `data/trace.txt` | Proposed neighborhoods and subdivisions, with hints for testing every leaf |
| `reference/proof.txt` | Example output from the default proof |
| `src/build.py` and `data/seed.json` | Optional reconstruction via 114 equations with Lagrange multipliers |
| `src/cover.cpp` | Optional generator for the subdivision trace |
| `src/negative.py` and `data/symmetric.json` | Eleven fault-injection or convergence tests |
| `reference/all.txt` | Example output including regeneration and negative tests |
| `SHA256SUMS` | Digests of every distributed file except the manifest itself |

With python-flint installed, the command `python3 src/verify.py` needs only `src/verify.py` and the three files `table.txt`, `example.json` and `trace.txt` under `data/`.

## Reading the witness

Side indices in the paper start at one. Those in the arrays start at zero. Lengths are divided by 1974. This common scaling leaves the closure condition unchanged.

With $z_j=e^{it_j}$, fix $t_4=0$. Define
$$
 f=\sum_{1\le i<j\le5}
 [2P_{ij}\cos(t_j-t_i)-2R_{ij}\sin(t_j-t_i)].
$$
Here $P_{45}=0$ and $R_{45}=1$. The first nine entries of `table.txt` are $P_{ij}$ for pairs other than 45 in lexicographic order. The next nine give $R_{ij}$ in the same order. Entry 19 is the common height. The remaining 57 entries are the triples $(t_1,t_2,t_3)$ for contacts 1 through 19. All angles are in radians. The first contact uses the positive sign in chart 4 and the others use the negative sign. Each sign is the sign of the imaginary part of $z_q\overline w$, where the chart fixes side $p$ and solves closure for $q,r$ in cyclic order among sides 4, 5, 6.

The first Krawczyk test uses the exact decimal center from the paper with radius $2^{-39}$. The second takes the same 76 entries from the high-precision file rounded to the nearest multiples of $2^{-300}$ and uses radius $2^{-190}$. Both use 330-bit arithmetic. A strict containment test identifies the two solutions. The angles $t_5,t_6$ in the JSON record provide an additional comparison in chordal distance.

The verifier uses the following direct checks.

* `local` proves both inclusions, containment and negative definiteness of all nineteen Hessians. `phases` differentiates closure implicitly, and `system` assembles 19 blocks of four equations each.
* `rank` tests the determinant of nineteen Hermitian coordinate rows and the canonical minor obtained by deleting the fixed sine feature. It also checks a principal minor of the mean and the first five phase vectors directly.
* `global_check` checks that all nineteen coefficient and height enclosures used at 80 bits contain the corresponding 330-bit intervals. It validates each uniqueness box and passes every leaf of the reconstructed domain to the interval verifier.

On the fine box, `local` verifies $3.06744326214362<c<3.06744326214364$. Keeping the three short angles of contact 1 and taking the opposite sign in chart 4 gives a height strictly between 2.74120 and 2.74121. At every contact, the leading principal minors of orders 1, 2 and 3 of the negative angular Hessian exceed 0.147, 0.037 and 0.003, respectively. All these comparisons use Arb enclosures.

## Reading the global certificate

The first line in `trace.txt` gives the number of neighborhoods. Each of the next 31 lines consists of a contact number and a chart number (both zero-based), a sign, three centers and three radii. The decimal fields for these proposed boxes are parsed as binary64 values and then treated as exact dyadics. All inclusions, branch signs and bounds on the weighted row sums below are checked in Arb. The verifier may partition a neighborhood into equal subboxes and take the entrywise hull of the Hessian enclosures.

For a neighborhood $U$ with radii $b_i$, the uniqueness test bounds each weighted row sum
$$
 \frac{1}{b_i}\sum_{j=1}^3 b_j\sup_{x\in U}|(I-YH(x))_{ij}|,
$$
where $H$ is the angular Hessian and $Y$ is a fixed real matrix. To obtain $Y$, the verifier inverts the midpoint Hessian in Arb and takes the midpoint of each entry of the result. A strict upper bound below 1 proves uniqueness because a stationary point is already known to lie in $U$. For the distributed `data/trace.txt`, the verifier also checks that all 31 neighborhoods give bounds below 0.66 on the first attempt, using one enclosure per neighborhood without subdivision.

The number of neighborhoods and the stronger bound depend on the chosen boxes. A different cover might need subdivision or give a bound between 0.66 and 1. Failure of the extra margin check alone would give no evidence of a second stationary point. For this reason, `--all` verifies the regenerated trace in a separate directory using the ordinary criterion. The same applies to `python3 src/verify.py /path/to/other/data` when the trace is outside the distributed location. Both routes require every neighborhood to pass the strict contraction test and every leaf of the full cover to be justified.

The final line encodes six families of binary trees. In order, the fixed side is 4, 5 or 6. For each side, the signs are negative then positive. Each family starts with $26^3$ cubes of side $1/4$ covering $[-13/4,13/4]^3$. Their indices are lexicographic, with the last index running fastest. Every tree is read in prefix order, lower half first. The digits 0, 1, 2 split the corresponding free angle. Each split is checked in exact rational arithmetic on both children. No part of the final line may be left unread.

| Hint | Sufficient reason to dismiss a box |
|---|---|
| R | Every point has some other chart meeting the cutoff |
| V | The height is strictly below the certified common value |
| G | At least one component of the gradient, possibly after a linear transformation, cannot vanish |
| C | The box lies in a checked uniqueness neighborhood, allowing integer multiples of $2\pi$ |

Each hint merely suggests a test. Any successful test suffices. If necessary, the verifier further bisects the box. Unsuccessful refinement stops the computation with an error. For the supplied trace the original 334,664 nodes contain 220,060 leaves. The verifier subdivides 252 of these and proves all 220,312 resulting terminal boxes. The original hint counts can therefore differ from the counts of actual proofs.

## Optional regeneration and negative tests

```sh
python3 run.py --all --jobs 4
```

This first runs the full verifier on the supplied data. It then builds a new set of inputs in a temporary directory, verifies those inputs from scratch and runs the negative tests. The original files remain unchanged. The C++17 compiler is selected from `CXX`, `g++` or `clang++`. Use a compiler with the usual Unix math library. The reference run used Linux x86-64, CPython 3.12.16, python-flint 0.9.0, FLINT 3.6.0 and GNU g++ 14.2.0.

The reconstruction starts with a short numerical seed. It solves an independent system in four angles and one multiplier per contact at 360 bits, certifies a radius $2^{-200}$ box, checks all 20 maximal minors of its evaluation matrix, and checks the chart signs and the inclusion of its projection into each fine 76-variable box. The support function and the exact contacts agree by uniqueness. The generator is a way to reproduce the data from a short approximation. Finding the initial seed is a separate numerical search.

The C++ code uses double-precision intervals, second-order differentiation of the explicit closure formulas and padded system trigonometric evaluations to propose an efficient cover. No accuracy assumption on the C++ trigonometric functions is needed in the proof. The entire trace must pass the Arb verifier even if its byte representation differs on another platform. The two paths share the length vector and the geometric chart identities, and the final global certification uses Arb in both paths.

The fault-injection tests remove four contacts one at a time, perturb a center, try two unsuitable Newton seeds and give four alternative hints to a box containing a contact without a uniqueness neighborhood. Failure of a Newton iteration is a diagnostic only. It proves no impossibility for a different length vector or a different symmetry class.

## What must be trusted

The proof depends on the mathematical reductions in the article, the source of the verifier, ordinary Python execution and the correctness of the Arb arithmetic in FLINT through python-flint. It has not been formalized in a proof assistant. No sampling or tolerance-based decision is used to establish a maximum, a sign, a rank or the coverage of the domain.
