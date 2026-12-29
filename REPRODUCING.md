# Reproducing the results

The proofs are in the manuscripts. The supplied programs perform finite arithmetic checks, numerical cross-checks and synthetic protocol tests. These roles differ. A successful process exit is never a substitute for an analytic argument or an experiment.

## Quick start

Start in the repository root. Use a fresh Python 3.12 environment with assertions enabled. On Windows the Python executable inside a virtual environment is `.venv\Scripts\python.exe`. On Unix it is `.venv/bin/python`. Activate it or call that executable explicitly. The manifest check alone uses the standard library.

```sh
python -m venv .venv
```

After activation, run the following commands.

```sh
python -B verify.py --hashes
python -m pip install -r requirements.txt
python -B verify.py --python --paper werner-threshold
python -B verify.py --all
```

The last command checks the manifest and runs 165 standalone Python checks and 16 C++17 kernels in `papers/`. Six additional Python drivers handle compiled checks, giving 171 Python checks in the final count. Some drivers also call subsidiary scripts. The full run includes the large finite search described below. The run is offline once the dependencies and compiler are installed. The separate two-qutrit check below requires the original data file.

Use `--python` for standalone Python checks or `--cpp` for compiled checks and their drivers. Repeat `--paper` to combine directories. The driver selects the working directory for each script and builds the binaries and intermediate tables in temporary directories. For the complex triangular certificate `--jobs N` sets the number of simultaneous processes, with a default of four.

For the full run, use Zig or a recent Clang with signed 128-bit integers, arithmetic signed right shifts and support for the C++ extension `_BitInt` up to 2,048 bits. The neighboring support and extended plateau certificates use this extension. Set `ZIG` to the Zig executable path or set `CXX` to the Clang C++ executable path. `ZIG` takes precedence. The Windows checks used Zig 0.14.1 and C++17 without fast-math options. The main driver uses `-O3 -ffp-contract=off` for the kernels it compiles directly. The individual drivers specify their own flags. The rank-crossing driver uses `-O2 -ffp-contract=off -ftrapv`, and the neighboring support kernels use integer arithmetic at `-O3`. For example, in PowerShell with Zig on the search path, run

```powershell
$env:ZIG = (Get-Command zig).Source
python -B verify.py --cpp
```

The release was checked with Python 3.12.16 and the versions in [requirements.txt](requirements.txt). Keep assertions enabled. Do not set `PYTHONOPTIMIZE` or pass `-O`. For most individual scripts run `python -B script.py` in the corresponding directory. For a paper with a compiled or multi-stage certificate, use the main driver as shown below. The integer and interval checks do not need a numerical optimizer.

## Four-laboratory Bell certificates

For the four-qubit filters, residual memories and link bounds, run

```sh
python -B verify.py --python --paper bell-filtering --paper bell-memory --paper bell-link-bounds
```

These directories add eight Python invocations. One runs the examples in the filtering module and seven run dedicated checks. Only `papers/bell-filtering/verify_interval.py` is needed for a computer-assisted proof in these three papers. That certificate uses the Python standard library. The second interval in Section 10 has an analytic proof.

Run the main checks for the prepared family and the unitary graph results separately if desired.

```sh
python -B verify.py --python --cpp --paper bell-plateau
python -B verify.py --python --paper bell-onsets
python -B verify.py --python --cpp --paper bell-ranks --paper bell-neighbors
python -B verify.py --python --paper bell-coincident
python -B verify.py --python --cpp --paper unitary-graphs --jobs 4
python -B verify.py --python --paper bell-interconversion --paper bell-statistics --paper bell-posteriors
```

For [the plateau](papers/bell-plateau/), `loc/check.py` needs a little-endian machine and a compiler supporting signed 128-bit integers and arithmetic signed right shifts. It verifies the polynomial data, constructs temporary tables and runs `loc/verify.cpp` over both supplied trees. The final cumulative counts are **214,886 nodes and 886,048,020 checks**, at depth 43. This is a long calculation. The main driver runs `sep/upper.py` before `sep/continuous.py` and `sep/table.py`. The three scripts in `threshold/` run with that directory as their working directory so that the unrestricted check can read `all.txt`. The paper gives the interpretations of the input tables.

The full-interval extension in `bell-plateau/ranges/check.py` builds two kernels. The angular calculation ends at **206,720 nodes and 598,149,777 checks**. These totals are separate from the original calculation above.

For [the three thresholds](papers/bell-onsets/), `certificates/verify.py` runs 19 subsidiary checks, including the complex, real and restricted-metric branches. It counts as one standalone Python check. Use the driver to preserve the subdirectories and parameters. For [neighboring supports](papers/bell-neighbors/), `check.py` first checks weights and radii and then builds and verifies the angle, high-contrast and quartic tables in a temporary directory.

For [the unitary graphs](papers/unitary-graphs/), the runner compiles the complex triangular check and passes the executable to `check_boxes.py`. All **496 boxes** must pass. The separate real triangular check covers 31 closed slabs in each of two orientations. Floating-point calculations only suggest candidate multipliers. The final exclusions use integer tests. The number of subdivisions can vary by compiler.

### Finite search with changing bases

For [fixed support bases and adaptive measurements](papers/bell-grid/), the full test and its shorter alternative are

```sh
python -B verify.py --python --cpp --paper bell-grid
python -B verify.py --python --cpp --paper bell-grid --grid-small
```

The first command runs the exact sign calculation, the determinant objective at M = 1, 2 and 3, the arithmetic comparison at M = 2 and independent orbit counts at all three sizes. The second skips only the large M = 3 dynamic program. Both C++ sources must be in the same directory. They require a 64-bit compiler with signed 128-bit integers and the C++ standard library. Keep assertions enabled. The driver checks the exact numerators and orbit counts, including the arithmetic objective of 2352/8192.

| M | States | Actions inspected | Determinant payoff |
| --- | ---: | ---: | ---: |
| 1 | 75 | 1,736 | 8/32 |
| 2 | 131,549 | 6,512,434 | 128/512 |
| 3 | 25,341,474 | 7,902,854,102 | 648/2592 |

Allow several gigabytes of free memory and substantial CPU time for M = 3. Section 11 gives standalone compilation instructions. To reproduce the additional comparison with at most two live children, run `./full 3 1 1` in place of `./full 3 1 2` after compilation. This optional comparison has the same payoff and 5,328,525,846 actions. The finite calculation gives no approximation guarantee for larger alphabets.

### Protocol order and conditional bounds

The following groups select the stopping, measurement-order and readout checks. The two uses of 1/8 in the waiting and first-interference papers concern different experiments.

```sh
python -B verify.py --python --paper bell-weak --paper bell-entry --paper bell-waiting --paper bell-traces
python -B verify.py --python --paper bell-posteriors --paper bell-signals --paper tunable-pairs
python -B verify.py --python --paper bell-dispersion --paper bell-angles --paper unitary-variance --paper bell-columns --paper bell-obstruction
```

## Adaptive singlet extraction

```sh
python -B verify.py --python --paper antisymmetric-weights --paper antisymmetric-stars
```

[Weighted extraction](papers/antisymmetric-weights/) includes exact examples and numerical tests of the matrix formulas. For [the unbounded-turn protocol](papers/antisymmetric-stars/), the two `renewal` scripts check cycle identities, `game_four.py` checks the algebraic four-turn value and `game_tree.py` checks an explicit feasible strategy. The numerical `check_tags.py` reconstructs the four-party branches and verifies truncation probabilities and mean durations for two pure inputs. These numerical tests supplement the analytic arguments.

## Four-party antisymmetric-pair certificate

This certificate uses two data tables included in [the paper directory](papers/antisymmetric-pair/). Run both parts from the repository root.

```sh
python -B verify.py --python --cpp --paper antisymmetric-pair
```

The first part checks the short-horizon identities, root intervals and explicit strategies. It passes `triangles.txt` to `check_long.py` for the long strategy. In the second part the local `verify.py` interpolates rational factors from `a8.txt` and calls the integer kernel in `verify.cpp`. Use a 64-bit GCC or Clang compatible compiler with signed 128-bit integer support. The runner builds a temporary `verify.dll` on Windows or `verify.so` elsewhere. The expected final count is **40,091,898** matrix tests. The certified lower bound 1.355004437477 and upper bound 1034480380415/750000375001 are normalized game values. Divide by 2 + λ for physical response probabilities.

## Two-qutrit certificate

The [shared supplement](supplements/werner-certificate/werner-certificate.pdf) uses **Islam Faisal's** rational data for local dimension three from [arXiv:2611.34921v2](https://arxiv.org/abs/2611.34921v2). The data remain at their source. Run **one** of the following. The first command requests network access to arXiv. The second uses a local copy of the original JSON file.

```sh
python -B verify.py --werner-download
python -B verify.py --werner-data /path/to/d3.json
```

The download option reads [the versioned source](https://arxiv.org/src/2611.34921v2), selects only `code/certificates/d3.json` in memory and runs the local checkers. No code from the archive is executed. The member must have 10,691,479 bytes and SHA-256 `8c60991127edb41274b586aff86abcf233ee40e8865256ccb97f73535b5b7a36`. The archive SHA-256 observed for this release was `d8eeed7e764cdb6f356eb8b77d13d2e5be06cff0bb870956caf8159c617874e1`. The member digest is authoritative if the tar container changes.

Three steps should pass in [the supplement directory](supplements/werner-certificate/).

1. `output.py` recovers the rational coefficients and the exact local depolarization by direct occupation sums.
2. `dense.py` compares 92 entries per matrix against a degree-one calculation of order 162. This checks the representation conventions on a small example.
3. `audit.py` uses `blocks.py` to reconstruct the full forms and checks 139 plus blocks, 139 minus blocks and 145 transposed blocks. Schur elimination and the characteristic-polynomial test reuse the same reconstructed forms. The rank deficit of the minus form is nine.

The all-copy argument, operational assumptions, public transcript and security proof appear in Sections 3–6 of the supplement. The reconstruction is computer-assisted and has not been formalized in a proof assistant.

## What the paper programs check

| Folder | Main check and its limits |
| --- | --- |
| [bell-crossing](papers/bell-crossing/) | The scripts check finite identities, record thresholds, filters, phases and stopping bounds. `check_joint_phase.py` verifies the discriminant identity and 78 positive coefficients for the adjacent phase product. `check_horizon.cpp` concerns a specified class of count tests. |
| [bell-filtering](papers/bell-filtering/) | `bell_filter.py` works with certified rational Jordan data. `verify_interval.py` checks the Section 9 polynomial, Gram identities and sign certificates exactly. `verify_example.py` enumerates all histories in Section 11. `verify_filter.py` tests the fidelity calculation, calibration and a single filter. `verify_frequency.py` tests the adaptive protocol and the optimal rates. |
| [bell-memory](papers/bell-memory/) | `verify_memory.py` checks the two-cut projection, tangent and determinant calculations, finite constants and example sequences. Section 9 concerns physical memories after tracing out the data. |
| [bell-link-bounds](papers/bell-link-bounds/) | `verify_links.py` checks threshold and posterior constructions, full-rank perturbations and 128 records. `verify_cycles.py` checks the rational bounds in Section 5, output blocks, symmetries and examples of one-site convexity. Theorem 5.2 requires its specific family or the stated neighborhood. |
| [bell-posteriors](papers/bell-posteriors/) | `check_bound.py` verifies the rational inequalities excluding 0.297719. The cap calculation uses 108 intervals and 1,049 boxes. The final strict margin exceeds 0.00000084. The separate gap for vanishing imaginary interference is analytic. |
| [bell-weak](papers/bell-weak/) | `check_weak.py` checks the absorbing walk, transfer inequalities and terminal equations exactly. `check_endgames.py` combines numerical tests of the final filters with exact rational checks of the bias example. |
| [bell-entry](papers/bell-entry/) | `check_entry.py` tests the preparation formulas exactly. `check_timing.py` verifies 256 sign tables. The integer interval proof in `check_eight.py` uses 1,801 boxes at maximum depth 23 for the equal-probability question count. |
| [bell-waiting](papers/bell-waiting/) | `check_gain.py` verifies the branch effects, an explicit gain and polynomial signs for a nondiagonal protocol. The two orders are defined in Section 7. The transition in Section 14 concerns a specified strategy. |
| [bell-traces](papers/bell-traces/) | `check_triangle.py` checks the constants in the first analytic bound. `check_phase.py` verifies the rational inequalities for the stronger estimate, including 14 Bernstein rectangles. The stopping condition is essential. |
| [bell-dispersion](papers/bell-dispersion/) | `check_dispersion.py` compares 1,500 physical answers and transformed quadratic forms numerically. The general bound and Gram test are analytic. |
| [bell-grid](papers/bell-grid/) | `check_five.py` checks eight prefixes, 80 marks and five radical sums exactly. The two C++ files evaluate the finite alphabets and count symmetry orbits. See the [finite search](#finite-search-with-changing-bases) above. |
| [bell-signals](papers/bell-signals/) | `check_signals.py` tests the phase and readout constructions numerically. The four other scripts certify the contact, corrected bound, stability constants and single-edge obstruction by exact arithmetic. The corrected estimate uses 52 boxes at maximum depth eight. |
| [tunable-pairs](papers/tunable-pairs/) | `check_tuned.py` uses fractions for 116 separable examples and 33 sets of 64 local records. The local gap follows from the proofs in the paper. |
| [bell-angles](papers/bell-angles/) | `check_response.py` verifies the polynomial inequalities for the response bound. `check_five.py` cross-checks the five-stage proof with NumPy. `check_six.py` compares two cuts of a protocol with 19,968 terminal records by exact arithmetic. |
| [unitary-variance](papers/unitary-variance/) | `check_intervals.py` verifies the scalar certificate with 2,255 terminal boxes. `check_variance.py` cross-checks finite distributions and higher-dimensional examples using rational arithmetic. |
| [bell-columns](papers/bell-columns/) | `check_columns.py` checks scalar identities, four protocols from identity and two complete product sums. The optimization in the theorem also varies the initial effects. |
| [bell-obstruction](papers/bell-obstruction/) | `check_step.py` tests the first separable instrument, the associated probabilities and the obstruction for mixed differences. The proofs are analytic. |
| [bell-restrictions](papers/bell-restrictions/) | `check_polynomials.py` checks two scalar polynomials. `check_scalar.py` verifies the identities used for the joint instrument. `check_sep.py` tests the 32 successful product maps and 256 diagonal cells. |
| [bell-patterns](papers/bell-patterns/) | `check_patterns.py` verifies identities for separate concavity, success values and angular evaluation in SymPy. `check_angles.py` brackets the root and 1/(2H) by rational Taylor bounds. The exclusion of an extremizing sequence is analytic. |
| [bell-seven](papers/bell-seven/) | `check_determinant.py` uses the standard library to check `squares.json`. Expect 104 Gram certificates, 1,160 positive definite blocks, 15,917 pivots and 2,508 nonzero power coefficients. `check_scalar.py` checks the scalar expansions with SymPy. |
| [bell-ranks](papers/bell-ranks/) | `certificate.cpp` uses outward integer rounding in six variables. The reference run visited 159,949 boxes, with 2,692 empty, 77,283 verified, zero open and maximum depth 66. `flat_determinant.py` and `flat_identities.py` check the flat-link identities. The additional driver `crossing/check.py` runs symbolic checks and an interval calculation with 78,545 nodes. |
| [unitary-graphs](papers/unitary-graphs/) | `check_root.py` verifies the two polynomial certificates for the graph game. `edge.py` checks the spectral comparisons for H ≤ 3/10. `check_graphs.py` retains the five earlier JSON certificates and 1,779 Bernstein boxes. See the two triangular calculations above. The four `turn_*.py` scripts treat four graphs, including a separate 1,783-box profile check. |
| [bell-coincident](papers/bell-coincident/) | The three scripts check the separable construction, the restricted phase orbits and the weighted sector bound. |
| [bell-plateau](papers/bell-plateau/) | The local, separable and threshold calculations are described above. `loc/robust.py` checks the imperfect-output constants. The statistical tests use the endpoint intervals from `sep/table.py`. |
| [bell-interconversion](papers/bell-interconversion/) | `exact.py` encloses the separable probability for the forward conversion from ratio 3 to ratio 4 by rational arithmetic. The general conversion laws and the martingale theorem are analytic. |
| [bell-statistics](papers/bell-statistics/) | `finite.py` encloses binomial tails for the order restriction, verifies the simple-null lower bounds and checks two sufficient tests for unrestricted local trials on prepared states. `quantiles.py` checks constants in the limiting comparison. |
| [marginal-recovery](papers/marginal-recovery/) | `check.py` checks finite edge cancellations and matrix examples. `check_sectors.py` checks the separable budgets and samples finite decoders. `certificate.py` uses a Bernstein certificate for a receiver measurement confined to the qutrit. |
| [qubit-helper](papers/qubit-helper/) | `check.py` tests scalar formulas, finite operators and binary messages. `concurrence.py` encloses the largest gain using rational arithmetic and samples the decoder and concurrence formulas. |
| [merging-feedback](papers/merging-feedback/) | `binary.py` checks integer bounds on the binary tests and the deadline calculations. `check.py` checks merging examples and moments. The unbounded saving is proved analytically. |
| [unital-simulation](papers/unital-simulation/) | `budgets.py` encloses finite environment budgets using rational arithmetic. `check.py` tests channel witnesses and displays finite error estimates. The asymptotic expansion is proved in the paper. |
| [coherent-recovery](papers/coherent-recovery/) | `checks.py` tests the recovery and discrimination formulas numerically. `monitor.py` tests the detector models. `adaptive.py` checks finite testing bounds for the stated alternatives and records, including the 103-trial comparison. |
| [qutrit-retransmission](papers/qutrit-retransmission/) | `check.py` tests the recursive decoder, the intermediate recovery problem and sample storage and deadline calculations. Necessity of two persistent qutrits for the fixed encoder and schedule is proved in the paper. |
| [antisymmetric-pair](papers/antisymmetric-pair/) | See the [two-part verification](#four-party-antisymmetric-pair-certificate) above for the strategy and upper bound. |
| [exchange-crossing](papers/exchange-crossing/) | `check_exchange.py` tests small instances of the exchange, code, geometry, flag and Bell constructions. It does not verify the asymptotic inputs. |
| [coherent-erasure](papers/coherent-erasure/) | `check_interference.py` tests finite communication protocols, masks, tomography and intensity profiles numerically. |
| [heralded-closure](papers/heralded-closure/) | `check_four.py` cross-checks the analytic four-outcome formula at 43 rational parameters through depth 18. |
| [diamond-rates](papers/diamond-rates/) | `check_cycle.py` tests the four-label cycle by exact rational calculations for turn budgets from 3 to 20. |
| [locc-turns](papers/locc-turns/) | `certificate.py` reads the 82 instructions of `table.tex` and checks local splits, Bell conditions and interpolation with fractions. The three selected trees have 52, 356 and 164 useful leaves. |
| [qubit-exclusion](papers/qubit-exclusion/) | `check_minors.py` verifies the determinant polynomial at 145 integer arguments using the degree bound in the paper. `examples.py` reproduces numerical examples with NumPy. |
| [locc-fourth-power](papers/locc-fourth-power/) | `support.py` checks exact linear and tangent-space constraints in SymPy. `protocol.py` compares output matrices numerically. `coefficient.py` independently computes contact losses with decimal arithmetic. |
| [spin-screening](papers/spin-screening/) | `check_series.py` checks small spin systems. `check_xx.py` uses ball arithmetic for XX entropy differences. To include the additional distance-80 rows, run `python -B check_xx.py --long` in this directory. |
| [squared-influences](papers/squared-influences/) | `check_metric.py` uses six three-qubit examples to test the curvature identity, endpoint order and geometric-mean comparison numerically. This does not bound the uniform constants. |
| [weighted-transport](papers/weighted-transport/) | `check.py` compares the binomial formula with small dense calculations and evaluates finite examples. The uniform tail bounds are analytic. |
| [pauli-rotations](papers/pauli-rotations/) | Keep all four Python files together. They check the algebraic optimum, integer lower bounds, facets and rational vertices for the diamond-error tradeoff. |
| [triangle-sectors](papers/triangle-sectors/) | Run `verify_ppt_equality.py` without arguments for the full set, including the eight-copy correction, and `verify_three.py` for the three-outcome problem. Keep all nine `.json.xz` files next to the scripts. Cases six and seven are the largest. All larger sizes use an analytic product rule. |
| [werner-threshold](papers/werner-threshold/) | `cert512.py` reads `tree512.txt` for the rational certificate at 5/12. The remaining scripts check the angular, high-ratio, plane and budget inequalities. |
| [thermal-key](papers/thermal-key/) | `check.py`, `derived.py`, `switches.py` and `local_test.py` include interval bounds. `filter_exact.py` and `check_no_parity.py` perform exact calculations. `matrices.py` checks small dense examples numerically. `rehearsal.cpp` runs synthetic tests only. It supplies neither operational cryptography nor experimental data. |
| [channel-activation](papers/channel-activation/) | Includes rational witnesses and interval bounds, including `matrix/verify_matrix.py` near the transition. `direct.py` is a numerical diagnostic. The analytic equivalence does not follow from the numerical tests. |
| [channel-orders](papers/channel-orders/) | `check_orders.py` and `check_cost.py` test information, comparison and localization formulas numerically. `check_example.py` checks the separating example. Arbitrary references and copy numbers are handled analytically. |
| [erasure-blocks](papers/erasure-blocks/) | `check_cube.py` tests finite cube instances. The dimension bounds and asymptotic regimes are proved in the text. |
| [fourth-moment](papers/fourth-moment/) | `check.cpp` enumerates short circuits with exact integer arithmetic and tests both constructions. |
| [compass-square](papers/compass-square/), [square-separability](papers/square-separability/), [thermal-activation](papers/thermal-activation/), [four-spin-readout](papers/four-spin-readout/) | The local `check.py` verifies the finite inequalities specified by each manuscript. It does not test the shared Werner witness. |

The other manuscripts have no separate numerical test requirement. See the proofs and cited results in their PDFs. In particular, the code in this project does not certify the external asymptotic tensor theorems or the arithmetic independence argument.

## Rebuilding a PDF

Each main TeX file has the same stem as its directory. Compile in a copy of that directory to preserve the distributed PDF and its checksum. All included TeX sections are local to the directory. For example, in a copy of [the four-laboratory paper](papers/bell-crossing/) run

```sh
tectonic -X compile --keep-logs bell-crossing.tex
```

The release used Tectonic 0.17.0. A first build can require downloading TeX packages. PDF byte hashes identify the distributed files. Rebuilding may change metadata and font subsets. Compare content, pagination and resolved references when checking a rebuild.

[SHA256SUMS](SHA256SUMS) covers every tracked release file except itself. Source text uses UTF-8 with LF line endings. The manifest checks content integrity against a trusted copy of the release. It is not a digital signature.
