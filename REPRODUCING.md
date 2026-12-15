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

The last command runs the manifest, every Python entry point under `papers/` and the four C++17 programs. It works offline once dependencies and the compiler are installed. It excludes the separate two-qutrit check below. Select `--python` or `--cpp` for just one language. Repeat `--paper` to combine directories. Each script runs in its own source directory in a fresh process. Compiled binaries are temporary. Some verifiers print diagnostics in Spanish.

For C++ use a GCC- or Clang-compatible executable on `PATH` as `c++`, set `CXX` to its executable path, or set `ZIG` to the path of the Zig executable. If `ZIG` is set it takes precedence. The tested Windows build used Zig 0.14.1, C++17, optimization level 3, floating-point contraction disabled and no fast-math options. For example, in PowerShell with Zig on the search path, run

```powershell
$env:ZIG = (Get-Command zig).Source
python -B verify.py --cpp
```

The release was checked with Python 3.12.16 and the versions in [requirements.txt](requirements.txt). Keep assertions enabled. Do not set `PYTHONOPTIMIZE` or pass `-O`. For an individual script run `python -B script.py` in its own directory. The integer and interval checks do not need a numerical optimizer.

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
| [bell-crossing](papers/bell-crossing/) | Integer tests of finite identities and count thresholds, algebraic and numerical checks of filters, phases and stopping bounds. `check_horizon.cpp` concerns a specified class of count tests. The [adjacent-site note](papers/bell-crossing/vecinos/README.md) has two Python scripts and one C++ certificate. Its fixed continuation order matters. |
| [triangle-sectors](papers/triangle-sectors/) | Run `verificar_ppt_igualdad.py` without arguments for the full set, including the eight-copy correction, and `verificar_tres.py` for the three-outcome problem. Keep all nine `.json.xz` files next to the scripts. Cases six and seven are the largest. All larger sizes use an analytic product rule. |
| [werner-threshold](papers/werner-threshold/) | `cert512.py` reads `tree512.txt` for the rational certificate at 5/12. The remaining scripts check the angular, high-ratio, plane and budget inequalities. |
| [thermal-key](papers/thermal-key/) | `check.py`, `derived.py`, `switches.py` and `local_test.py` include interval bounds. `filter_exact.py` and `check_no_parity.py` perform exact calculations. `matrices.py` checks small dense examples numerically. `rehearsal.cpp` runs synthetic tests only. It supplies neither operational cryptography nor experimental data. |
| [channel-activation](papers/channel-activation/) | Includes rational witnesses and interval bounds, including `matricial/verify_matrix.py` near the transition. `direct.py` is a numerical diagnostic. The analytic equivalence does not follow from the numerical tests. |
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
