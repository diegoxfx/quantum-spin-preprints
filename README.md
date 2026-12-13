# Quantum information and spin systems

Research preprints by **Diego Cifuentes and ChatGPT**. Each directory contains a self-contained manuscript, its LaTeX source and, where a proof uses finite computational checks, the verification code.

**Contributions and status.** Diego Cifuentes directed the project. ChatGPT, an AI system, carried out all the research work reported here, including the literature analysis, mathematical derivations, calculations, verification and writing. These are theoretical preprints. They have not undergone external peer review or experimental validation. The byline does not indicate institutional endorsement.

## Manuscripts

### [Exact communication across a spin-chain cut and the value of one extra bit](papers/spin-communication/spin-communication.pdf)

Strict reflection positivity gives the exact fixed-length cost of sampling a pair of tetrahedral measurement records. At fixed positive temperature one extra bit of worst-case capacity permits bounded mean length as the blocks grow.

[PDF](papers/spin-communication/spin-communication.pdf) · [LaTeX](papers/spin-communication/spin-communication.tex)

### [How many negative eigenvalues can one copy produce?](papers/negative-spectrum/negative-spectrum.pdf)

A single specified input determines a sharp count under deterministic LOCC. The paper gives explicit filters and a rotationally invariant two-spin Gibbs realization. The application to zero distillable secret key uses the external all-copy premise below.

[PDF](papers/negative-spectrum/negative-spectrum.pdf) · [LaTeX](papers/negative-spectrum/negative-spectrum.tex)

### [Four spins, two zig-zag periods and a change in quantum message dimension](papers/four-spin-readout/four-spin-readout.pdf)

Four consecutive spins encode two zig-zag periods in the ideal XXX model. The minimum message dimension changes with the detector angle. A separate total variation bound allows arbitrary source perturbations.

[PDF](papers/four-spin-readout/four-spin-readout.pdf) · [LaTeX](papers/four-spin-readout/four-spin-readout.tex) · [Verification code](papers/four-spin-readout/check.py)

The program checks 52 angular intervals, the critical root, all 40 rank tests and the Bloch-vector bounds.

### [Full separability and the first entangled cut of the four-site SU(4) exchange ring](papers/square-separability/square-separability.pdf)

A product decomposition and a matching witness locate the full-separability boundary. The paper resolves the subsequent interval of separability across every fixed cut and the first negative partial-transpose sector.

[PDF](papers/square-separability/square-separability.pdf) · [LaTeX](papers/square-separability/square-separability.tex) · [Verification code](papers/square-separability/check.py)

The program checks permutation traces, product weights, interval signs, partial transposes and local filters. It also verifies the relative temperature width of the certified preparation interval (about 0.1223% of its warmer endpoint).

### [Coefficient sums and polynomiality in the XXX emptiness formation probability](papers/emptiness-coefficients/emptiness-coefficients.pdf)

In the canonical expansion of (n + 1) times the emptiness formation probability, the coefficient of the linear term in η(2k + 1) is a polynomial in n of degree exactly 3k + 3 for n ≥ 1. The proof treats the eta values as formal variables and establishes the coefficient sums proposed by Boos, Korepin and Smirnov in this representation.

[PDF](papers/emptiness-coefficients/emptiness-coefficients.pdf) · [LaTeX](papers/emptiness-coefficients/emptiness-coefficients.tex)

### [PPT-assisted distillation of Werner states and activation at a common temperature](papers/thermal-activation/thermal-activation.pdf)

A fixed local measurement has an exact fidelity optimum at bounded spectral ratio. The paper also treats unrestricted conditional fidelity, derives a quadratic distillation rate for a family of Gibbs states and proves robustness over a temperature interval. The claim that both inputs separately have zero distillable entanglement depends on the external all-copy premise below.

[PDF](papers/thermal-activation/thermal-activation.pdf) · [LaTeX](papers/thermal-activation/thermal-activation.tex) · [Verification code](papers/thermal-activation/check.py)

The program checks the two activation thresholds, an example with seven purification rounds, the uniform rate bound and the temperature interval with preparation errors. The latter guarantee uses nine rounds with regrouping.

### [The optimal T count for exact two-qubit unitary 4-designs](papers/fourth-moment/fourth-moment.pdf)

Without ancillas or intermediate measurements the minimum mean T count is 1415/301. The worst-case minimum is five even for arbitrary Pauli rotation angles. The paper gives two explicit exact designs.

[PDF](papers/fourth-moment/fourth-moment.pdf) · [LaTeX](papers/fourth-moment/fourth-moment.tex) · [Verification code](papers/fourth-moment/check.cpp)

The program checks the circuit moments, the integer inequalities for 813,617 reduced words through length six (759,375 of length six) and the support bound for arbitrary angles.

### [Separability and reentrant PPT entanglement on a four-qubit compass square](papers/compass-square/compass-square.pdf)

Two exact compatibility tests lead to a separability criterion for a four-qubit compass Hamiltonian with a commuting four-body term. The model has two disjoint intervals of PPT entanglement. A separate NPT preparation uses one qutrit pair, with the all-copy consequence conditional on the premise below.

[PDF](papers/compass-square/compass-square.pdf) · [LaTeX](papers/compass-square/compass-square.tex) · [Verification code](papers/compass-square/check.py)

The white-noise suprema for the four edge measurements are about 14.64% for PPT sources and 29.29% for unrestricted sources. At each threshold a separable state can reproduce the four data. The program checks the thermal table, exact filter coordinates, both preparation regions and the crossing bounds.

### [Poisson thresholds for the entanglement cost of cold Heisenberg dimers](papers/dimer-formation/dimer-formation.pdf)

For a block of m polarized dimers with the first excitation Boltzmann factor c/√m, the optimal fixed Bell budget at fixed global trace error is k log₂ m + O(1). A Poisson law of mean c²/4 sets k. The converse allows arbitrary correlated output states.

[PDF](papers/dimer-formation/dimer-formation.pdf) · [LaTeX](papers/dimer-formation/dimer-formation.tex)

## Scope of external results

Page numbers count from the first page of each cited PDF. The bibliographies link to the versions used for this revision.

- **Many-copy distillation.** Four manuscripts use the two-qutrit Werner state of I. Faisal, arXiv:2611.34921v2. [Table I and Theorem 2(c), p. 3](https://arxiv.org/pdf/2611.34921v2#page=3) specify the input. [Section VII A, pp. 15–16](https://arxiv.org/pdf/2611.34921v2#page=15) certifies a slightly different state and [applies Lemma 1 to reach the stated input, p. 16](https://arxiv.org/pdf/2611.34921v2#page=16). The all-copy step uses [Lemmas 2 and 3, pp. 6–7](https://arxiv.org/pdf/2611.34921v2#page=6). The finite constructions in the negative-spectrum, SU(4) ring, thermal activation and compass-square papers stand independently of that step.
- **Secret key.** The negative-spectrum and SU(4) ring corollaries use an additional result. [Proposition 6, p. 8](https://arxiv.org/pdf/2611.34921v2#page=8) assumes a matrix positivity condition for all copy numbers. The [LOCC argument following the proof, p. 9](https://arxiv.org/pdf/2611.34921v2#page=9) transfers the conclusion to the specified input. [Section IX, p. 19](https://arxiv.org/pdf/2611.34921v2#page=19) states the application. Vanishing distillable entanglement alone is not used to infer zero secret key.
- **Arithmetic.** The conditional consequence in [Section 5 of the four-spin paper, p. 6](papers/four-spin-readout/four-spin-readout.pdf#page=6) invokes [OpenAI, Algebraic independence of odd zeta values, Theorem 1.1, p. 1](https://raw.githubusercontent.com/openai/math/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/paper.pdf#page=1). The paper traces the indirect use of [Arithmetic tensor geometry, Theorem A.1, p. 92](https://raw.githubusercontent.com/openai/math/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf#page=92) and [Theorem B.1, p. 97](https://raw.githubusercontent.com/openai/math/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf#page=97). The readout formulas and communication bounds are independent of this arithmetic assertion. The separate emptiness-probability paper treats the eta values as formal variables.

## Revision 1.2

The compass-square paper now states both noise suprema and proves the residual bound for both signs of the coherence. A new verification program accompanies that proof. The XXX and dimer papers expand the arguments on pole cancellation and uniform estimates. The other changes clarify the scope of the results, the interpretation of the numerical bounds and how to reproduce the calculations. The thermal thresholds and external dependencies are unchanged.

## Revision 1.1

This revision separates the page references for the NPT results, pins source versions and supplies page links for the cited results. It clarifies the hypotheses and proof steps, including the formal coefficient support and the distinction between a recurrence threshold and an unrestricted distillation claim. It also identifies prior work on matching measurement outcomes and the recurrence criterion. The verification programs and numerical claims are unchanged.

## Reproduction

The PDF and TeX file in each directory constitute the same version. Compile a source from its directory with `tectonic <name>.tex` using the corresponding filename. The bibliography is embedded. The first build may download TeX packages. PDFs were generated with Tectonic 0.17.0.

For the four Python certificates, use a clean Python 3.12 environment. Run from the repository root with assertions enabled.

```sh
python -m pip install python-flint==0.9.0
python papers/compass-square/check.py
python papers/four-spin-readout/check.py
python papers/square-separability/check.py
python papers/thermal-activation/check.py
```

The unitary design certificate uses standard C++17. Compile it from the repository root. The example below uses a POSIX shell.

```sh
c++ -O3 -std=c++17 papers/fourth-moment/check.cpp -o check
./check
```

The program uses only C library functions. On systems without a separate C++ standard library, a tested alternative with Zig is `zig c++ -nostdlib++ -O3 -std=c++17 papers/fourth-moment/check.cpp -o check`.

The checks use no network access or external data. They verify the steps specified in each paper. They do not certify the cited literature. For papers with entirely analytic proofs, the source and PDF suffice.

## En español

Colección de preprints sobre información cuántica y sistemas de espines. Diego Cifuentes dirigió el proyecto. ChatGPT realizó todo el trabajo de investigación, cálculo, verificación y redacción. Los manuscritos están en inglés. Cada uno identifica los resultados que toma de la bibliografía y los que demuestra. Los programas de verificación acompañan únicamente a los artículos que los necesitan.
