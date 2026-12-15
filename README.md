# Quantum information and spin systems

**Diego Cifuentes and ChatGPT** · 15 December 2026 · [Versioned collection](https://github.com/diegoxfx/quantum-spin-preprints/tree/preprints-2026-12-15) · [BibTeX](preprints.bib) · [Reproduction](REPRODUCING.md) · [Revision notes](REVISIONS.md) · [En español](#en-español)

This collection contains **16 theoretical preprints** and one shared technical supplement. Seven manuscripts are new (v1.0) and nine revise earlier preprints (v1.3). Each title opens the PDF. The source link includes the LaTeX files and the computational material for that paper.

Diego Cifuentes directed the project. ChatGPT, an AI system, carried out all the research work reported here, including literature analysis, mathematical derivations, calculations, verification and writing. The byline records these roles. The manuscripts have not undergone external peer review or experimental validation and imply no institutional endorsement.

### Where to start

- For the **four laboratories**, see the [main bounds and their assumptions](papers/bell-crossing/bell-crossing.pdf), especially §§6–7 and 13–19. The unrestricted multi-round LOCC optimum remains open. The [Spanish technical note](papers/bell-crossing/vecinos/README.md) treats a specified continuation at adjacent sites.
- For the **thermal results**, the [common-temperature protocol](papers/thermal-activation/thermal-activation.pdf) fixes two Hamiltonians. The [spectral threshold](papers/werner-threshold/werner-threshold.pdf) optimizes over all finite helper dimensions and local filters. The [secret-key paper](papers/thermal-key/thermal-key.pdf) studies a different operational task.
- For the **two-qutrit input**, start with [the shared verification](supplements/werner-certificate/werner-certificate.pdf) and [its code](supplements/werner-certificate/). It reconstructs Faisal's rational witness, converts it to the input used here and proves separate statements for all copy numbers about entanglement and secret key.

## Bell discrimination and multipartite resources

| Manuscript | Version | Main result |
| --- | --- | --- |
| [Heralded Bell discrimination with a coherent choice of pairings](papers/bell-crossing/bell-crossing.pdf) · [Source](papers/bell-crossing/) | 1.0 · 71 pp. | For one pair per diagonal with equal weights, full coherence and no extra GHZ bits, the exact local response has supremum at least 1/4 and strictly below 0.31. Separable instruments attain 1/3. |
| [Exact GHZ cost of reading spin sectors on a triangle under PPT measurements](papers/triangle-sectors/triangle-sectors.pdf) · [Source](papers/triangle-sectors/) | 1.0 · 12 pp. | The exact GHZ dimension for reading singlet versus triplet on every edge under complete PPT measurements is 4ᵐ + 1 for m = 1 through 4 and 4ᵐ thereafter. |

## Thermal states, activation and secret key

| Manuscript | Version | Main result |
| --- | --- | --- |
| [Spectral cost of activating a Werner pair with arbitrary local filters](papers/werner-threshold/werner-threshold.pdf) · [Source](papers/werner-threshold/) | 1.0 · 22 pp. | For one Werner pair of local dimension d ≥ 3 with swap expectation −p, 0 < p ≤ 3/31, a freely chosen independent full-rank PPT helper permits conditional singlet fidelity above 1/2 exactly when the spectral-ratio budget exceeds three. |
| [PPT-assisted distillation of Werner states and activation at a common temperature](papers/thermal-activation/thermal-activation.pdf) · [Source](papers/thermal-activation/) | 1.3 · 12 pp. | Two fixed Hamiltonians at a common temperature give a positive joint distillation rate where both individual entanglement rates vanish. The protocol includes bounds for preparation errors. |
| [Secret key from a thermal spin square and optimal tests for PPT key states](papers/thermal-key/thermal-key.pdf) · [Source](papers/thermal-key/) | 1.0 · 30 pp. | The optimal key rate after a fixed binary readout of parity-symmetric PPT states, exact discrimination tests and trusted finite key protocols. One design produces 512 gross bits on acceptance from 750,000 systems. |
| [Separability and reentrant PPT entanglement on a four-qubit compass square](papers/compass-square/compass-square.pdf) · [Source](papers/compass-square/) | 1.3 · 10 pp. | Exact separability criteria and two disjoint intervals of PPT entanglement on cooling. Specified NPT preparations have zero distillable key across the stated cut. |
| [Full separability and the first entangled cut of the four-site SU(4) exchange ring](papers/square-separability/square-separability.pdf) · [Source](papers/square-separability/) | 1.3 · 8 pp. | Full separability and bipartite separability have different thresholds. The alternating cut acquires fifteen negative eigenvalues and has a certified zero-key interval. |
| [How many negative eigenvalues can one copy produce? Partial transpose, deterministic LOCC and two-spin Gibbs states](papers/negative-spectrum/negative-spectrum.pdf) · [Source](papers/negative-spectrum/) | 1.3 · 7 pp. | One-copy LOCC achieves the maximal negative count allowed by the input. In m × n dimensions, both distillable rates can vanish simultaneously at (m − 2)(n − 2) negative eigenvalues for m,n ≥ 3. |

## Channels and finite-block communication

| Manuscript | Version | Main result |
| --- | --- | --- |
| [A universal erasure helper and the limits of private and quantum activation](papers/channel-activation/channel-activation.pdf) · [Source](papers/channel-activation/) | 1.0 · 37 pp. | A fixed qubit erasure helper tests positivity of assisted capacity. A noisy six-Pauli family separates non-antidegradability from activation by an antidegradable helper. |
| [Complete comparisons of quantum channels by information and monotone metrics](papers/channel-orders/channel-orders.pdf) · [Source](papers/channel-orders/) | 1.0 · 23 pp. | Complete channel comparisons, quantitative costs for detecting violations, and a five-input separation from a common signed lift. The binary-source application optimizes a converse bound. |
| [Finite-block quantum communication at and above half erasure](papers/erasure-blocks/erasure-blocks.pdf) · [Source](papers/erasure-blocks/) | 1.0 · 18 pp. | With no side communication, the optimum message dimension changes scale at a critical fidelity. The paper distinguishes general converses from results with an excitation cutoff. |

## Spin chains and entanglement cost

| Manuscript | Version | Main result |
| --- | --- | --- |
| [Exact communication across a spin-chain cut and the value of one extra bit](papers/spin-communication/spin-communication.pdf) · [Source](papers/spin-communication/) | 1.3 · 8 pp. | For the antiferromagnetic Heisenberg chain at positive inverse temperature, exact one-way sampling on two adjacent n-site blocks with tetrahedral readout costs 2n classical bits at fixed length without prior shared resources. A cap of 2n + 1 allows bounded mean length at fixed positive finite temperature. |
| [Four spins, two zig-zag periods and a change in quantum message dimension](papers/four-spin-readout/four-spin-readout.pdf) · [Source](papers/four-spin-readout/) | 1.3 · 6 pp. | Three moments encode two zig-zag periods. Rotating two axes changes the minimum quantum message dimension. The arithmetic consequence is conditional. |
| [Coefficient sums and polynomiality in the XXX emptiness formation probability](papers/emptiness-coefficients/emptiness-coefficients.pdf) · [Source](papers/emptiness-coefficients/) | 1.3 · 12 pp. | Coefficient sums, an inhomogeneous derivative and exact polynomial degrees in a fixed formal expansion of the XXX emptiness formation probability. |
| [Poisson thresholds for the entanglement cost of cold Heisenberg dimers](papers/dimer-formation/dimer-formation.pdf) · [Source](papers/dimer-formation/) | 1.3 · 10 pp. | A Poisson quantile determines the asymptotic entanglement cost at fixed global trace-distance tolerance in the stated cooling regime. |

## Quantum circuits

| Manuscript | Version | Main result |
| --- | --- | --- |
| [The optimal T count for exact two-qubit unitary 4-designs](papers/fourth-moment/fourth-moment.pdf) · [Source](papers/fourth-moment/) | 1.3 · 6 pp. | The minimum expected T count is 1415/301 for ancilla-free two-qubit Clifford+T mixtures. The worst-case minimum is five, also with arbitrary-angle Pauli rotations at unit cost. |

## Reading the claims

**Operational classes.** LOCC allows local operations and classical communication. Separable operations and measurements positive under partial transpose (PPT) are broader comparison classes. The exact PPT cost on the triangle is a statement about the specified measurement class. The separable optimum on the square is an upper bound on local protocols.

**Shared verification.** The two-qutrit construction and its witness are due to [Islam Faisal, arXiv:2611.34921v2](https://arxiv.org/abs/2611.34921v2). The [technical supplement](supplements/werner-certificate/werner-certificate.pdf) states the operational model and provides an independent implementation. Its computation uses the original data identified by SHA-256. It does not determine the optimal boundary for Werner states. [Reproduction instructions](REPRODUCING.md#two-qutrit-certificate) explain the separate download.

**External mathematics.** The asymptotic crossing rates use external tensor results. The finite four-laboratory gap does not require them. The additional 9/4 rank bound in the triangle paper and the arithmetic consequence in the four-spin paper identify their external inputs explicitly. The physical claims do not require an interpretation of an algebraic exponent as a physical constant.

**Finite protocols.** The key protocols assume trusted local measurements, isolation and authenticated public discussion. The security error is weighted by acceptance, the quoted lengths exclude authentication costs and the numerical rehearsals use synthetic data.

## En español

La colección reúne **siete artículos nuevos y nueve revisados**. La [guía de cambios](REVISIONS.md) explica qué resultados se integraron y cuáles responden preguntas distintas. El [anexo de Werner](supplements/werner-certificate/werner-certificate.pdf) documenta el cálculo compartido por cinco manuscritos. Diego Cifuentes dirigió el proyecto. ChatGPT realizó toda la investigación, el código, las comprobaciones y la redacción.

En el [cuadrado de cuatro laboratorios](papers/bell-crossing/bell-crossing.pdf) se puede responder sin error en el 25 % de los intentos. El óptimo local general sigue abierto por debajo del 31 %. El [anexo de laboratorios vecinos](papers/bell-crossing/vecinos/README.md) detalla en español un caso con restricciones sobre el orden de las intervenciones. Los resultados son teóricos y carecen de validación experimental y revisión externa por pares.
