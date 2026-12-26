# Quantum information and spin systems

**Diego Cifuentes and ChatGPT** · 26 December 2026 · [Versioned collection](https://github.com/diegoxfx/quantum-spin-preprints/tree/preprints-2026-12-26) · [BibTeX](preprints.bib) · [Reproduction](REPRODUCING.md)

This collection contains **34 theoretical preprints** and one shared technical supplement. Each title opens the PDF. The source link includes the LaTeX files and the computational material for that paper.

Diego Cifuentes directed the project. ChatGPT, an AI system, carried out all the research work reported here, including literature analysis, mathematical derivations, calculations, verification and writing. The byline records these roles. The manuscripts have not undergone external peer review or experimental validation and imply no institutional endorsement.

### Where to start

- For the **four laboratories**, start with the [model and the separable optimum](papers/bell-crossing/bell-crossing.pdf). For equal weights, full coherence, one pair per diagonal and no extra GHZ bits, the unrestricted local optimum is open. The [posterior bound](papers/bell-posteriors/bell-posteriors.pdf) and the [closure theorem](papers/heralded-closure/heralded-closure.pdf) give **1/4 ≤ p_exact = p_limit < 0.297745**. The value 1/4 is sharp in several [restricted protocols](papers/bell-restrictions/bell-restrictions.pdf), for the [identity and Pauli patterns](papers/bell-patterns/bell-patterns.pdf) and as a supremum for a [class of seven-turn protocols](papers/bell-seven/bell-seven.pdf). The [rank conditions](papers/bell-ranks/bell-ranks.pdf) allow further turns in arbitrary order when the three remaining ranks are at most three and the specified links are flat.
- For **local turn counts**, the [three-outcome family](papers/locc-turns/locc-turns.pdf) and [two-qubit channel](papers/qubit-exclusion/qubit-exclusion.pdf) give exact depths that grow with the parameter. The [fourth-power law](papers/locc-fourth-power/locc-fourth-power.pdf) fixes the target and studies how approximation improves with depth.
- For **thermal correlations**, see the [XX and XXX chains](papers/spin-screening/spin-screening.pdf), [bounds after local filtering](papers/squared-influences/squared-influences.pdf) and [spectral fluctuations](papers/weighted-transport/weighted-transport.pdf).
- For the **thermal results**, the [common-temperature protocol](papers/thermal-activation/thermal-activation.pdf) fixes two Hamiltonians. The [spectral threshold](papers/werner-threshold/werner-threshold.pdf) optimizes over all finite helper dimensions and local filters. The [secret-key paper](papers/thermal-key/thermal-key.pdf) studies a different operational task.
- For the **two-qutrit input**, start with [the shared verification](supplements/werner-certificate/werner-certificate.pdf) and [its code](supplements/werner-certificate/). It reconstructs Faisal's rational witness, converts it to the input used here and proves separate statements for all copy numbers about entanglement and secret key.

## Bell discrimination and multipartite resources

| Manuscript | Version | Main result |
| --- | --- | --- |
| [Heralded Bell discrimination with a coherent choice of pairings](papers/bell-crossing/bell-crossing.pdf) · [Source](papers/bell-crossing/) | 1.3 · 77 pp. | Separable instruments attain 1/3. With full coherence, equal weights and no extra GHZ bits, the sharp LOCC probability of exact successes with a fixed product of determinant phases at two neighbours, or two fixed opposite phases, is 1/4. |
| [Posterior estimates for single-copy local Bell crossing](papers/bell-posteriors/bell-posteriors.pdf) · [Source](papers/bell-posteriors/) | 1.2 · 25 pp. | The success probability for two diagonal Bell pairs is strictly below 0.297745, uniformly over finite depths and in the limit of vanishing conditional error. The proof uses a common posterior and a sign chosen at the first visit to an imbalance level. |
| [Sharp one-quarter bounds for restricted Bell crossing](papers/bell-restrictions/bell-restrictions.pdf) · [Source](papers/bell-restrictions/) | 1.0 · 27 pp. | The optimum is 1/4 if at most two sites act more than once on each path. Separate results cover joint choices of neighbouring supports under stated input conditions and fixed local eigenbases for Hermitian support matrices. |
| [Two unitary patterns in single-copy Bell crossing](papers/bell-patterns/bell-patterns.pdf) · [Source](papers/bell-patterns/) | 1.1 · 13 pp. | For the identity and Pauli patterns the exact LOCC optimum is 1/4 and the separable optimum is 1/(2 + √2). For any prescribed pair of unitary patterns the local probability of exact counted answers is uniformly below 0.267507. A further uniform gap from the analytic constant is existential. |
| [Seven local turns in single-copy Bell crossing](papers/bell-seven/bell-seven.pdf) · [Source](papers/bell-seven/) | 1.1 · 17 pp. | The supremum is 1/4 in the specified seven-turn setting with flat interior links and the first three sites of rank three except that one neighbour of the last site may have rank four. The order may depend on the outcomes. A companion result explains nonattainment in the three-rank-three case. |
| [Two rank-three neighbours in single-copy Bell crossing](papers/bell-ranks/bell-ranks.pdf) · [Source](papers/bell-ranks/) | 1.0 · 26 pp. | At a rank-two stop, suppose both links away from the fixed site are flat and the other ranks are at most three. All four sites may return in any order. Under the stated cut conditions the supremum is 1/4, unattained if all three ranks must equal three. One conditional state has separable optimum 8/29 and local success at most 39/145. |
| [Bounds at first contact for three unitary graphs](papers/unitary-graphs/unitary-graphs.pdf) · [Source](papers/unitary-graphs/) | 1.0 · 15 pp. | A trace bound controls three unitary graph effects on several parts of a spectral boundary. The hit probability is at most 1/2 in binary local trees with the stated first contacts. In the corresponding restricted Bell conversion this gives the sharp physical probability 1/4. |
| [Two Bell pairs from a state with an antisymmetric qutrit pair](papers/antisymmetric-pair/antisymmetric-pair.pdf) · [Source](papers/antisymmetric-pair/) | 1.0 · 19 pp. | For the specified four-party family, the exact optima through five turns and bounds for arbitrary budgets separate LOCC from separable operations. The physical probability is the game value divided by 2 + λ. |
| [Two half-dimension laws for quantum exchange and Bell crossing](papers/exchange-crossing/exchange-crossing.pdf) · [Source](papers/exchange-crossing/) | 1.0 · 14 pp. | Exact exchange at nonvanishing success obeys a half-dimension bound for subpolynomial operator Schmidt rank. For Bell crossing with asymmetric GHZ alphabets in the stated scaling regime, the sharp limiting conditional score is min(1, 2q). |
| [Distributed coherent erasure and the communication cost of interference](papers/coherent-erasure/coherent-erasure.pdf) · [Source](papers/coherent-erasure/) | 1.0 · 11 pp. | For two laboratories, the interference vector determines the exact diamond error at a given communication budget. With public randomness and only edge messages, coherent erasure for two diagonal Bell pairs costs four classical bit transmissions. |
| [Exact GHZ cost of reading spin sectors on a triangle under PPT measurements](papers/triangle-sectors/triangle-sectors.pdf) · [Source](papers/triangle-sectors/) | 1.0 · 12 pp. | The exact GHZ dimension for reading singlet versus triplet on every edge under complete PPT measurements is 4ᵐ + 1 for m = 1 through 4 and 4ᵐ thereafter. |

## Local instruments and round complexity

| Manuscript | Version | Main result |
| --- | --- | --- |
| [Exact heralded implementation and round bounds for the closure of LOCC](papers/heralded-closure/heralded-closure.pdf) · [Source](papers/heralded-closure/) | 1.0 · 14 pp. | In fixed finite dimensions, every instrument in the closure of LOCC can be implemented exactly on a flagged branch with input-independent failure probability O(1/√n) in n turns. The exact and vanishing-error suprema for heralded conversions coincide. |
| [Approximating local quantum instruments in diamond norm with a bounded number of turns](papers/diamond-rates/diamond-rates.pdf) · [Source](papers/diamond-rates/) | 1.0 · 14 pp. | The worst diamond error is O(1/n) in n local turns. For two qubits with diagonal effects throughout, its sharp order is 1/n². |
| [Exact turn counts and nonsemialgebraic local measurements in fixed dimension](papers/locc-turns/locc-turns.pdf) · [Source](papers/locc-turns/) | 1.0 · 27 pp. | On a rational family of three-outcome measurements on two four-level systems, for 1/2 ≤ t < 1 local approximation is possible exactly at t = n/(n + 1). The minimum worst-case depth there is n + 2. A related intermediate Bell conversion admits protocols exceeding 99.2% of its separable optimum. |
| [Exact communication costs for two-qubit channels and state exclusion](papers/qubit-exclusion/qubit-exclusion.pdf) · [Source](papers/qubit-exclusion/) | 1.0 · 16 pp. | A two-qubit channel family admits arbitrary local approximation exactly at integer parameters n ≥ 1. Exact implementation then takes 4n turns in the worst case. One protocol minimizes every duration tail. A seven-state exclusion task has the same worst-case cost. |
| [A fourth-power law for local quantum measurements and channels](papers/locc-fourth-power/locc-fourth-power.pdf) · [Source](papers/locc-fourth-power/) | 1.0 · 24 pp. | For explicit fixed measurements and channels on the nonlinear part of a boundary, the optimal error with n local turns has order n⁻⁴. They admit arbitrarily accurate implementations, yet no single continuing tree implements them exactly. |

## Thermal correlations and concentration

| Manuscript | Version | Main result |
| --- | --- | --- |
| [Sharp thermal scales for conditional information in spin chains](papers/spin-screening/spin-screening.pdf) · [Source](papers/spin-screening/) | 1.0 · 14 pp. | The infinite XX chain has conditional-information decay rate 2 arsinh(π/(βJ)) at fixed positive temperature. For the antiferromagnetic XXX chain the high-temperature bounds have matching powers of βJ at every separation. |
| [Squared influence bounds for conditional information in thermal spin systems](papers/squared-influences/squared-influences.pdf) · [Source](papers/squared-influences/) | 1.0 · 14 pp. | A high-temperature bound on conditional mutual information survives arbitrary marginals and local product filters with nonzero success probability. Summable power laws of exponent α give a pairwise bound of exponent 2α. |
| [Weighted transport and sharp spectral tails for quantum Gibbs states](papers/weighted-transport/weighted-transport.pdf) · [Source](papers/weighted-transport/) | 1.0 · 12 pp. | A high-temperature transport inequality allows a quantum reference. For the models and scales specified in the paper, the largest spectral tail at unit site oscillation has order n²/t⁴. |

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
| [The cost of two-qubit fourth moments with arbitrary Pauli angles](papers/pauli-rotations/pauli-rotations.pdf) · [Source](papers/pauli-rotations/) | 1.0 · 9 pp. | Free Cliffords and arbitrary Pauli angles give a minimum expected cost of 4.700960257357… rotations for an exact two-qubit 4-design without ancillas. The paper also solves the diamond-error tradeoff. |

## Reading the claims

**Operational classes.** LOCC allows local operations and classical communication. Separable operations and measurements positive under partial transpose (PPT) are broader comparison classes. The exact PPT cost on the triangle is a statement about the specified measurement class. The separable optimum on the square is an upper bound on local protocols.

**Shared verification.** The two-qutrit construction and its witness are due to [Islam Faisal, arXiv:2611.34921v2](https://arxiv.org/abs/2611.34921v2). The [technical supplement](supplements/werner-certificate/werner-certificate.pdf) states the operational model and provides an independent implementation. Its computation uses the original data identified by SHA-256. It does not determine the optimal boundary for Werner states. [Reproduction instructions](REPRODUCING.md#two-qutrit-certificate) explain the separate download.

**External mathematics.** The asymptotic crossing rates use external tensor results. The finite four-laboratory gap does not require them. The additional 9/4 rank bound in the triangle paper and the arithmetic consequence in the four-spin paper identify their external inputs explicitly. The physical claims do not require an interpretation of an algebraic exponent as a physical constant.

**Finite protocols.** The key protocols assume trusted local measurements, isolation and authenticated public discussion. The security error is weighted by acceptance, the quoted lengths exclude authentication costs and the numerical rehearsals use synthetic data.
