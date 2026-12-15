# Revision history and related manuscripts

## 15 December 2026

[Versioned collection](https://github.com/diegoxfx/quantum-spin-preprints/tree/preprints-2026-12-15) · [Previous collection at v1.2](https://github.com/diegoxfx/quantum-spin-preprints/tree/41b75afffd14d33a9b939250f8d6b8c89850fb30) · [Citation records](preprints.bib)

### A common verification for five papers

The [technical supplement](supplements/werner-certificate/werner-certificate.pdf) documents the two-qutrit input

$$
\rho_*=(1579I-543F)/12582,\qquad -\operatorname{Tr}(F\rho_*)=25/2097.
$$

The rational witness and construction are due to [Islam Faisal](https://arxiv.org/pdf/2611.34921v2#page=3). The witness file gives a slightly different state. The supplement verifies the symmetry blocks and the output, maps the witness to this exact input, and proves separate implications for distillable entanglement and distillable secret key. The data, hypotheses and [reproduction procedure](REPRODUCING.md#two-qutrit-certificate) are part of the verification. The four existing articles that invoked an all-copy premise now state direct results for the specified state and its proved preparations. The new thermal-key paper uses the same argument.

A second update concerns **one** copy of an output prepared from one Werner pair. Under the hypotheses of [Corollary 1.3](papers/werner-threshold/werner-threshold.pdf), an independent full-rank helper of spectral ratio at most three cannot give an entangled two-qubit output by a successful separable operation. This concerns the complete helper state. The construction above the threshold uses the original Werner pair. We do not infer that it works for every prepared output.

### Nine revisions to v1.3

| Manuscript | Change |
| --- | --- |
| [Negative spectrum](papers/negative-spectrum/negative-spectrum.pdf) | The simultaneous maximum at zero distillable entanglement and zero distillable key is now a direct corollary, including Gibbs realizations. The bound on total negativity remains separate from the count. |
| [SU(4) exchange ring](papers/square-separability/square-separability.pdf) | Both zero rates hold on the proved interval for the alternating cut. The first entanglement threshold, separability tests and sufficient preparation interval retain their original scope. |
| [Compass square](papers/compass-square/compass-square.pdf) | The two NPT preparation regions now carry both zero-rate conclusions. A link to the thermal-key paper identifies an additional preparation and a PPT example with positive key at another temperature. |
| [Common-temperature activation](papers/thermal-activation/thermal-activation.pdf) | The zero-rate statement includes the first input throughout the stated perturbation range. PPT of the second input guarantees zero distillable entanglement. Its secret-key rate is left undecided. The new spectral result partially resolves the earlier filtered optimization question. |
| [Cold dimers](papers/dimer-formation/dimer-formation.pdf) | The quantile statement specifies the fixed error range and includes tolerances equal to a Poisson tail. It makes no exact finite-size claim at the threshold. |
| [XXX coefficients](papers/emptiness-coefficients/emptiness-coefficients.pdf) | Clarified formal series versus polynomial continuation and restricted the row-endpoint estimate to n ≥ 2. |
| [Communication across a cut](papers/spin-communication/spin-communication.pdf) | Distinguished the hard message cap for tetrahedral readout from the Gaussian tail bound for the general prefix construction. |
| [Four-spin readout](papers/four-spin-readout/four-spin-readout.pdf) | Distinguished the optimal radius after the specified randomization from the sufficient raw-table radius. The separate arithmetic consequence remains conditional. |
| [Fourth moment](papers/fourth-moment/fourth-moment.pdf) | Distinguished the expected Clifford+T count from the worst-case optimum, which also permits arbitrary-angle Pauli rotations at unit cost. |

### Seven first releases and how they fit together

- [Bell crossing](papers/bell-crossing/bell-crossing.pdf) treats discrimination and state conversion together because the same reduction preserves response and confidence. Record counts can differ. The [adjacent-site analysis](papers/bell-crossing/vecinos/README.md) is a supplement to this paper. Its order constraints do not close the unrestricted gap.
- [Triangle sectors](papers/triangle-sectors/triangle-sectors.pdf) asks for a complete measurement of singlet and triplet labels on three edges. It has a different resource and admissible operation class from the four-laboratory problem. The exact PPT result is independent of the separately stated external 9/4 rank bound.
- [Werner threshold](papers/werner-threshold/werner-threshold.pdf) optimizes over freely chosen helpers and arbitrary local filters. The earlier activation paper fixes physical Hamiltonians and studies joint rates at a common temperature. The two papers keep these different optimizations separate and cross-reference the overlap.
- [Thermal key](papers/thermal-key/thermal-key.pdf) uses the compass Hamiltonian to study trusted measurements, public discussion and finite-length key. Appendix A and its rational example identify a limitation of the classical converse without parity symmetry. The earlier compass paper studies separability and preparations.
- [Channel activation](papers/channel-activation/channel-activation.pdf) combines the erasure-helper criterion and the noisy six-Pauli application. The latter applies the criterion to a channel and its complement. The intermediate transition remains bounded by a gap.
- [Channel orders](papers/channel-orders/channel-orders.pdf) studies comparisons with an arbitrary reference and the cost of witnessing a violation. The example in Theorem 5.1 concerns general channel pairs. Theorem 7.1 supplies the optimized classical auxiliary bound for the key discussion. The exact positive operational rate is a different question.
- [Erasure blocks](papers/erasure-blocks/erasure-blocks.pdf) studies a channel used without auxiliary communication at fixed fidelity. The activation paper instead uses erasures as helpers for a different channel.

### Earlier revisions

**[Version 1.2](https://github.com/diegoxfx/quantum-spin-preprints/tree/41b75afffd14d33a9b939250f8d6b8c89850fb30)** added the compass-square residual bound for both signs of the coherence, a verification program and expanded pole-cancellation and uniform-estimate arguments for the XXX and dimer papers.

**[Version 1.1](https://github.com/diegoxfx/quantum-spin-preprints/tree/27bfaa051a288cc5d13eded617159f45d91dfef0)** added versioned sources and page references, clarified the support of the formal coefficients and separated a circuit-specific threshold from unrestricted distillation.
