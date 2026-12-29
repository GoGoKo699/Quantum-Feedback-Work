# Related work

## Daemonic ergotropy

Bernards, Kleinmann, Gühne and Paternostro optimize mean work when a measurement on an ancillary system selects a conditional cyclic unitary. For pure joint inputs and unrestricted outcomes, a rank-one measurement lets each conditional battery state reach the ground. They also study generalized measurements and provide a numerical approach at fixed outcome count. The present pure-input result describes the reachable joint probability arrays exactly, proves projective grouping suffices at every hard message cap and charges Shannon entropy for isolated record reset. [Bernards et al., *Entropy* 21, 771 (2019), Sec. 2 and Appendices A–B](https://doi.org/10.3390/e21080771)

## Thermodynamic feedback and purity

Morris, Lami and Adesso study assisted work distillation where the receiving party is allowed thermal operations and classical assistance. Ji, Gour and Wilde analyze thermodynamic state conversion assisted by quantum side information and include the thermodynamics of resetting side information. Here the receiver's action is one conditional cyclic unitary, the battery criterion is mean energy, and the classical record has a finite alphabet. The heat bath enters only in the specified record-reset charge. [Morris et al.](https://doi.org/10.1103/PhysRevLett.122.130601) · [Ji et al.](https://arxiv.org/abs/2503.09012)

Krovi and Devetak give asymptotic local-purity tradeoffs under a bounded dephasing channel. Their charge is communication for producing pure local states, whereas the finite Hamiltonian spectrum here determines the output energy. Biswas studies observational ergotropy of unknown sources and shows how coarse-grained measurements reduce recovered work; in this model the shared state is known and the capped measurement directly steers the battery. [Krovi and Devetak](https://doi.org/10.1103/PhysRevA.76.012321) · [Biswas](https://arxiv.org/abs/2602.22893)

## Mathematical ingredients

The finite result uses Schur–Horn and the purification representation of ensembles. Watrous gives the matrix and ensemble tools used in the [proof](../science/finite_feedback.md). Alicki and Fannes give the equal-entropy Gibbs energy for unrestricted collective unassisted work, which is the zero-feedback endpoint of the [rate theorem](../science/rate_feedback.md). The nonlattice extension uses the precise large-deviation tail in Theorem 8.6.1 of Asmussen. [Watrous](https://jhwatrous.github.io/books-and-courses.html) · [Alicki and Fannes](https://doi.org/10.1103/PhysRevE.87.042123) · [Asmussen, Theorem 8.6.1](https://minerva.it.manchester.ac.uk/~saralees/book1.pdf#page=510)

See the [bibliography](references.bib) for structured entries.

## Partial information and the price of a record

Mixed sources already enter [Bernards et al.](https://arxiv.org/abs/1907.01970v2), especially Theorems 4 and 5. The question in [mixed feedback](../science/mixed_sources.md) is whether any finite block of a specified source can pay a given entropy price with only two messages. A finite one-cell measurement optimization can miss this possibility altogether.

[Still](https://arxiv.org/abs/1705.00612v3), Eqs. (5)–(6), relates the cost and utility of memory in an information engine to two mutual informations. [Ngampruetikorn and Schwab](https://arxiv.org/abs/2105.13977v2), Eq. (18), identify a classical information-bottleneck threshold through relative entropy. For quantum channels [Hirche, Rouzé and Stilck França](https://arxiv.org/abs/2011.05949v4), Eq. (2.12), Proposition 2.3 and Lemma 2.4, give the fixed-reference contraction coefficient and its mutual-information characterization. This supplies the information comparison behind the upper bound.

Two additional requirements matter for the physical protocol. First, the full Shannon entropy of the final record is charged, even if its mutual information with the channel input is smaller. The binary steering construction uses smoothing of the max-relative entropy, a technique developed in [Datta](https://arxiv.org/abs/0803.2770v3). The two spectral projections are proved directly here. Second, a cyclic unitary must realize the energy drop. [Alicki and Fannes](https://arxiv.org/abs/1211.1209v2), Theorem 3, give the passive energy at equal entropy. We use additional counted copies of the source to make the residual divergence small.

The [separable qubit pair](../science/adaptive_readout.md) distinguishes attaining this price by a collective measurement from reading one cell at a time. Both allow unrestricted collective battery control. The [permutation-symmetric qutrit problem](../science/permutation_symmetric_qutrits.md) retains a full purification and restricts the battery unitary instead. Its sector counts play no role in the mixed-source criterion.
