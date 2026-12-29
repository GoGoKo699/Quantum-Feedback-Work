# Model and results

How much does one additional feedback message lower the energy of a quantum battery? In the full-access problem the controller and the battery share a supplied, known pure state. The controller can measure the entire purifying register, but the battery receives only one of at most $`M`$ classical labels.

## Operations and accounting

Let the battery have dimension $`d`$, Hamiltonian $`H`$ with energies $`E_1\le\cdots\le E_d`$, and marginal $`\rho`$ of the joint pure state. A controller POVM has at most $`M`$ outcomes. Given label $`j`$, the battery applies a cyclic unitary $`U_j`$ while its Hamiltonian returns to $`H`$. If $`\sigma_j`$ is the subnormalized conditional battery state, the label probability is $`p_j=\mathrm{Tr}(\sigma_j)`$ and $`\sum_j\sigma_j=\rho`$.

The gross mean work is the initial mean battery energy minus the average final mean energy. For record reset we assign a cost $`k_BT H(J)`$, using natural logarithms. This is the reversible per-record cost of erasing an isolated degenerate classical register over many independent repetitions of the same battery protocol, with no correlated side information available to the reset operation. The feedback itself uses only the message and the prescribed battery unitary. The shared input is consumed. Its preparation and the physical cost of realizing a cyclic drive are separate from the mean work and record-reset quantities here.

Write $`c=k_BT`$ and

```math
C_M(\rho,H;c)
=\min_{\{\sigma_j,U_j\}}\left\{
\sum_{j=1}^{M}\mathrm{Tr}(HU_j\sigma_jU_j^\dagger)+c H(J)
\right\}.
```

Padding with zero-probability labels is allowed. The net mean work in this accounting is $`\mathrm{Tr}(H\rho)-C_M(\rho,H;c)`$. The optimum with one label is the ordinary passive rearrangement. Thus the extra work attributable to feedback is $`C_1-C_M`$.

## Partial access

In the [mixed-source problem](mixed_sources.md), the supplied pair may be mixed. The controller has only the physical system $`C`$ of this pair. The battery marginal is thermal at inverse temperature $`\beta`$, with a finite nonconstant Hamiltonian. Take independent copies, retaining the same one-way message, cyclic control on all the batteries, and isolated reset convention. Write $`\tau=c`$ for the reset price in energy per nat. It can differ from the energy scale $`1/\beta`$. Source preparation, measurement implementation and controller hardware costs remain outside the objective.

Alice's accessible battery ensembles now depend on the **joint** state. The battery spectrum alone cannot determine the optimum. The [break-even theorem](mixed_sources.md#task-and-criterion) decides when some finite block yields strictly positive net mean work. The [separable example](adaptive_readout.md) compares controller measurements with and without quantum memory across cells. The full-purification finite optimization below does not extend unchanged to these mixed inputs.

## Results and reading route

These results use full access to the purifier.

| Question | Result | Proof |
|---|---|---|
| What final record-and-energy probabilities are reachable? | Exactly the vectors majorized by the battery spectrum padded to $`Md`$ entries. | [Finite feedback](finite_feedback.md) |
| Which measurements minimize energy and record reset? | A projective grouping of Schmidt states and a passive rearrangement within each group. | [Finite feedback](finite_feedback.md) |
| How much work can a feedback rate support? | An entropy-constrained Gibbs energy, optimized over the actual entropy rate of the record. | [Feedback rate](rate_feedback.md) |
| What can one bit do? | For $`n`$ Bell pairs and qubit gap $`\Delta`$, it gives extra mean work $`\Delta\sqrt{n/(2\pi)}+o(\sqrt n)`$. | [Bell-pair circuit](bell_pair_circuit.md) |
| How do discrete energy levels enter the fixed-label limit? | The low-energy ranks can move by an integer number of excitation levels, even in large blocks. | [Lattice feedback](lattice_feedback.md) |

The energy objective uses the mean of the final battery energy. It does not specify a distribution of work delivered to an explicit storage device. The Bell-pair circuit gives one gate-model implementation of the population rearrangement. The optimization over all battery unitaries otherwise leaves locality and control time unrestricted.
