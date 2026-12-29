# From Watrous to feedback work

The battery sits with Bob, and Alice is the controller. In the pure case she holds a purifying register and can measure it to prepare different conditional battery states. A label $`J`$ tells Bob which unitary to apply. Sending a more informative label can lower the battery's energy, while resetting that label raises the total work cost.

The educational anchor is **John Watrous, *The Theory of Quantum Information***, Cambridge University Press, 2018. The section and theorem numbers refer to the author's standard-layout manuscript for that edition. Use the [author's book page](https://jhwatrous.github.io/books-and-courses.html#the-theory-of-quantum-information) to reach the manuscript and errata.

| Read in Watrous | What carries over |
|---|---|
| [Chapter 2, §2.1.2](https://jhwatrous.github.io/TQI.2.pdf#page=4) and [§2.2.3](https://jhwatrous.github.io/TQI.2.pdf#page=34) | Density operators describe the battery state. Unitary channels preserve the spectrum and can reorient states relative to the Hamiltonian. |
| [Chapter 2, §2.1.3](https://jhwatrous.github.io/TQI.2.pdf#page=10) and [Theorem 2.12](https://jhwatrous.github.io/TQI.2.pdf#page=15) | Partial trace gives Bob's marginal $`\rho`$. The unitary freedom of purifications explains why the choice of coordinates on Alice's system does not affect the optimum. |
| [Chapter 2, §§2.3.1–2.3.2](https://jhwatrous.github.io/TQI.2.pdf#page=43) and [Exercise 2.2](https://jhwatrous.github.io/TQI.2.pdf#page=63) | A POVM assigns a positive effect to each label. Exercise 2.2 gives the purification-to-ensemble correspondence associated with Hughston, Jozsa and Wootters. |
| [Chapter 4, §§4.3.1–4.3.2](https://jhwatrous.github.io/TQI.4.pdf#page=33) and [Theorem 4.33](https://jhwatrous.github.io/TQI.4.pdf#page=43) | Majorization orders probability lists by how concentrated they are. The Schur–Horn theorem identifies the possible diagonals of a Hermitian matrix with a fixed spectrum. |
| [Chapter 5, §§5.1.1–5.1.2](https://jhwatrous.github.io/TQI.5.pdf#page=1) and [§§5.2.1–5.2.2](https://jhwatrous.github.io/TQI.5.pdf#page=16) | Shannon entropy measures the label distribution. Von Neumann entropy measures the spectrum of a quantum state. Relative entropy supplies the variational bound relating energy and entropy. |
| [Chapter 5, §5.3.1](https://jhwatrous.github.io/TQI.5.pdf#page=35) | The spectrum of $`\rho^{\otimes n}`$ consists of probabilities of independent strings. Typical strings are the starting point for the many-copy construction. |
| [Chapter 5, §5.3.3](https://jhwatrous.github.io/TQI.5.pdf#page=45) | The Holevo information is the reduction in average von Neumann entropy when the classical ensemble label is known. |
| [Chapter 7, §7.1.2 and Theorem 7.15](https://cs.uwaterloo.ca/~watrous/TQI/TQI.7.pdf#page=18) | The permutation operators and the permutation-invariant operators form mutual commutants. The sector proof uses this algebra to identify the allowed direct-sum battery controls. |

The project uses natural logarithms, so both label entropy and quantum entropy are in nats. A uniform bit contributes $`\ln 2`$. Its reset charge $`k_B T\ln 2`$ is the ideal reversible average per record over independent repetitions, for a degenerate classical register reset in isolation.

## From effects to conditional states

Write the purification in its Schmidt bases, with nonzero squared Schmidt coefficients $`\lambda_i`$. Let $`F_j`$ be Alice's effect for label $`j`$. In these paired bases, the unnormalized battery state $`\sigma_j`$ is

```math
\sigma_j = \sqrt{\rho}\,F_j^{\mathsf T}\sqrt{\rho},
\qquad \sum_j \sigma_j=\rho,\qquad p_j=\mathrm{Tr}\sigma_j.
```

The transpose comes from contracting Alice's index in the Schmidt sum. Conversely, the inverse square root on the support of $`\rho`$ gives a POVM from any positive decomposition of $`\rho`$. The normalized conditional state, when $`p_j>0`$, is $`\sigma_j/p_j`$. This translation lets us describe a feedback protocol in terms of positive matrices instead of particular measurement hardware. [Model](../science/model.md) · [Finite feedback](../science/finite_feedback.md)

## From spectra to a finite work optimum

A battery unitary preserves the eigenvalues of its input state. The smallest final energy assigns the largest eigenvalue to the lowest energy, then continues in that order. This is passive ordering. Using the unnormalized $`\sigma_j`$ makes each branch's energy contribution already weighted by its probability.

The theorem uses the joint probabilities $`a_{ji}`$ of a message and a final energy-basis level. Stack the conditional maps $`U_j\sqrt{\sigma_j}\rho^{-1/2}`$ to form an isometry on the support of $`\rho`$. The isometry preserves the nonzero spectrum of $`\rho`$ and places $`a_{ji}`$ on the diagonal of the extended state. Schur–Horn puts this diagonal in the convex hull of permutations of the padded battery spectrum. In the reverse direction, factor a proposed extension into branch maps and use their polar decompositions to obtain conditional states and unitaries.

The final mean energy is linear in $`a_{ji}`$. The reset price $`k_B T H(J)`$ is concave in its row sums, so the total cost has a minimum at a permutation. Alice measures which group contains her Schmidt-basis label, and Bob can implement the passive ordering for that group.

With a free record, the first $`M`$ largest battery eigenvalues fit into $`M`$ copies of the lowest energy slot, one copy per message. The next $`M`$ fit into the next slot. With a charged record, a cross-entropy minimization represents the price of a candidate label distribution $`q`$ by shifting each label's energy ladder by $`-k_BT\ln q_j`$. This is a device for solving the optimization. The battery still has its original Hamiltonian. [Finite feedback](../science/finite_feedback.md) · [Energy-ladder analysis](../science/lattice_feedback.md)

## From ensemble entropy to the rate law

For $`n`$ copies, $`H(J)`$ bounds how much the average conditional entropy can fall below $`nS(\rho)`$. Conditional unitary controls conserve the entropy of each branch. The least achievable energy at a given entropy therefore gives a lower bound on the average residual energy. With additive battery energy, the minimizing entropy-constrained energies are described by the Gibbs curve, including the flat part due to a degenerate ground space.

In the construction, Alice groups typical Schmidt strings into messages and Bob packs each group into low-energy states. The label budget determines how many groups she can use, and the residual number of strings per group determines how many low-energy states Bob needs. If $`R`$ is the asymptotic ceiling on the logarithm of the message count per copy, the limiting minimum of residual battery energy plus reset cost per copy is

```math
\min_{0\le r\le \min\{R,S(\rho)\}}
\bigl[e(S(\rho)-r)+k_BTr\bigr],
```

where $`e(s)`$ is the least one-cell mean energy among states of entropy at least $`s`$. The proof ties the lower bound to an actual measurement and packing construction. [Many-copy proof](../science/rate_feedback.md)

## A complete one-bit example

Take a Bell pair and give the battery qubit energy levels $`0`$ and $`\Delta`$. Before any message, the battery is $`I/2`$ and every battery unitary leaves its energy at $`\Delta/2`$. Alice measures in the computational basis. When the result is $`0`$, Bob does nothing. When it is $`1`$, Bob flips his qubit. The battery ends in the ground state either way. The average energy decrease is $`\Delta/2`$, and the uniform record has reset price $`k_B T\ln 2`$ in the specified model. Bob can also use the no-message protocol, so the optimal net work is the positive part of their difference.

For $`n`$ Bell pairs, a single measured bit and its conditional flip leave the battery uniform on half of its basis words. A reversible permutation places those words in the lowest-energy half, yielding gross work asymptotic to $`\Delta\sqrt{n/(2\pi)}`$. The reset price stays $`k_B T\ln 2`$ at fixed $`T`$. The one-bit gain grows with $`n`$ even though the per-cell rate and work gain both tend to zero. [Circuit and accounting](../science/bell_pair_circuit.md)

## Fixed labels and the spacing of energy levels

For Gibbs qubits at a fixed positive input inverse temperature, the optimal fixed-label gain stays bounded as the block grows. Neighboring energy shells have an asymptotic ratio of cumulative counts. Matching a Schmidt rank to the shifted ladder can move it across an integer number of shells and across part of one boundary shell. The boundary contribution survives at large block size. With reset, a rare second label can be useful when equal label probabilities give a negative gain. A nonlattice spectrum has a different counting law at fixed energy shifts. There, at interior entropy and below the reset threshold, uniform labels attain the limiting optimum. The shell and nonlattice arguments are supplied in the scientific proof. [Fixed-label analysis](../science/lattice_feedback.md)

## One bit across permutation sectors

If Bob's unitary commutes with every cell permutation, Schur–Weyl duality expresses it as a direct sum of unitaries on the representation spaces. The unitary acts trivially on their multiplicity spaces. Averaging the conditional states over cell permutations preserves both the bit probabilities and the mean energy. The purification-to-ensemble construction then supplies the admissible positive decompositions in each sector, and the isometry and passive ordering apply to the sector spectra.

The controller sends one bit for the entire battery. Each bit value selects one direct-sum unitary, with a fixed unitary in every sector. The optimization therefore shifts the bit-1 ladder by the same amount everywhere. The reset entropy uses the sum of the bit-1 probabilities over all sectors. For tied upper-level populations, many source eigenvectors share a population while the low-energy slot count in a typical sector grows cubically. This yields the $`n^{1/6}`$ incremental law at fixed reset price. You can check the finite example by taking $`n=4`$ and $`k_BT=1`$. The tied populations give an increment of $`0.05477317`$, and the distinct populations give zero. [Sector proof](../science/permutation_symmetric_qutrits.md) · [Collective-Fluctuation-Work](https://github.com/GoGoKo699/Collective-Fluctuation-Work/blob/main/science/tied_qutrit_feedback.md)

## When the controller lacks a purification

Return to §2.1.3 and Exercise 2.2, but purify **Alice's marginal** $`\omega`$. The ensemble generated by her measurement lives on a mathematical copy $`A`$ of its support. In the [mixed-source problem](../science/mixed_sources.md), each conditional state then passes through a channel $`\mathcal N`$ before it becomes Bob's battery state. Only the final state is available to Bob. For a product source every state has the same output. For a purification the channel preserves the full ensemble.

Use §§5.2.1–5.2.2 and §5.3.3 to compare the two ensembles. The Holevo information before the channel cannot exceed the entropy of the record. The channel can reduce this information further. The missing step from an upper bound to a physical protocol uses §5.3.1 twice, for the candidate state and for the eigenvalues of the reference. The [projection argument](../science/mixed_sources.md#paying-for-one-rare-bit) produces a feasible binary measurement even when the two eigenbases differ. Additional supplied cells allow a passive rearrangement close to the information bound.

In the [qubit example](../science/adaptive_readout.md) the two possible states of the controller qubit are nonorthogonal. Knowing the hidden sign would resolve them perfectly. A local measurement has to obey the Bloch-sphere constraint, and later compression cannot restore the lost information. This explains how a one-copy formula for the price can coexist with a need for collective measurement.

Continue to the [30-milestone map](MILESTONES.md).
