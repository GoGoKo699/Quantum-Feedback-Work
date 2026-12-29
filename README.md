# Quantum Feedback Work

**How much work can a quantum battery yield when its controller can send only a few bits?** For a supplied pure battery–controller state, a hard limit of $`M`$ classical messages gives an exact finite-block optimization. A projective measurement that groups Schmidt-basis states, followed by a conditional battery unitary, attains the optimum even when the objective charges for resetting the record.

**Can a controller with only partial information cover the price of resetting its message?** For a mixed source with a thermal battery, the [break-even price](science/mixed_sources.md) depends on how much relative entropy survives the channel describing the source. Below this price a single yes-or-no measurement on a sufficiently large finite block can yield positive mean work after reset. At or above it every alphabet fails.

In the [two-qubit example](science/adaptive_readout.md) the source is separable and every individually steered battery is passive. Yet collective readout succeeds where every adaptive sequence of one-copy measurements fails, even with free classical memory and compression. The collective gain can be very small because it comes from a rare event. Both outcomes count.

## Work with a full purification

For $`n`$ supplied Bell pairs with battery qubit gap $`\Delta`$, **one feedback bit** gives extra gross mean work

```math
\Delta\sqrt{\frac{n}{2\pi}}+o(\sqrt n).
```

The bit is uniform, so its isolated reset costs $`k_BT\ln 2`$. An explicit reversible Hamming-rank circuit attains the work formula using $`O(n^3)`$ elementary gates and clean work bits. With $`b`$ bits growing sublinearly in $`n`$, the leading work is $`\Delta\sqrt{nb\ln 2/2}`$. For positive-temperature Gibbs inputs and a fixed message count, the extra work stays bounded. For Gibbs qubits, the discrete energy ladder can make a biased feedback record optimal even when a uniform one costs more to reset than the work it yields.

For passive qutrits under permutation-symmetric feedback, one global bit gives a different finite-size law. With levels $`(0,1,2)`$ and a fixed isolated reset price $`k_BT`$, the incremental work over optimal zero-message control is $`0.5521796\,n^{1/6}+o(n^{1/6})`$ for populations $`(0.6,0.2,0.2)`$. For $`(0.6,0.26,0.14)`$ it approaches a finite, temperature-dependent limit. [Collective-Fluctuation-Work](https://github.com/GoGoKo699/Collective-Fluctuation-Work/blob/main/science/tied_qutrit_feedback.md) derives the tied-sector fluctuation law.

## Read the science

| Question | Result and proof |
|---|---|
| What operations and work accounting are assumed? | [Model and results](science/model.md) |
| What reset price can a mixed source afford? | [Mixed sources](science/mixed_sources.md) proves the threshold and constructs a binary protocol using only supplied cells. |
| Can measurements with classical memory suffice? | [Adaptive readout](science/adaptive_readout.md) exhibits a gap at a fixed price for separable qubit pairs. |
| What can a finite message alphabet accomplish with a full purification? | [Exact finite feedback](science/finite_feedback.md) characterizes the entire reachable record-and-energy population set using majorization, and gives exact gross and reset-paid optima. |
| What changes when bits grow linearly with the block size? | [Feedback rate](science/rate_feedback.md) gives the Gibbs-energy curve and the optimal record entropy rate. |
| How do discrete energies affect a fixed number of labels? | [Lattice feedback](science/lattice_feedback.md) gives the limiting Gibbs-qubit cost, the reset threshold and the one-bit optimization. |
| How much work can one bit add under permutation-symmetric control? | [Passive qutrit feedback](science/permutation_symmetric_qutrits.md) gives the exact sector sort, the global reset charge and the asymptotic comparison. |
| How can one implement the Bell-pair optimum? | [Bell-pair circuit](science/bell_pair_circuit.md) gives the rank and unrank algorithms, gate counts and finite-size formulas. |

The work observable is the mean energy decrease under conditional cyclic driving. The input pairs are consumed. Only the pure-source results assume that the controller holds the full purifying register. The reset term refers to a degenerate classical record erased without side information. The [related-work account](references/RELATED_WORK.md) compares the task with unrestricted daemonic ergotropy, assisted work distillation and coherent thermodynamic feedback.

## Learn the project

The educational anchor is **John Watrous, *The Theory of Quantum Information* (2018)**. The [Watrous bridge](learning/WATROUS_BRIDGE.md) connects purification, majorization and entropy to the proof. The [30-milestone map](learning/MILESTONES.md) connects those tools to the finite optimum, collective protocols and reset thresholds.

## Reproduce the finite checks

```bash
python3 verification/verify.py
python3 verification/verify_one_bit.py
python3 verification/verify_mixed.py
```

The standard-library suites check finite spectrum assignments, the Bell rank circuit, thermal qubit benchmarks, the permutation-symmetric qutrit results and the mixed-source separation. See [verification](verification/README.md) for the checked regimes and expected results.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
