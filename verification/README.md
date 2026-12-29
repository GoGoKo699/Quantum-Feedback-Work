# Reproduce the finite checks

Run from the repository root using Python 3.10 or newer.

```sh
python3 verification/verify.py
```

The verifier uses only the standard library and fixes the seed for its randomized checks. A failed check raises an exception.

- The finite tests enumerate every placement of the nonzero eigenvalues and every Schmidt-bin assignment for 60 spectra and Hamiltonians. They compare gross energy, energy plus record reset, and the shifted-ladder expression. For each case they also test 20 random complex isometries against the majorization inequalities and proven minimum.
- The Bell tests check each permutation input and every feedback branch through 12 qubits. They verify that the inverse evaluation clears the spare register and check the exact one-bit work formula through 128 qubits. At 1024 qubits the one-bit gain per unit gap divided by the square root of the number of qubits is `0.398844894`, approaching `0.398942280`.
- The Gibbs tests compare the shell merger with explicit rank enumeration through seven qubits. At excitation probability `1/4` with two labels, the gross unit-gap gains at 32, 128, and 512 qubits are `0.480873880`, `0.499181777`, and `0.499999821`.
- The charged Gibbs tests enumerate the two-label orderings at unit gap, with Boltzmann factor `exp(-2)` and reset price `0.4`. At 512 qubits they give net gain `0.002934227` and second-label mass `0.018315639`. The script checks the same finite optimizer against all slot placements for one and two qubits.

Run the permutation-symmetric passive-qutrit checks with:

```sh
python3 verification/verify_one_bit.py
```

The script enumerates the Gelfand–Tsetlin weights in each Schur sector and verifies their combined dimension, state mass and initial mean energy. It computes the zero-message work and the one-bit increment for both population vectors through 32 cells. The sector costs and outcome masses use exact integers. The finite charged values evaluate the reset entropy numerically. Exhaustive partitions independently check the two-message sort through two cells. The strict-population limit includes an analytic truncation bound, and the limiting zero at `k_BT=2` has a rational certificate. Use `--n` to select copy counts and `--limit-cutoff` to adjust the reported limit bound. [Qutrit model and proof](../science/permutation_symmetric_qutrits.md)

The permutation checks use computational basis inputs and model reversible function evaluation as XOR into a target register. The finite spectrum and Gibbs checks use exact integer shell counts, with floating-point arithmetic for entropy and irrational Gibbs weights.

## Mixed-source checks

```sh
python3 verification/verify_mixed.py
```

The [script](verify_mixed.py) constructs the two-qubit density from the two physical preparations, traces the measurement effect against it and compares its output to the [channel formula](../science/adaptive_readout.md). It solves the Gibbs entropy match by bisection with 100 additional cells. It also tests all nonconstant binary reports of a three-step adaptive readout whose measurement bases depend on previous outcomes.

```text
Adaptive bound 0.029797096, tilt 0.035496540, 100 extra cells 0.035146812
254 binary compressions, largest information ratio 0.002939453
```

The price $`\beta\tau=1/30`$ lies strictly between the adaptive ceiling and the conditional work ratio. Forcing the **exact** repeated trial state instead would charge the larger exponent $`\ln(1+s/(2\sqrt{p(1-p)}))`$, obtained from the largest eigenvalue after filtering by the inverse square root of the reference. The script checks that this would reduce the ratio below 0.001 for $`s=0.01`$. That is why the [two projections](../science/mixed_sources.md#paying-for-one-rare-bit) matter.

These are finite diagnostics of the proof ingredients. The compression test covers one adaptive tree. The universal adaptive bound and existence of a sufficiently large collective protocol rely on the analytical arguments.
