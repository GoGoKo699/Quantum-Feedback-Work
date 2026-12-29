# The reset price for a thermal battery with a mixed source

[Model](model.md) · [Separable qubit example](adaptive_readout.md) · [Prior work](../references/RELATED_WORK.md)

Suppose Alice holds only part of the information about a battery. Is there a price for erasing her message above which feedback never pays? The answer depends on how well the source transmits distinguishability from a specific reference state.

## Task and criterion

Take independent copies of any known finite state $`\rho_{CB}`$. Alice holds $`C`$. Bob's marginal is $`\gamma=e^{-\beta H}/Z`$, with nonconstant finite-dimensional Hamiltonian $`H`$ and $`0\lt\beta\lt\infty`$. Bob has the sum Hamiltonian $`H_n`$ on $`n`$ batteries. Alice sends the outcome $`J`$ of one measurement of her block. Bob applies one conditional cyclic unitary. The gross work $`W`$ is his mean energy decrease. The Gibbs marginal makes the best unconditioned gain zero. We charge $`\tau H(J)`$ for the isolated final record, with $`\tau\ge0`$ in energy per nat and all logarithms natural.

Write $`\omega=\rho_C`$ in its eigenbasis and restrict to its support. Let $`A`$ be a copy of that space. Define the channel $`\mathcal N:A\to B`$ by

```math
|\Omega\rangle=\sum_i\sqrt{\omega_i}|i\rangle_C |i\rangle_A,\qquad
\rho_{CB}=(\mathrm{id}\otimes\mathcal N)(|\Omega\rangle\langle\Omega|).
```

Indeed, filtering $`\rho_{CB}`$ on $`C`$ by $`\omega^{-1/2}`$ on both sides yields a positive Choi matrix with partial trace $`I_C`$. Thus $`\mathcal N`$ is completely positive and trace preserving, and $`\mathcal N(\omega)=\gamma`$. The system $`A`$ is a mathematical representation. No extra purification is supplied. For background on this coefficient, see [Hirche, Rouzé and Stilck França](../references/RELATED_WORK.md#partial-information-and-the-price-of-a-record).

Use $`D(\xi\Vert\nu)=\mathrm{Tr}\,\xi(\log\xi-\log\nu)`$. For a state $`\nu`$ write $`\nu_m=\nu^{\otimes m}`$. Define the fixed-reference contraction coefficients

```math
\eta_m=\sup_{\sigma\ne\omega_m}
  \frac{D(\mathcal N^{\otimes m}(\sigma)\Vert\gamma_m)}
       {D(\sigma\Vert\omega_m)},\qquad
\eta_\infty=\sup_{m\ge1}\eta_m .
```

The supremum is over density matrices on $`A^m`$, with value zero for a trivial space. Data processing gives $`0\le\eta_m\le1`$. Unused inputs at $`\omega`$ show monotonicity in $`m`$.

**Break-even theorem.** For every alphabet cap $`M\ge2`$, some finite block has $`W-\tau H(J)\gt0`$ if and only if

```math
\beta\tau\lt\eta_\infty .
```

One bit suffices throughout the open region. At or above equality no finite alphabet works. A product source has coefficient zero. A full purification has coefficient one, since the channel on the supported input is unitary up to basis choices. For a separable source $`\eta_\infty=\eta_1`$, as shown below.

The criterion concerns the sign of total mean gain, allowing idle copies. It gives neither a useful block length nor a positive work rate with a fixed alphabet. In fact the next bound limits gross work to $`\log(M)/\beta`$.

## Steering and the upper bound

A measurement with effects $`E_j`$ gives

```math
p_j\sigma_j=\sqrt{\omega_n} E_j^{\mathsf T}\sqrt{\omega_n},
\qquad
\xi_j=\mathcal N^{\otimes n}(\sigma_j).
```

Here $`\sigma_j`$ is normalized on the auxiliary input and $`\xi_j`$ is the conditional battery state for a nonzero outcome probability $`p_j`$. This follows by expanding the purification. Conversely, every decomposition $`\sum_jp_j\sigma_j=\omega_n`$ gives measurement effects by inverting the first formula and transposing. The reachable battery ensembles can therefore be much smaller than those in [full-purification feedback](finite_feedback.md).

The energy decrease on a battery state $`\xi`$ multiplied by $`\beta`$ is exactly the drop in $`D(\xi\Vert\gamma_n)`$, since the unitary preserves entropy. Drop the nonnegative final divergence and use the average states $`\gamma_n`$ and $`\omega_n`$ to obtain

```math
\begin{aligned}
\beta W
&\le \sum_j p_jD(\xi_j\Vert\gamma_n)= I(B^n;J)\\
&\le \eta_n\sum_j p_jD(\sigma_j\Vert\omega_n)
 =\eta_n I(A^n;J)\le \eta_\infty H(J).
\end{aligned}
```

The mutual informations here use the respective ensembles before Bob's action. The last inequality is the entropy bound for a classical label.

## Paying for one rare bit

Choose finite $`m`$ and a trial state $`\sigma`$ with

```math
u=D(\sigma\Vert\omega_m)\gt0,\qquad
v=D(\mathcal N^{\otimes m}(\sigma)\Vert\gamma_m)\gt\beta\tau u.
```

To realize this ratio we need an event with conditional state close to $`\sigma^{\otimes k}`$ **and** probability with exponent $`u`$. Requiring the exact product state could force an unnecessarily expensive record.

Set $`\delta=k^{-1/4}`$ and $`L=-\mathrm{Tr}\,\sigma\log\omega_m`$. Use the following spectral projectors on $`k`$ blocks.

- $`P`$ selects positive eigenvalues of $`\sigma^{\otimes k}`$ whose negative logarithms per block lie within $`\delta`$ of $`S(\sigma)`$.
- $`Q`$ selects eigenvalues of $`\omega_m^{\otimes k}`$ whose negative logarithms per block lie within $`\delta`$ of $`L`$.

Each projector separately passes $`\sigma^{\otimes k}`$ with probability tending to one. For $`Q`$, the relevant classical distribution is the diagonal of $`\sigma`$ in the reference basis. Both statements follow by Chebyshev's inequality for the corresponding sums of independent variables.

Put $`X_k=QP\sigma^{\otimes k}PQ`$. Then $`\|X_k-\sigma^{\otimes k}\|_1=o(1)`$ by applying the gentle projection bound to each projector on the original state and using trace-norm contractivity of the second sandwich. For a projection with failure probability $`e`$, a purification vector differs from its projection by norm $`\sqrt e`$. The corresponding rank-one matrices differ by at most $`2\sqrt e`$ in trace norm by expanding the difference into two outer products. Partial trace preserves this upper bound. This argument allows noncommuting projectors. Moreover,

```math
X_k\le e^{-k(S(\sigma)-\delta)}Q
\le e^{k(u+2\delta)}\omega_m^{\otimes k}.
```

For $`z_k=\mathrm{Tr}\,X_k\to1`$ let $`\zeta_k=X_k/z_k`$ and $`p_k=z_ke^{-k(u+2\delta)}`$. The positive pair $`p_k\zeta_k,\ \omega_m^{\otimes k}-p_k\zeta_k`$ defines **one binary measurement** by the steering formula. No outcomes of the typicality projections need to be stored. Its full binary entropy obeys

```math
\frac{h(p_k)}{kp_k}=\frac{-\log p_k+O(1)}{k}\longrightarrow u.
```

## Converting the conditional state to work

Supply another $`b`$ ordinary source pairs per block of $`m`$, ignoring their controllers. Count all $`n=k(m+b)`$ cells. On the common outcome Bob does nothing. On the rare outcome his state is within $`o(1)`$ in trace norm of the product of $`k`$ copies of

```math
\theta_b=\mathcal N^{\otimes m}(\sigma)\otimes\gamma_b .
```

These extra thermal cells let a cyclic unitary convert nearly all the conditional divergence to work. For each sufficiently large fixed $`b`$ choose $`\beta_b\gt0`$ such that the Gibbs state $`g_b=e^{-\beta_b H}/Z_b`$ satisfies $`S(g_b)=S(\theta_b)/(m+b)`$. This is possible because the target approaches $`S(\gamma)`$, strictly inside the positive-temperature entropy range.

By [Alicki and Fannes, Theorem 3](https://arxiv.org/abs/1211.1209v2), applied to one block as a single system, the minimal final energy per block tends to $`(m+b)\mathrm{Tr}(Hg_b)`$. To see the packing behind this result, a typical subspace of the product input has rank at most $`\exp(k[S(\theta_b)+\epsilon])`$ and mass approaching one. Choose a slightly hotter Gibbs state with entropy per block greater than $`S(\theta_b)+2\epsilon`$. Its typical energy words approach its mean energy per block and outnumber the input rank, by bounding their individual probabilities from above. A permutation between eigenbases puts the occupied typical states there. The remaining mass costs vanishing energy per block. Let the temperature approach the matching one. The reverse bound follows from nonnegative divergence to the equal-entropy Gibbs state.

The perturbation of the actual conditional input changes energy per block before and after the unitary by at most $`(m+b)\|H\|\,o(1)`$ each. Thus the conditional optimal work $`W_{\rm rare}`$ satisfies

```math
\lim_{k\to\infty}\frac{\beta W_{\rm rare}}{k}
=v-(m+b)D(g_b\Vert\gamma).
```

Indeed the two comparison states have equal entropy, and the initial divergence from the reference for one block is $`v`$. The identity $`dS(\gamma_\beta)/d\beta=-\beta\,\mathrm{Var}_{\gamma_\beta}(H)\lt0`$ gives $`\beta_b-\beta=O(1/b)`$. The divergence is quadratic near its minimum, so the residual term is $`O(1/b)`$.

First choose finite $`b`$ making that term smaller than $`v-\beta\tau u`$. Then for sufficiently large finite $`k`$,

```math
\frac{\beta[W-\tau H(J)]}{kp_k}
=\frac{\beta W_{\rm rare}}{k}-\beta\tau\frac{h(p_k)}{kp_k}\gt0 .
```

Both branches count. The total gain of this construction can tend to zero with $`k`$. The strict sign at a finite block is the conclusion.

## Separable sources need only the one-copy coefficient

Filtering a separable state leaves its Choi matrix separable. Writing this matrix as a sum of positive first factors times normalized output states gives a measure-and-prepare channel, since the transposed first factors sum to the identity.

Take any input on $`A^n`$ and denote the channel's internal measurement labels by $`Z_i`$. Use $`A_{\lt i}`$ for earlier systems, and likewise for $`B,Z`$. The output divergence to $`\gamma_n`$ splits by the entropy chain rule into terms

```math
-\mathrm{Tr}\,\xi_{B_i}\log\gamma-S(B_i\mid B_{\lt i}).
```

Replace earlier outputs by $`Z_{\lt i}`$. This can only increase each term, since preparing the earlier outputs from these labels loses information. The resulting term is the average divergence of the conditional output on site $`i`$. Apply $`\eta_1`$ to bound it by $`\eta_1`$ times the average divergence of the corresponding conditional input to $`\omega`$. That average is

```math
-\mathrm{Tr}\,\xi_{A_i}\log\omega-S(A_i\mid Z_{\lt i})
\le -\mathrm{Tr}\,\xi_{A_i}\log\omega-S(A_i\mid A_{\lt i}).
```

Here $`\xi`$ denotes the relevant marginal at each stage. The second data-processing step uses measurement of earlier inputs. Summing gives $`\eta_n\le\eta_1`$, with equality by idle copies. This argument requires no general additivity conjecture.

The internal labels are unavailable to Alice. Even when $`\eta_1`$ determines the price, attaining a gain below the price may require a collective controller measurement. The [qubit example](adaptive_readout.md) proves this distinction.
