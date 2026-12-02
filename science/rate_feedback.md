# Feedback at a fixed rate

Take $`n`$ independent copies of the same pure battery–controller state with battery marginal $`\rho`$, and use the additive battery Hamiltonian $`H_n=\sum_{a=1}^n H^{(a)}`$. The controller may make a collective measurement with at most $`M_n`$ outcomes, followed by a collective battery unitary for each label. Assume $`\ln M_n/n\to R`$ with $`R\ge0`$ and set $`S=S(\rho)`$. Both entropies and rates use natural logarithms.

Set

```math
e(s)=\min_{\omega:\ S(\omega)\ge s}\mathrm{Tr}(H\omega),
\qquad 0\le s\le\ln d.
```

The optimum is the ground energy for $`s\le\ln g_0`$, where $`g_0`$ is the ground multiplicity. Between $`\ln g_0`$ and $`\ln d`$, it is the energy of the positive-temperature Gibbs state with entropy $`s`$. The maximally mixed state gives the upper endpoint. Relative entropy against a Gibbs state yields the equivalent form $`e(s)=\sup_{\beta\gt 0}(s-\ln\mathrm{Tr}\,e^{-\beta H})/\beta`$, including the endpoints by continuity. In particular, $`e`$ is convex and nondecreasing.

## Theorem 3. Cost at rate R

```math
\lim_{n\to\infty}\frac{C_{M_n}(\rho^{\otimes n},H_n;c)}{n}
=\min_{0\le r\le\min(R,S)}
\bigl[e(S-r)+c r\bigr].
```

The net mean work per supplied copy is the initial mean energy per copy minus this expression. Without a reset charge use $`c=0`$.

### Converse

For a realized record $`J`$, put $`r_n=H(J)/n`$ and $`\rho_j=\sigma_j/p_j`$ for the labels of positive probability. Entropy of mixing gives $`S(\rho^{\otimes n})\le H(J)+\sum_j p_j S(\rho_j)`$. Unitary feedback preserves each conditional entropy. Relative entropy against the tensor-power Gibbs state, optimized over its temperature, bounds the energy of any $`n`$-battery state $`\eta`$ below by $`n e(S(\eta)/n)`$. By convexity and monotonicity of $`e`$, the average energy per battery is at least $`e((S-r_n)_+)`$. Since $`r_n\le \ln M_n/n`$, minimizing this bound plus $`c r_n`$ proves the converse. Rates above $`S`$ only add reset cost once the energy bound reaches the ground floor.

### Attainment

Fix a rate $`0\lt r\lt R`$ with $`r\lt S`$. For any tolerance $`\epsilon\gt 0`$, the Schmidt basis of the tensor power has a typical set with mass tending to one and cardinality at most $`\exp(n(S+\epsilon))`$. Partition that set into at most $`\lceil e^{nr}\rceil`$ bins of rank at most $`\exp(n(S-r+2\epsilon))`$ for large $`n`$. Use an additional label for the atypical set. The rate slack ensures that this fits within the allowed alphabet. This is a projective measurement on the purifier. Use conditional permutations to place each typical bin in an energy subspace with enough states and low maximum energy.

To see the available subspace size, choose a distribution over the $`d`$ energy-basis levels with entropy strictly larger than the desired rank exponent and mean energy arbitrarily near $`e(S-r)`$. At exponents below $`\ln g_0`$, the ground space already suffices. Otherwise one can approach the required exponent from above along the Gibbs family. Rational types approaching that distribution supply exponentially many basis words of the specified mean energy, by the multinomial type count. The energy of the atypical branch contributes vanishing energy per copy, since its mass vanishes and its per-copy energy is uniformly bounded. The record entropy is at most $`nr+o(n)`$. Taking the tolerance to zero proves the bound at interior rates.

At $`r=0`$ one global permutation can place the typical source subspace in the low-energy subspace and send a single label. The case $`S=\ln d`$ and $`r=0`$ is attained by leaving the flat state unchanged. If $`S=0`$, a single unitary takes the pure battery to the ground space. Other rate boundaries follow by continuity. These arguments use the limit in $`n`$ before shrinking the typicality and rate tolerances.

## When is another bit worth its reset?

For $`c\gt 0`$, put $`\gamma_c=e^{-H/c}/\mathrm{Tr}(e^{-H/c})`$. On the nonconstant interior branch, the slope of $`e`$ at the entropy of an inverse-temperature-$`\beta`$ Gibbs state is $`1/\beta`$. The minimizing record entropy rate is therefore

```math
r_*=\min\{R,\ \max(0,S-S(\gamma_c))\}.
```

The controller stops buying entropy reduction when the residual battery reaches the entropy of the reset-temperature Gibbs state. If the initial marginal itself is Gibbs at temperature $`T_{\mathrm{in}}`$ and $`T\ge T_{\mathrm{in}}\gt 0`$, the same conclusion holds exactly at every block size. The Gibbs relative-entropy bound shows that the gross work is at most $`k_B T_{\mathrm{in}} H(J)`$, even with unrestricted $`M`$. The reset cost cancels or exceeds this amount, and using a single label attains zero net work. The separate [fixed-label analysis](lattice_feedback.md) addresses the order-one response missed by a per-copy rate when $`R=0`$.
