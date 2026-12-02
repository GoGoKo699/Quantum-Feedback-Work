# Feedback circuit for a battery purified by Bell pairs

Let $`A`$ be an $`n`$-qubit battery with Hamiltonian $`H_n=\Delta\sum_{i=1}^n |1\rangle\langle1|_i`$, where $`n\ge1`$ and $`\Delta\gt 0`$. The purifier consists of $`n`$ qubits $`B`$. Initially $`A_iB_i`$ is in $`|\Phi^+\rangle=(|00\rangle+|11\rangle)/\sqrt{2}`$ for each $`i`$. The battery marginal is maximally mixed and has mean energy $`n\Delta/2`$. Its energy is unchanged under any unassisted battery unitary.

## Measurement and feedback

1. Measure $`B_1,\ldots,B_b`$ in the computational basis and retain the $`b`$-bit result $`z`$. The results are uniform. Conditional on $`z`$, the battery state is $`|z\rangle\langle z|\otimes I/2^{n-b}`$.
2. Apply $`X`$ to battery bit $`i\le b`$ when $`z_i=1`$. The resulting state is uniform on the computational words $`0^b y`$, with $`y`$ ranging over the $`n-b`$ suffix bits. With the first bit most significant, these words represent the integers $`0,\ldots,2^{n-b}-1`$.
3. Apply the same permutation to the battery for every $`z`$. It maps the computational word for integer $`j`$ to the $`j`$th word in order of increasing Hamming weight, breaking ties by lexicographic order with $`0\lt 1`$. The ordering is zero-indexed.

The final battery state is uniform on the $`K=2^{n-b}`$ lowest-energy computational words. Within a branch its $`K`$ nonzero eigenvalues are all $`1/K`$. Minimizing the energy over battery unitaries places their support in the lowest $`K`$ energies, including an arbitrary choice within a partially occupied degenerate shell. The circuit realizes that support in every branch while measuring just $`b`$ of the purifier qubits. These branches fill the lowest $`2^n`$ cells of the [replicated energy ladder](finite_feedback.md), attaining the gross optimum for $`M=2^b`$. When $`b=0`$ the battery state stays maximally mixed. When $`b=n`$ it becomes $`|0^n\rangle\langle0^n|`$.

If the uniform record is reset in isolation against a bath at temperature $`T`$, its ideal reset cost is $`k_B T b\ln 2`$. The conditional battery marginal after feedback is independent of $`z`$. The subtraction here uses the isolated record. An erasure protocol with access to other systems and side information would require a separate resource model.

## Reversible Hamming rank and unrank

Write $`A_w=\sum_{k=0}^{w-1}\binom{n}{k}`$ for the first rank in weight shell $`w`$, with $`A_0=0`$ and $`A_{n+1}=2^n`$. Set $`\binom{m}{k}=0`$ for $`k\lt 0`$ or $`k\gt m`$. Define $`\mathrm{rank}(x)`$ and its inverse as follows.

- **Rank.** Set $`w=|x|`$, $`r=A_w`$, and $`u=w`$. Scan bits $`i=1,\ldots,n`$ from most to least significant. If $`x_i=1`$, add $`\binom{n-i}{u}`$ to $`r`$, then decrement $`u`$. If $`x_i=0`$, leave both unchanged. The term added counts the suffixes with the same weight on the lexicographically earlier branch that places a zero at position $`i`$.
- **Unrank.** Find $`w`$ with $`A_w\le r\lt A_{w+1}`$, set $`j=r-A_w`$, and set $`u=w`$. At each bit $`i=1,\ldots,n`$, compute $`c=\binom{n-i}{u}`$. If $`j\lt c`$, output a zero. Otherwise output a one, subtract $`c`$ from $`j`$, and decrement $`u`$. The procedure stays within the chosen branch's rank interval at each step. It terminates with $`j=u=0`$.

Both maps are ordinary fixed-length Boolean functions. A concrete circuit can use the following unrolled components.

- Use binary ripple-carry addition and subtraction, with comparisons implemented by subtraction and the final borrow. Counters for remaining weight use $`\lceil\log_2(n+1)\rceil`$ bits. Ranks and binomial values use $`n`$ bits. The sentinel $`A_{n+1}=2^n`$ can be handled by omitting its final comparison.
- Hardwire cumulative and binomial values for each fixed $`n`$. For a lookup indexed by a live weight counter, test equality against each possible weight in parallel or sequentially. Each equality flag is an AND of the counter's indexed literals. For each bit of the output constant, XOR the corresponding flag into that bit whenever the constant has a one there. Exactly one flag is active. This uses $`O(n^2)`$ Boolean gates per lookup, including the equality tests and output selection. The shell search in unrank uses $`n`$ comparisons against hardwired $`A_w`$ and chooses the largest $`w`$ that passes.
- Implement each scan step with fixed wiring and conditional selection. Addition, subtraction, comparison, and selection on a word all cost $`O(n)`$ Boolean gates. Counting the input weight costs $`O(n\log n)`$ and each map uses $`n+O(1)`$ lookups and $`O(n)`$ scan steps. Thus both maps have Boolean circuits of size $`O(n^3)`$ with fan-in at most two.

For either Boolean function $`F`$, allocate a clean wire for each intermediate bit and compute it reversibly using NOT, CNOT, and Toffoli. In particular an AND writes to a clean target by Toffoli, and XOR uses CNOT. Copy the $`n`$ output bits into a target register by XOR, then reverse the intermediate computation. This implements $`R_F\,|x\rangle|y\rangle|0\rangle=|x\rangle|y\oplus F(x)\rangle|0\rangle`$. Reversing the gates clears the temporary bits even on a superposition of $`x`$.

The battery permutation is implemented in place. Use a clean $`n`$-bit register $`Y`$ and first apply $`R_{\mathrm{unrank}}`$ with the battery $`X`$ as input and $`Y`$ as target. Next apply $`R_{\mathrm{rank}}`$ with $`Y`$ as input and $`X`$ as target. Since $`\mathrm{rank}(\mathrm{unrank}(x))=x`$, this clears $`X`$. Swap $`X`$ and $`Y`$ bitwise. The battery holds $`\mathrm{unrank}(x)`$ and every work bit is returned to zero.

The protocol uses $`b`$ single-qubit measurements, at most $`b`$ conditional $`X`$ gates, $`O(n^3)`$ elementary reversible gates, and $`O(n^3)`$ initially clean work bits. The cubic bound applies separately to the Toffoli count and to the total count. Fixed binomial coefficients can be generated classically using Pascal's triangle. These are upper bounds from explicit unrolling, with no claim of optimal gate count, depth, or workspace. The gate counts describe a logical circuit and exclude measurement hardware, timing and connectivity overhead, and the physical implementation of the driving controls.

## Finite-size work

Let $`t`$ be the smallest weight with $`\sum_{k=0}^t\binom{n}{k}\ge K`$, and let $`q=K-\sum_{k=0}^{t-1}\binom{n}{k}`$ be the number of occupied words in the last shell. Gross work, defined as the mean battery energy decrease, is

```math
\frac{W_{n,b}}{\Delta}
=\frac{1}{K}\left[\sum_{k=0}^{t-1}\left(\frac{n}{2}-k\right)\binom{n}{k}+q\left(\frac{n}{2}-t\right)\right]
=\frac{\frac{n}{2}\binom{n-1}{t-1}+q(\frac{n}{2}-t)}{K}.
```

The second equality telescopes using $`(n-2k)\binom{n}{k}=n[\binom{n-1}{k}-\binom{n-1}{k-1}]`$. This expression charges every measurement outcome with its actual probability. The work net of the ideal isolated-record reset is $`W_{n,b}-k_B T b\ln 2`$.

For even $`n`$ and $`b=1`$, the support contains every word of weight below $`n/2`$ and half the words of weight $`n/2`$. The last shell contributes zero deviation from $`n/2`$. Hence the exact gross work and its leading asymptotic are

```math
W_{n,1}=\Delta\,\frac{n\binom{n}{n/2}}{2^{n+1}}
=\Delta\sqrt{\frac{n}{2\pi}}\left(1+O(n^{-1})\right).
```

### Fixed outcome alphabet

When the alphabet size $`M\gt 1`$ is fixed, partition the purifier's computational indices into $`M`$ contiguous intervals with cardinalities $`\lfloor 2^n/M\rfloor`$ or $`\lceil 2^n/M\rceil`$. Compute the interval label reversibly into a clean register and measure only this label. This implements the projectors onto the interval subspaces. On the battery subtract the branch's interval start modulo $`2^n`$, then apply the common unrank permutation. Each branch occupies its corresponding number of lowest-energy battery words, so the branches jointly fill the lowest $`2^n`$ cells of the replicated ladder. Interval labels can be computed by $`M-1`$ comparisons against the fixed interval boundaries. The Bell circuit above gives the power-of-two case $`M=2^b`$ using only the first $`b`$ purifier measurements and a prefix reset.

To obtain the leading term, let $`X_n\sim\mathrm{Bin}(n,1/2)`$ and $`Y_n=(X_n-n/2)/(\sqrt n/2)`$. The standardized cutoff for a lowest-energy fraction approaching $`1/M`$ tends to $`z_M=\Phi^{-1}(1/M)`$ by the central limit theorem, where $`\Phi`$ is the standard normal distribution function. All branches have the same limiting standardized conditional mean. Since $`\mathbb E Y_n^2=1`$, uniform integrability gives that mean as $`-M\phi(z_M)`$, with $`\phi`$ the corresponding normal density. Partial occupancy of the boundary shell has a vanishing effect on this mean because the limiting law has no atom. Therefore

```math
W_{n,M}=\frac{\Delta}{2}\,M\phi(z_M)\sqrt n+o(\sqrt n).
```

The isolated-record reset cost is at most $`k_B T\ln M`$, so it leaves this leading term unchanged at fixed $`T`$.

### Growing sublinear number of bits

Suppose $`b\to\infty`$ and $`b/n\to0`$. The selected fraction is $`2^{-b}`$. The fair-binomial tail satisfies, for fixed $`a\gt 0`$,

```math
\ln\Pr\!\left(X_n\le\frac n2-a\sqrt{nb}\right)=-2a^2b+o(b).
```

For the upper bound use the Chernoff bound $`\Pr(n/2-X_n\ge s)\le e^{-2s^2/n}`$. For the lower bound tilt to a binomial with success probability $`p=1/2-a\sqrt{b/n}-2/\sqrt n`$. A window of radius $`\sqrt n`$ about the tilted mean has probability at least $`3/4`$ by Chebyshev's inequality and lies below the cutoff. On the window the log likelihood ratio between the fair and tilted laws is $`-nD(p,1/2)+O(\sqrt b)`$, with $`D`$ the binary relative entropy with population arguments and natural logarithms. Expanding the divergence gives $`nD(p,1/2)=2a^2b+o(b)`$.

Consequently the energy cutoff is below $`n/2`$ by $`(1+o(1))d_n`$, where $`d_n=\sqrt{nb\ln2/2}`$. The conditional mean deviation in the selected part of the spectrum is at least the cutoff deviation. To bound it from above, put $`u=(1+\epsilon)d_n`$ for fixed $`\epsilon\gt 0`$ and $`V_n=n/2-X_n`$. Its excess above $`u`$ in the selected part is at most $`2^b\mathbb E[(V_n-u)_+]`$. Integrating the Chernoff bound gives $`2^b\mathbb E[(V_n-u)_+]\le 2^b[n/(4u)]e^{-2u^2/n}=o(d_n)`$. Sending $`\epsilon`$ to zero yields

```math
W_{n,b}=\Delta\sqrt{\frac{nb\ln2}{2}}\,(1+o(1)).
```

At fixed $`T`$ and $`\Delta\gt 0`$, the isolated-record reset cost is $`O(b)=o(\sqrt{nb})`$ in this regime.
