# A separable qubit source that requires collective readout

[Break-even theorem](mixed_sources.md) · [Verification](../verification/README.md) · [Model](model.md)

Can Alice measure each incoming qubit, remember every result, then compress her notes into the message for Bob? The following source separates this strategy from a single collective yes-or-no measurement. Bob is allowed a collective unitary in both cases.

## Source and price

Let $`H=|1\rangle\langle1|`$, $`\beta=\ln3`$ and write $`G(q)=\mathrm{diag}(1-q,q)`$. Take

```math
a=\frac14,\quad r=\frac18,\quad p=\frac{99}{100},\qquad
|c_\pm\rangle=\sqrt p\,|0\rangle\pm\sqrt{1-p}\,|1\rangle .
```

A fair sign prepares the separable pair

```math
\rho_{CB}=\tfrac12\sum_{\pm}|c_\pm\rangle\langle c_\pm|\otimes G(a\pm r).
```

The sign is hidden. The controller states have overlap $`0.98`$. The battery marginal $`G(a)`$ is thermal, and every one-copy conditional battery is passive because its excitation lies between $`1/8`$ and $`3/8`$.

**At $`\beta\tau=1/30`$ a collective controller measurement with one binary message gives strictly positive mean work after reset for some finite block. Every adaptive readout of one controller cell at a time fails, even with arbitrary classical memory and any finite final alphabet.**

Only the final record incurs a charge. The comparison grants free internal classical processing and storage to the adaptive strategy. Each step can choose any untouched controller cell and any measurement based on all prior results, but no quantum system can carry information to a later step. Bob waits for the final report in both protocols.

## Collective lower bound

The marginal is $`\omega=\mathrm{diag}(p,1-p)`$. Expanding the [steering formula](mixed_sources.md#steering-and-the-upper-bound) gives

```math
\mathcal N(\sigma)=G(a+r\,\mathrm{Tr}(X\sigma)),
\quad X=|0\rangle\langle1|+|1\rangle\langle0|.
```

Take $`\sigma_s=\omega+sX/2`$ for small positive $`s`$. Its eigenvalues are $`(1\pm\sqrt{(2p-1)^2+s^2})/2`$. With $`h`$ binary entropy and $`d(q\Vert a)`$ binary relative entropy,

```math
\begin{aligned}
D(\sigma_s\Vert\omega)
 &=h(p)-S(\sigma_s)
   =\frac{s^2\ln99}{4(2p-1)}+O(s^4),\\
D(\mathcal N(\sigma_s)\Vert G(a))
 &=d(a+rs\Vert a)
   =\frac{r^2s^2}{2a(1-a)}+O(s^3).
\end{aligned}
```

Consequently $`\eta_1\ge 3.92/(24\ln99)\gt 1/30`$, using $`\ln99\lt4.6`$. The [rare-bit protocol](mixed_sources.md#paying-for-one-rare-bit) applies. Its measurement acts jointly on many controllers even though this divergence ratio uses just one input.

For a scale check, $`s=0.01`$ gives a ratio of about $`0.035497`$. With 100 additional thermal cells per tilted cell the entropy-matched conditional work times $`\beta`$, divided by the input divergence, tends to about $`0.035147`$. The strict margin remains after counting the additional cells.

## Information from one local measurement

Let $`T`$ be the full outcome of an arbitrary measurement on one controller, with law $`w`$. Write $`\sigma_T`$ for the corresponding auxiliary ensemble and $`x_T=\mathrm{Tr}(X\sigma_T)`$. Its mean is zero and $`|x_T|\le1`$. Since squared Bloch length is at most one, Jensen's inequality on the $`Z`$ component gives

```math
\mathbb E_w x_T^2\le 1-(2p-1)^2=v_0=0.0396 .
```

For any changed law $`P`$ on the outcomes write $`s=\mathbb E_P x_T`$. We claim

```math
D(P\Vert w)\ge B s^2,\qquad
B=(1+v_0)\ln(1+1/v_0)-1.
```

Indeed for $`t\ge0`$, expanding the exponential and bounding each absolute moment from order two on by $`v_0`$ gives

```math
\log\mathbb E_w e^{\pm t x_T}\le v_0(e^t-1-t).
```

Compare $`P`$ to the law proportional to $`e^{\pm t x_T}w`$ with the sign of $`s`$. Nonnegative relative entropy yields the lower bound $`t|s|-v_0(e^t-1-t)`$. At $`t=\ln(1+|s|/v_0)`$ this is $`f(|s|)`$ for

```math
f(y)=(v_0+y)\ln(1+y/v_0)-y .
```

Since $`f(0)=f'(0)=0`$ and $`f''(y)=1/(v_0+y)`$, the ratio $`f(y)/y^2=\int_0^1(1-z)f''(yz)\,dz`$ decreases to $`f(1)=B`$ on the unit interval. This proves the claim. Infinite divergence is harmless.

On the battery side, the largest second derivative of $`d(q\Vert a)`$ on the allowed interval occurs at $`a-r`$. Hence

```math
d(a+rs\Vert a)\le\frac{r^2s^2}{2(a-r)(1-a+r)}=\frac{s^2}{14}.
```

Apply these bounds to each posterior $`P=w(\cdot\mid J=j)`$ for a stochastic processing $`T\to J`$. The conditional battery has excitation $`a+rs`$. Averaging gives

```math
I(B;J)\le\lambda I(T;J),\qquad
\lambda=\frac1{14 B}\lt 0.03\lt \frac1{30}.
```

For instance $`1+1/v_0\gt26`$ and $`\ln26\gt3.25`$ suffice for the strict inequality. All expectation bounds also apply to continuous outcome laws. Here and below battery states before Bob's operation are diagonal, so their mutual information can be evaluated on the classical excitation variables.

## Adaptive induction

Fix any initial random seed. Call the first battery $`B_1`$, the remaining batteries $`R`$ and the first full transcript $`T`$. Conditional on $`T`$, the first battery is independent of the joint pair $`(R,J)`$. Unconditionally $`R`$ is independent of $`(B_1,T)`$. These are consequences of independent pairs and the absence of quantum memory from the first readout. Applying the single-cell bound and then data processing,

```math
\begin{aligned}
I(B_1R;J)
 &= I(B_1;J)+I(R;B_1J)\\
 &\le \lambda I(T;J)+I(R;TJ)\\
 &= \lambda I(T;J)+I(R;J\mid T)\\
 &\le \lambda [I(T;J)+H(J\mid T)]=\lambda H(J).
\end{aligned}
```

The last inequality uses induction on the remaining cells for each fixed first transcript. The base case uses $`I(T;J)\le H(J)`$. Early stopping can be padded with ignored cells. For an independent seed $`F`$ the same argument gives

```math
\begin{aligned}
I(B^n;J)&\le I(B^n;JF)=I(B^n;J\mid F)\\
&\le\lambda H(J\mid F)\le\lambda H(J).
\end{aligned}
```

Finally $`\beta W\le I(B^n;J)`$ by the [thermal work bound](mixed_sources.md#steering-and-the-upper-bound). Thus even a strategy retaining all previous classical results and compressing them optimally cannot pay its reset charge. The conclusion relies on the specified readout restriction. It does not cover a persistent quantum memory or interactive battery feedback.
