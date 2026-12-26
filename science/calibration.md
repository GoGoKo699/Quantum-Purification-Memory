# Why the noise scale matters

The [threshold and cubic gap converse](noisy-memory.md) allow the controller to use a noise bound. The [amplified stream](noisy-stream.md) uses such a bound to set its gain. A single controller sequence independent of that bound **cannot** attain coefficient one for every sequence $`N\lambda\to0`$. It may adapt to the entire observed history. The issue is how much damage one unseen replacement can do when the clean protocol is nearly optimal.

Here $`N`$ counts all copies and $`m`$ counts those before a particular gap. The input spectrum is $`(3/4,1/4)`$. Between arrivals the only quantum system is a qubit. The classical record is unrestricted. The output is unconditional and there is no gap after copy $`N`$.

## A tradeoff for the same controller

Hold all operations fixed, including any nominal noise parameter. Write $`e_0`$ for the uniform-axis mean infidelity with no replacements and $`e_m`$ for the mean with exactly one replacement, after copy $`m`$. Write $`e(\lambda)`$ for the mean under independent replacements. All three average over internal randomness. Their respective worst-axis losses are at least as large.

For $`N\ge1024`$ and $`N/2\le m\lt N`$ we will prove

```math
\Delta(1+2N e_m)\ge\frac1{240},
\qquad \Delta=(N+4)e_0-1 .
```

Thus $`Ne_0\to1`$ forces $`Ne_m\to\infty`$ uniformly throughout the second half of the stream. Even when the controller is tuned for the actual rate, we obtain

```math
(N+4)e(\lambda)-1\ge\frac{\sqrt{N\lambda}}{2880},
\qquad 0\le N\lambda\le\frac12 .
```

The constants are conservative. This is a lower bound on excess above the finite-sample floor. The optimal rate of that excess remains open.

## What near equality forces

Rotate all inputs by a common Haar random rotation and undo it on the output. This uses a classical seed. The replacement channel commutes with rotations, so for each fixed pattern the rotated channel has constant risk equal to the original axis average. Its output Bloch vector on axis $`n`$ is $`(1-2e)n`$ by covariance, with $`e`$ the pattern's mean risk. The same rotation works for all patterns.

Work at the north pole in the basis $`0,1`$. Put $`\rho=\mathrm{diag}(3/4,1/4)`$, $`\sigma_j=\rho^{\otimes j}`$ and $`O=|0\rangle\langle1|`$. Define

```math
D_j=\frac{2}{\sqrt N}\sum_{i=1}^j O_i,
\qquad F=\sqrt N\,O .
```

Use the local coordinate $`z=(n_x+i n_y)/2`$ and the Wirtinger derivative holding $`\bar z`$ fixed. The input derivative at zero is $`|1\rangle\langle0|/2`$ for a single copy and $`\sqrt N\,\sigma_N D_N^\dagger`$ for all copies. For any isometry $`V`$ dilating the channel of this pattern, differentiation of the output expectation of $`O`$ gives

```math
\mathrm{Tr}(\sigma_N D_N^\dagger V^\dagger F V)=1-2e .
```

Identity factors on environments are implicit. The squared norms of $`F V\sqrt{\sigma_N}`$ and $`V D_N\sqrt{\sigma_N}`$ in Hilbert–Schmidt norm are $`Ne`$ and $`1`$. Cauchy–Schwarz and expansion of the square give

```math
\begin{aligned}
(N+4)e-1 &\ge 4e^2,\\
\|(F V-V D_N)\sqrt{\sigma_N}\|_2^2
  &=(N+4)e-1 .
\end{aligned}
```

In particular every pattern has nonnegative excess. For the clean channel the right side is $`\Delta`$. Small excess forces the output operation $`F`$ to act almost as the sum of input operations $`D_N`$ through the dilation.

## Restricting the identity to the prefix

Refine the clean encoder through copy $`m`$ into Kraus maps $`K_y`$ to the memory qubit, with $`\sum_y K_y^\dagger K_y=I`$. Include the rotation seed in the record. A refinement index is for analysis only. The decoder uses only the original observed history. For continuous records one may take a density of the positive Choi-matrix measure against its trace and use columns of the positive matrix square root as vectorized Kraus operators. Sums then include integrals against a state-independent measure. Full input rank fixes the support of each prefix branch to the range of $`K_y`$ for every axis. We never divide by a branch eigenvalue.

Let $`V_y`$ dilate the remaining decoder acting on the memory and all remaining inputs. The decoder acts on the whole qubit, including states reached after replacement. Purify $`\sigma_{N-m}`$ as $`|\xi\rangle`$ and define the isometry and compression

```math
H_y u=(V_y\otimes I)(u\otimes|\xi\rangle),
\qquad T_y=H_y^\dagger F H_y .
```

Take the clean dilation to have components $`V_y(K_y\otimes I)`$ in orthogonal record spaces. In the squared error above, evaluate the suffix with its purification and apply the contraction $`H_y^\dagger`$ to each component. The suffix part of $`D_N`$ drops out because $`\mathrm{Tr}(\sigma_{N-m} D_{N-m})=0`$. This gives

```math
\sum_y\|(T_y K_y-K_y D_m)\sqrt{\sigma_m}\|_2^2
\le \Delta .
```

For the single replacement the prefix weights $`w_y=\mathrm{Tr}(K_y\sigma_m K_y^\dagger)`$ stay the same and the decoder receives $`I/2`$. Since $`T_y^\dagger T_y\le H_y^\dagger F^\dagger F H_y`$, the operator norms satisfy

```math
M=\sum_y w_y\|T_y\|^2
\le \sum_y w_y\,\mathrm{Tr}(T_y^\dagger T_y)
\le 2N e_m .
```

This is where the absence of flags enters. Both inequalities concern the same decoder.

## Why a two-dimensional memory forces large decoder norms

Put $`B_y=\sqrt{\sigma_m}K_y^\dagger`$. These matrices have two columns, $`\sum_y B_y B_y^\dagger=\sigma_m`$ and $`\|B_y\|_2^2=w_y`$. Taking adjoints of the prefix estimate gives

```math
\begin{aligned}
C&=\sqrt{\sigma_m}D_m^\dagger\sigma_m^{-1/2}
  =D_m^\dagger/\sqrt3,\\
\sum_y\|C B_y-B_y T_y^\dagger\|_2^2&\le\Delta .
\end{aligned}
```

For $`Z=|0\rangle\langle0|-|1\rangle\langle1|`$ let $`P`$ project onto $`\sum_i Z_i\lt m/4`$ in the prefix. The mean of each $`Z_i`$ is $`1/2`$, so Hoeffding's inequality gives $`\eta=\mathrm{Tr}(\sigma_m P)\le e^{-m/32}`$. For any complex $`a`$,

```math
\begin{aligned}
\|(C-aI)b\|^2 &\ge \langle b,[C^\dagger,C]b\rangle,\\
[C^\dagger,C]&=\frac4{3N}\sum_{i=1}^m Z_i
\ge \frac16 I-\frac53 P .
\end{aligned}
```

The first line follows by subtracting the nonnegative squared norm of $`(C^\dagger-\bar a I)b`$. The second uses $`m\ge N/2`$. In particular an approximate eigenvector of $`C`$ must be small or have substantial weight in the exceptional subspace.

Use a unitary Schur basis for each $`T_y^\dagger`$, changing the columns of $`B_y`$ accordingly. A measurable choice follows by ordering the two eigenvalues and completing a normalized eigenvector by an orthogonal vector, with fixed tie choices. Suppress $`y`$ and write

```math
\begin{aligned}
T_y^\dagger&=\begin{pmatrix}a&h\\0&d\end{pmatrix},
\quad B_y=(b_1,b_2),\\
C B_y-B_y T_y^\dagger&=(u_1,u_2).
\end{aligned}
```

The first column obeys $`(C-aI)b_1=u_1`$. Hence with $`x^2=6\Delta+10\eta`$,

```math
A=\sum_y\|b_1\|^2\le x^2 .
```

The second column obeys $`(C-dI)b_2=u_2+h b_1`$. The same commutator estimate gives

```math
\|b_2\|\le\sqrt6\big(\|u_2\|+\|T_y\|\,\|b_1\|\big)
              +\sqrt{10}\,\|P b_2\| .
```

Multiply by $`\|b_2\|`$ and sum. Since $`\|b_2\|^2\le w_y`$, Cauchy–Schwarz bounds the mixed term by $`\sqrt{6MA}`$. The other terms together are at most $`\sqrt2\,x`$. Thus

```math
1-A\le\sqrt2\,x+\sqrt{6M}\,x .
```

Now $`A\le\min(1,x^2)\le x`$, so $`1\le12(1+M)x^2`$ after squaring. For $`N\ge1024`$,

```math
\eta\le e^{-N/64}\le\frac4{(N+4)^2}\le\Delta .
```

Consequently $`x^2\le16\Delta`$. Together with $`M\le2N e_m`$ this proves the claimed tradeoff, even with $`1/192`$ in place of $`1/240`$.

## Mixing patterns and choosing the rate

Let $`t=N\lambda\le1/2`$. The clean pattern has probability at least $`1/2`$. The patterns with exactly one replacement after $`m\ge N/2`$ have total probability at least $`t/6`$, since there are $`\lfloor N/2\rfloor`$ such gaps and each has probability $`\lambda(1-\lambda)^{N-2}\ge\lambda/2`$. The excess is linear in the pattern probabilities. Every other pattern contributes a nonnegative amount.

If $`\Delta\ge1/1440`$, the clean contribution alone is at least $`1/2880`$. Otherwise each such single replacement has excess

```math
(N+4)e_m-1\ge\frac1{480\Delta}-\frac32
\ge\frac1{960\Delta}.
```

Thus in this case the excess is at least

```math
\frac{\Delta}{2}+\frac{t}{5760\Delta}
\ge\sqrt{\frac{t}{2880}} .
```

This proves the stated square-root bound. It applies to each fixed controller evaluated at its actual noise rate.

Finally suppose one controller sequence worked for every vanishing $`t`$. At zero noise it would have $`\Delta\to0`$. Choose $`t_N=\Delta`$ for all sufficiently large $`N`$ and set $`\lambda_N=t_N/N`$. The same controller now incurs excess at least $`1/5760`$ from single replacements alone. This contradicts coefficient one. The argument also works if only positive rates are allowed, since running at $`\lambda=N^{-3}`$ forces the same clean limit by the probability of the clean pattern. A specified vanishing upper envelope still permits the [tuned construction](noisy-stream.md).
