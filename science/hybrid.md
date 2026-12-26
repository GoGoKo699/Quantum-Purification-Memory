# Attaining the bound with one memory cut

In the [one-cut model](model.md), the encoder can act jointly on the first $`n-1`$ copies. It sends an $`M`$-dimensional quantum register and a classical record. The decoder can ignore the last copy. This freedom to act jointly matters for the construction below.

Write $`D=\mathrm{diag}(p)`$, $`a=p_1>p_2\ge\cdots\ge p_d>0`$ and $`g_j=a-p_j`$ for $`j\ge 2`$. Take $`1\le M\le d`$, since extra levels can be left unused. We achieve the following bound on the worst-case mean infidelity $`R_n`$.

```math
\limsup_{n\to\infty} nR_n
\le \sum_{j=2}^d \frac{p_j}{g_j^2}
  +\sum_{j=M+1}^d \frac{1}{g_j}.
```

This matches the [converse](converse.md). The register has a reference level and room for $`M-1`$ small complex amplitudes. Measuring an amplitude costs an extra $`1/g_j`$ in the leading coefficient. We therefore keep the directions with the smallest gaps coherent. The point to check is that measuring the other directions on the **same copies** leaves those amplitudes accurate enough.

## Local coordinates

Use the [pilot estimate](stream.md) on $`m=\lfloor n^{3/4}\rfloor`$ copies. Set $`N=n-1-m`$. In the ordered eigenbasis of the estimate, let $`\rho`$ be the true state and $`e_j`$ the coordinate vectors. Except on an event of probability $`o(n^{-1})`$, uniformly over input orientations,

```math
\|\rho-D\|\le\delta,\qquad
\delta=K n^{-1/3}.
```

Indeed, fixed-dimensional tomography has a tail bounded by $`C_1\exp(-c_1m\delta^2)`$ for operator error above $`\delta/2`$. The ordered eigenvalues then differ by at most $`\delta/2`$, which gives the stated bound by the triangle inequality. This also works if a tie straddles the cutoff. Condition on any good pilot record for the rest of the proof.

Choose the phase of the top eigenvector $`v`$ so its first coordinate is positive. Define $`t_j=\rho_{j1}/g_j`$. Then

```math
v=e_1+\sum_{j=2}^d t_je_j+O(\delta^2).
```

To see this, project $`(aI-D)v=(\rho-D)v`$ onto the lower coordinates. Their norm is at most $`\delta/g_2`$, so $`v_1=1+O(\delta^2)`$. Substituting $`e_1`$ for $`v`$ on the right now costs $`O(\delta^2)`$. No gap between lower eigenvalues enters.

## Measuring the directions beyond the cutoff

Put $`E_{ij}=|e_i\rangle\langle e_j|`$ and write

```math
B_j=\frac{E_{1j}}{g_j},\qquad
F(B)=\frac{1}{\sqrt N}\sum_{k=1}^N B^{(k)}.
```

Here $`B^{(k)}`$ acts on copy $`k`$, and $`\mathrm{tr}(\rho B_j)=t_j`$. For each $`j>M`$ use two Hermitian observables in the order

```math
X_j=\frac{B_j+B_j^*}{2},\qquad
Y_j=\frac{B_j-B_j^*}{2i}.
```

Their means are the real and imaginary parts of $`t_j`$, respectively. List the pairs in increasing order of $`j`$, calling the successive observables $`H_\ell`$. Give each its own pointer with $`[Q_\ell,P_\ell]=iI`$, initially in an independent centered real Gaussian wave function. Choose position variances

```math
\mathrm{Var}(Q_{X_j})=\frac{1}{4g_j},\qquad
\mathrm{Var}(Q_{Y_j})=\epsilon=N^{-1/8}.
```

Each momentum variance is the reciprocal of four times the position variance. Apply the unitaries $`U_\ell=\exp(-iF(H_\ell)P_\ell)`$ in list order, with total unitary $`U`$. Measure the positions and divide the readings by $`\sqrt N`$. Combine each pair as real plus $`i`$ times imaginary to obtain $`\widehat c_j`$.

### How much do earlier measurements change a reading?

Let $`\psi`$ purify the initial product state of copies and pointers. Write $`\|T\|_2=\|T\psi\|`$, so the squared norm is the input expectation of $`T^*T`$. For any prefix $`V=U_r\cdots U_1`$ and fixed one-copy matrix $`B`$, put $`b_h(B)=i\,\mathrm{tr}(D[H_h,B])`$. We claim

```math
\begin{aligned}
V^*F(B)V-F(B)
 &= L_r(B)+o_{L^2}(1),\\
L_r(B) &= \sum_{h=1}^r b_h(B)P_h .
\end{aligned}
```

In momentum coordinates $`q`$, the prefix acts as $`u(q)^{\otimes N}`$. Its one-copy factors are $`\exp(-iH_hq_h/\sqrt N)`$ in the same order. Taylor expansion of $`u(q)^*Bu(q)`$ along the line from zero to $`q`$ gives a linear term

```math
\frac{1}{\sqrt N}\sum_{h=1}^r q_h\, i[H_h,B]
```

and an operator-norm remainder $`O(|q|^2/N)`$. This bound holds for all $`q`$ because the undifferentiated factors are unitary. After summing over the copies in $`F`$, the remainder is $`O(|q|^2/\sqrt N)`$. The linear term now uses empirical averages of $`i[H_h,B]`$. Each average differs from its $`D`$-mean in input root mean square by $`O(N^{-1/2}+\delta)`$, by independence and the pilot bound.

The Gaussian moments satisfy $`\mathbb E|q|^2=O(N^{1/8})`$ and $`\mathbb E|q|^4=O(N^{1/4})`$. Integrating the two errors gives a total $`L^2`$ bound of

```math
O\big(N^{-3/8}+N^{1/16}(\delta+N^{-1/2})\big)
=o(1).
```

For $`Q_\ell`$, later couplings commute with the position and its own coupling shifts it by exactly $`F(H_\ell)`$. Consequently

```math
\begin{aligned}
U^*Q_\ell U &= Q_\ell+F(H_\ell)\\
 &\quad+L_{\ell-1}(H_\ell)+o_{L^2}(1).
\end{aligned}
```

Commutators between distinct pairs have zero diagonal. Within one pair,

```math
[X_j,Y_j]=\frac{i(E_{11}-E_{jj})}{2g_j^2}.
```

Thus only the second reading gets a leading disturbance, namely $`-P_{X_j}/(2g_j)`$. Its variance is $`1/(4g_j)`$. This equals the position variance in the first reading.

### Cost of a measured direction

After centering each reading, the copy fluctuations and the pointer terms in that reading are independent. The two copy variances sum to $`(a+p_j)/(2g_j^2)+O(\delta)`$, by squaring $`X_j,Y_j`$ and subtracting their squared means. The centered leading terms have bounded second moments, so the $`L^2`$ remainder changes the scaled mean square by $`o(1)`$. We obtain

```math
\begin{aligned}
N\mathbb E|\widehat c_j-t_j|^2
 &=\frac{a+p_j}{2g_j^2}+\frac{1}{2g_j}\\
 &\quad+\epsilon+o(1)\\
 &=\frac{a}{g_j^2}+o(1).
\end{aligned}
```

Project the vector $`\widehat c`$ onto the closed Euclidean ball of radius $`\delta/g_2`$ about zero and call the result $`c`$. The true vector $`(t_j)_{j>M}`$ belongs to this ball by the bound on the first column of $`\rho-D`$. Projection can only decrease the **sum** of squared errors. The deterministic bound on $`\|c\|`$ will control the decoder's normalization.

## Loading the coherent amplitudes

For $`2\le j\le M`$ put $`A_j=F(B_j)/\sqrt N`$. All $`b_h(B_j)`$ vanish because the measured pairs use other indices. The prefix estimate with $`V=U`$ therefore shows that $`\sqrt N(A_j-t_j I)`$ has the same second moment up to $`o(1)`$ after the couplings as before. Explicitly,

```math
\begin{aligned}
&N\|(A_j-t_jI)U\psi\|^2\\
&\quad=\mathrm{tr}(\rho B_j^*B_j)-|t_j|^2+o(1)\\
&\quad=p_j/g_j^2+o(1).
\end{aligned}
```

These are unconditional moments over the pointer outcomes. We can defer reading the pointers because the next operation acts only on the copies.

Define a map $`T`$ into the register tensored with the copies by

```math
\begin{aligned}
T&=e_1\otimes I+\sum_{j=2}^M e_j\otimes A_j,\\
S&=\sum_{j=2}^M A_j^*A_j.
\end{aligned}
```

Since $`T^*T=I+S`$, the encoder can apply the exact isometry $`W=T(I+S)^{-1/2}`$ and discard the copies. In the error estimate we can replace $`W`$ by $`T`$. Indeed,

```math
\begin{aligned}
(W-T)^*(W-T)
 &=(\sqrt{I+S}-I)^2\\
 &\le S^2/4 .
\end{aligned}
```

To bound the expectation of $`S^2`$ after $`U`$, fix the momenta $`q`$. The copies are then in a rotated product state. Each $`A_j`$ is an average of bounded one-copy operators with mean $`O(\delta+|q|/\sqrt N)`$, by the bound on $`\rho-D`$ and the one-copy rotations. Expand each four-factor product in $`S^2`$ into means and centered averages. In a term with $`s`$ centered factors, any copy index occurring just once has zero expectation. There are at most $`O(N^{\lfloor s/2\rfloor})`$ surviving index tuples before division by $`N^s`$. This argument preserves the order of factors on each copy.

Thus the conditional expectation is $`O((\delta+|q|/\sqrt N)^4+N^{-2})`$. Integration gives

```math
\|(W-T)U\psi\|^2
=O(\delta^4+N^{-7/4})=o(N^{-1}).
```

## Decoding and loss

The encoder sends the register, the pilot frame and $`c`$. The decoder leaves $`e_2,\ldots,e_M`$ unchanged and maps the reference level to

```math
\sqrt{1-\|c\|^2}\,e_1+\sum_{j>M} c_je_j .
```

This is an isometry for large $`n`$ by clipping. Finally the decoder returns to the original basis. The classical record can be finite. Round $`c`$ to a mesh of size $`N^{-1}`$ and project back to the ball. This changes the decoded vector by $`O(N^{-1})`$. Integrating the encoder's completely positive maps over each bin gives a finite instrument on finite-dimensional systems.

For the loss calculation keep all discarded systems, using the pointer position as a control for the decoding isometry. Tracing out the pointers gives the same output as actually measuring them. Write $`\Phi=U\psi`$ and let $`\Psi`$ be the resulting purified output in the pilot frame. Replacing $`W`$ by $`T`$, the decoder's square root by one, and $`v`$ by its linear expansion costs a total $`o(N^{-1/2})`$ in vector norm, since $`\delta^2=o(N^{-1/2})`$. Hence

```math
\begin{aligned}
&\Psi-v\otimes\Phi\\
 &\quad=\sum_{j=2}^M e_j\otimes(A_j-t_jI)\Phi\\
 &\quad+\sum_{j>M} e_j\otimes(c_j-t_j)\Phi\\
 &\quad+o(N^{-1/2}).
\end{aligned}
```

Here $`c_j`$ acts by multiplication in pointer position coordinates. Infidelity is the squared norm of the projection of $`\Psi`$ onto the orthogonal complement of $`v`$ in the output factor. It is at most $`\|\Psi-v\otimes\Phi\|^2`$. The displayed components are orthogonal in that factor, so their costs add even though they use the same copies.

The coherent directions contribute $`p_j/g_j^2`$ each to the scaled bound. The measured directions together contribute at most the sum of $`a/g_j^2=p_j/g_j^2+1/g_j`$ over those directions, up to $`o(1)`$. All estimates are uniform on good pilot records. Bad records cost at most their probability, and $`N/n\to1`$. This proves the bound, including the endpoints where either group is empty.
