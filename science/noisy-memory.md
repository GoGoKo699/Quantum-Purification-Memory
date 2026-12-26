# How quiet must one memory qubit be?

The memory need only hold a correction to a rough classical estimate. Carrying that correction at a larger amplitude lets damping suppress the damage from a lost qubit. How far can this protect the stream?

## Threshold

Each of $`N`$ arrivals is an independent copy of $`I/4+P/2`$ for the same unknown pure qubit projector $`P`$. Between arrivals only a classical transcript and one qubit may persist. Each gap independently replaces that qubit by $`I/2`$ with probability $`\lambda`$, without a flag. The record is noiseless. Allow arbitrary local instruments, fresh workspace and classical feedback. There is no other coherent link across a gap. Return one qubit on every run immediately after the last arrival. Use the [squared fidelity convention](model.md) and write $`R_N(\lambda)`$ for the infimum of worst-axis mean infidelity.

**Theorem.** For any sequence of storage strengths,

```math
N R_N(\lambda_N)\longrightarrow 1
\quad\Longleftrightarrow\quad
N\lambda_N\longrightarrow 0.
```

The minimization allows tuning the receiver to the noise. A known upper bound with vanishing total exposure suffices. There is [no single untuned sequence](calibration.md) that works for every such noise sequence.

The [amplified stream](noisy-stream.md) proves sufficiency. Spend a vanishing fraction of the copies on the axis estimate. Multiply the learned-frame exchange angle by $`L`$, then attenuate the excited amplitude by $`1/L`$. The desired correction survives to first order. The excitation probability of even a completely lost register is suppressed by $`1/L^2`$. The cost of damping a misaligned state limits how large the gain can be.

At $`\lambda=N^{-3/2}`$ the choices $`m=\lfloor N^{9/10}\rfloor`$ and $`L=N^{1/3}`$ suffice. In the [weak-SWAP restart filter](https://github.com/GoGoKo699/Quantum-Weak-Swap-Purification/blob/main/science/noisy-comparison.md) the leading floor is $`N^{-3/4}/\sqrt 2`$. It comes from a quadratic gain per accepted step competing with a storage loss of order $`\lambda`$. That floor concerns returning the retained filter state with discard on rejection, even when the expected number of copies can be arbitrarily large and finite. The deterministic stream changes the operations and charges exactly $`N`$ copies.

## A finite bound without flags

Write $`k=1-\lambda`$ for the Bloch multiplier of a gap. Define

```math
w(t)=2(1+t)\max\{t-1/2,0\}^2,\qquad
b(t)=\frac{1+2w(t)}{3}.
```

Then

```math
R_N(\lambda)\ge
\frac{1}{4+\sum_{j=0}^{N-1} b(k^j)}.
```

The last input has weight one even if the memory is replaced at every gap. Use $`k^0=1`$. A copy whose remaining storage multiplier falls below half contributes at most one third to this bound. Its classical information can still survive.

If $`N\lambda_N\to c`$ with $`0\lt c\lt\infty`$, a Riemann sum gives

```math
\liminf N R_N(\lambda_N)
\ge \left[\int_0^1 b(e^{-cu})\,du\right]^{-1}\gt 1.
```

For $`c=1`$, the integral of $`w(e^{-u})`$ is $`(\log 2)/2-1/6`$, obtained by integrating up to $`\log 2`$. Thus

```math
\liminf N R_N(1/N)\ge
\frac{3}{\log 2+2/3}\simeq 2.20618433.
```

This is a lower bound. The optimal critical coefficient remains open. For diverging exposure the lower bound tends to three. More generally, any subsequence with $`N\lambda_N\ge c\gt0`$ obeys the strict bound for $`c`$ by monotonicity of $`b`$. At zero noise the finite bound is $`1/(N+4)`$. These facts and the construction prove the equivalence.

## Two orders of a derivative

Randomize a device by rotating all its inputs by the same Haar unitary, recorded classically, and undo that rotation at the output. The new risk $`e`$ is the old Haar average and hence bounded by the original worst risk. Covariance forces output $`(1-e)P+e(I-P)`$. The randomization is also valid with noisy memory.

At the north pole use the target vector proportional to $`(1,z)`$ and differentiate in $`z`$ at zero, treating $`\bar z`$ as independent. For a state $`\sigma`$ and its complex derivative $`X`$, define

```math
S(\sigma,X)=\mathrm{Tr}(X^\dagger\sigma^{-1}X),
\qquad T(\sigma,X)=S(\sigma,X^\dagger).
```

These are two ordered forms of the [right logarithmic derivative information](../references/RELATED_WORK.md#ordered-information). Inverses act on the support. The derivative of one input is $`|1\rangle\langle0|/2`$, so the two scores are $`1`$ and $`1/3`$. For the output, $`S=(1-2e)^2/e`$. Full rank of the input fixes the output support across the family, excluding an exactly pure rotating output.

**Data processing.** Both scores decrease or stay constant under a parameter-independent channel. Indeed, completing the square gives

```math
S=\sup_A\left\{
2\Re\,\mathrm{Tr}(AX)-\mathrm{Tr}(\sigma A^\dagger A)
\right\}.
```

Pull a test back by the adjoint channel. The quadratic penalty can only decrease by the Schwarz inequality for unital completely positive maps, obtained by compressing the product in a Stinespring dilation. The same proof applies to the adjoint derivative.

**Fresh input.** Both scores add on independent products, by expanding the derivative and using zero trace of each tangent.

**Classical records.** Each score is the classical score plus the probability-weighted mean of the conditional scores. For a block $`p\sigma`$, insert derivative $`\dot p\sigma+p X`$. The cross terms vanish, leaving $`|\dot p|^2/p`$ and the conditional term. The classical contribution is the same in both orders.

These arguments allow general transcripts. Take densities of a prefix instrument with respect to the trace measure of its Choi operator. Faithfulness of the prefix input makes the support of each nonzero block independent of orientation almost everywhere. The variational formula integrates over blocks using bounded measurable tests, with truncation of the maximizing test. This proves data processing also for record-dependent channels and record refinement. A rank-one conditional qubit has constant normalized state on its fixed support.

## The cost of one gap

Use $`H_t=w(t)S+(1-w(t))T`$ for $`0\le t\le1`$. The crucial step for one retained qubit is

```math
H_t(\text{after gap})\le H_{kt}(\text{before gap}).
```

The record's classical term is unchanged. Diagonalize a full-rank conditional qubit at the point of differentiation, keeping that basis fixed. Diagonal derivatives contribute equally to both scores and contract under ordinary binary mixing. For an off-diagonal entry of $`X`$ let the eigenvalue of its row be $`(1+v)/2`$ and that of its column $`(1-v)/2`$. The contribution per unit squared modulus is

```math
\frac{2(1+v r(t))}{1-v^2},\qquad
r(t)=1-2w(t).
```

The gap sends $`v`$ to $`kv`$ and the derivative entry to $`k`$ times itself. If $`kt\ge 1/2`$, both weights use the polynomial $`r(t)=3t-4t^3`$. Clearing the positive denominators gives the identity

```math
\begin{aligned}
 &(1+v r(kt))(1-k^2v^2)\\
 &\quad-k^2(1+kv r(t))(1-v^2)\\
 &=(1-k^2)(1-ktv)(1+2ktv)^2\ge0 .
\end{aligned}
```

For $`t\le1/2`$ the assertion is simply contraction of $`T`$. If $`kt\lt1/2\lt t`$, factor the gap into multipliers $`2kt`$ first and $`1/(2t)`$ last. The last step reaches the polynomial endpoint in the backward bound, and the first step uses contraction of $`T`$. The factorization concerns channels and supplies no side information.

Start at $`H_1=S`$ on the output and work backwards. Across each local operation keep $`t`$ fixed. Across a gap multiply it by $`k`$. Each fresh input contributes $`w(t)+(1-w(t))/3=b(t)`$. The initial device has zero score. Thus

```math
(1-2e)^2\le e\sum_{j=0}^{N-1}b(k^j).
```

Dropping the nonnegative $`4e^2`$ after expanding yields the finite bound. The argument used the unflagged channel throughout.

## An independent check using a single cut

One can condition mathematically on the last replacement being after copy $`m`$, with $`m=0`$ if none occurs. The prefix then supplies only a classical record. Its two scores coincide and are at most $`m/3`$ by contraction of the smaller input score. The suffix can add at most $`N-m`$ to the first score, even with joint processing. Twirling each conditional channel bounds its Haar risk below by $`1/(N-2m/3+4)`$. Average these Haar risks before passing to worst case.

At $`\lambda=1/N`$ this gives the weaker leading bound

```math
\exp(-1)+\int_0^1\frac{\exp(u-1)}{1-2u/3}\,du
\simeq 1.50489.
```

This argument also works if the replacements are announced. It cannot capture the full effect of hiding the flags. The [calibration argument](calibration.md) asks a different question about a single device that is nearly optimal when the memory is perfect.
