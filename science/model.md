# What has to survive between copies?

A source emits identical noisy specimens. A receiver must return one physical system pointing in the direction of their leading eigenvector. If it can keep the last specimen, why does it also need a memory as large as the output?

Even a classical record gives inverse sample scaling by tomography. What distinguishes devices is the **coefficient** of that error.

## Input and loss

Fix a dimension $`d\ge 2`$ and known probabilities

```math
a=p_1\gt p_2\ge \cdots\ge p_d\gt0,
\qquad \sum_j p_j=1 .
```

Write $`D=\mathrm{diag}(p)`$ and $`g_j=a-p_j`$ for $`j\ge2`$. The input consists of $`n`$ independent copies of $`\rho_U=UDU^\dagger`$ for a single unknown unitary $`U`$. Write $`u_j=Ue_j`$ in terms of the standard basis vectors. The target is the projector onto $`u_1`$. Lower eigenvalues may repeat.

A deterministic channel returns one system of dimension $`d`$. Its output $`\omega_U`$ includes the average over every outcome. The loss is

```math
r(U)=1-\langle u_1,\omega_U u_1\rangle .
```

Minimize worst-case loss over the allowed channels. There is no success flag or renewal of the copy budget. The overlap is squared fidelity to a pure target. This task is also called single-output quantum purity amplification. Preparing a purification on a larger Hilbert space is a different task.

## Three access models

- **Collective.** A channel has all copies at once.
- **Stream.** A receiver uses the current specimen, fresh workspace and an unlimited classical record. Between any two arrivals all coherent information must fit in $`M`$ levels. The output may use the last specimen. Write $`R_n^{\mathrm{stream}}(M)`$ for the minimax loss.
- **One cut.** An encoder jointly processes the first $`n-1`$ copies. It sends a classical record and an $`M`$-level system to a decoder with the last copy. Write $`R_n^{\mathrm{cut}}(M)`$ for the minimax loss. Every stream induces such an encoder.

Only the transmitted system can connect the two sides coherently. Shared entanglement across a cut, deferred quantum outputs and quantum side channels would change the dimension being priced. Local operations and classical feedforward are unrestricted. Every preliminary measurement consumes part of the budget.

## Results

Define the collective coefficient and the penalty for one constrained cut by

```math
C=\sum_{j=2}^d\frac{p_j}{g_j^2},
\qquad L_M=\sum_{j=M+1}^d\frac{1}{g_j}.
```

Take $`1\le M\le d`$ and hold the dimension and spectrum fixed as the sample size grows. Empty sums vanish.

**Theorem 1.** With one constrained cut,

```math
\lim_{n\to\infty} nR_n^{\mathrm{cut}}(M)=C+L_M .
```

**Theorem 2.** For a stream,

```math
\liminf_{n\to\infty} n R_n^{\mathrm{stream}}(M)
\ge C+L_M ,
```

```math
\lim_{n\to\infty} nR_n^{\mathrm{stream}}(d)=C .
```

Consequently the minimum persistent dimension for full leading efficiency is exactly $`d`$. Binary hardware needs $`\lceil\log_2 d\rceil`$ memory qubits, separate from the incoming system. A larger memory can ignore its extra levels. The collective coefficient itself is [known](../references/RELATED_WORK.md). The converse also recovers it by allowing unrestricted prefix storage and taking the coherent part of the proof alone.

## Three levels

For populations 0.6, 0.3 and 0.1, the gaps are 0.3 and 0.5. Keeping coherence with the closer level saves more. The right column gives a lower bound for every stream and an exact coefficient for one cut.

| Memory levels | Added cost | Total coefficient |
| ---: | ---: | ---: |
| 1 | $`16/3`$ | $`136/15`$ |
| 2 | $`2`$ | $`86/15`$ |
| 3 | $`0`$ | $`56/15`$ |

A classical record alone at the cut pays the price $`a/g_j^2`$ in every direction. Replacing that price by $`p_j/g_j^2`$ saves $`1/g_j`$. For a flat lower spectrum, each additional level saves the same amount.

## Proof routes and limits

The [weak exchanges](stream.md) attain the collective coefficient. A [projection argument](projection.md) already forces strict loss with less memory. The [sharp converse](converse.md) resolves the cost of each missing direction. The [joint encoder](hybrid.md) matches that price using extra workspace before the final cut.

The exact coefficient under repeated smaller cuts remains open in general. The [unflagged storage theorem](noisy-memory.md) treats a separate noisy qubit stream. Neither noiseless theorem addresses a vanishing top gap, rank-deficient inputs, growth of the dimension with sample count, storage noise or exact finite-sample optimality.
