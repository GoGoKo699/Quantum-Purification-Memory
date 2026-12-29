# From quantum channels to a memory bound

Use John Watrous, [*The Theory of Quantum Information*](https://cs.uwaterloo.ca/~watrous/TQI/TQI.pdf), Cambridge University Press, 2018. The author's online text has the section numbers below. The short route uses parts of Chapters 2, 3 and 7.

## Channels and measurements

**Sections 2.2.1–2.2.2 and 2.3.1–2.3.2.** Start with a channel in Kraus form. In the book's notation the adjoint of an operator is a star. The proofs here also use a dagger. Both mean conjugate transpose. If the encoder reports a classical value, retain the label on its Kraus operators. Summing their output traces for one label gives that label's probability. Summing over labels gives total probability one.

For the [memory problem](../science/model.md#three-access-models), draw an encoder, an intermediate register of dimension $`M`$, and a decoder. Fix the last input to a pure vector for the moment. Every composite branch is then a product of maps through that register, so its rank cannot exceed $`M`$. Adding more outcomes permits more products. It never increases the rank of an individual product. The [converse](../science/converse.md#fixed-branches-and-moving-coordinates) explains why a mixed last copy can be treated with fixed kets even while its true eigenbasis rotates.

The [exchange protocol](../science/stream.md) uses the same channel language differently. It couples the memory unitarily to a specimen and traces that specimen out. Try writing its Kraus operators by using the spectral decomposition of the incoming state and any basis on the outgoing specimen. That decomposition helps analyze the channel. Running the unitary needs no knowledge of the true eigenvectors.

## Fidelity convention

**Section 3.2.1, starting from Definition 3.11.** Watrous uses the root fidelity. For a pure projector $`P=vv^\dagger`$ the book's quantity satisfies

```math
F(P,\omega)^2=\langle v,\omega v\rangle .
```

This project's loss is one minus that square. For example, if the probability on the target is 0.81, the root fidelity is 0.9 and the loss is 0.19. Substituting one minus root fidelity would change the leading coefficient. For the [hybrid decoder](../science/hybrid.md#decoding-and-loss) the same probability is obtained by projecting the output factor of a purified vector. The norm squared in the orthogonal complement is exactly the loss.

## Averaging over frames

**Section 7.2.1, especially Proposition 7.20.** Invariance lets a common random rotation turn a worst-case problem into a symmetric calculation. The orientation $`U`$ is unknown to the apparatus. The analysis integrates it over the unitary group. Changing the integration variable by a fixed rotation preserves that average.

The additional step here is to differentiate the resulting identity. For a smooth scalar function of the frame, the integral of a derivative along a rotation is zero. Apply this to a product of a branch weight and an output matrix element. The product rule moves the derivative from the latter to the former with a minus sign. That transfer is the integration by parts used for the [two ordered moments](../science/converse.md#rotation-identities).

## What the project adds

Channel representations, pure-state fidelity and invariant integration supply the language. The pilot, gap-dependent exchange, range-weighted lower bound and matching joint encoder are developed in the [scientific account](../science/README.md). The [literature guide](../references/RELATED_WORK.md) identifies the earlier accuracy benchmarks. For calculations with those quantities, continue to the [tutorial](TUTORIAL.md).

## Why two orders matter

Return to Sections 2.2.1–2.2.3. A memory replacement is a channel, and its mixing probability is independent of the input. Keeping a flag would give the receiver another output. The [noise proof](../science/noisy-memory.md#the-cost-of-one-gap) applies the channel after tracing out any such flag. For a classical outcome, the two derivative orders have equal costs. For an off-diagonal matrix unit, the row and column populations differ. Try evaluating the two costs on the north-pole input, then averaging them with the gap weight. This extra step uses the two-dimensional memory.

In the [construction](../science/noisy-stream.md), apply the same Kraus formalism to a different channel. The two damping operators give survival probability $`L^{-2}`$ but multiply a coherence by $`L^{-1}`$. That distinction is what allows a larger exchange angle.

## Keeping a decision in a qubit

Read Section 3.1.1, Theorem 3.4, alongside the channel construction in Section 2.2. Let the two output qubits have transverse components 0.7 and −0.5. Reporting the sign of an $`X`$ measurement gives conditional successes 0.85 and 0.75. The bias is 0.6, half the difference of the components. This holds even if their longitudinal components disagree.

Now check the [two-plane update](../science/parity.md#the-measured-coordinates). The longitudinal input appears only as an additive term. Average the two longitudinal equations and take the signed difference of the transverse equations. Why do these operations close on two real numbers? In the [disk proof](../science/parity.md#an-invariant-disk), locate the separate equality conditions that choose the two angles. A trace-distance bound for arbitrary measurements would not tell us how to choose them.
