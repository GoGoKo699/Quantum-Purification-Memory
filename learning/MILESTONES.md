# Thirty milestones for quantum purification memory

The first twelve milestones build the language needed to compare devices. The remaining eighteen explain the two distinct claims, from a single exchange to the sharp converse and the joint encoder. An earlier ID in the last column indicates a prerequisite. The links point to the calculation that uses it.

## Background and preliminaries

Use the [Watrous bridge](WATROUS_BRIDGE.md) to translate the state, channel and measurement conventions.

| ID | Central question | Understanding target | Depends on and leads to |
| --- | --- | --- | --- |
| M01 | What survives noise? | Identify the leading projector and explain the need for a simple largest eigenvalue. | Start with [states](../science/model.md#input-and-loss). |
| M02 | Which phase matters? | Separate a vector's arbitrary global phase from relative phases between components. | M01 → [local coordinates](../science/hybrid.md#local-coordinates) |
| M03 | How is error scored? | Express pure-target infidelity as population in the orthogonal subspace. | M01–M02 → [overlap](WATROUS_BRIDGE.md#fidelity-convention) |
| M04 | What does a discard do? | Trace out one system after a joint unitary and recover a channel on the other. | M03 → [exchange](../science/stream.md#correct-the-state) |
| M05 | What can a measurement store? | Separate its outcome probabilities, conditional quantum states and average output. | M04 → [branches](WATROUS_BRIDGE.md#channels-and-measurements) |
| M06 | What limits a branch? | Factor an encoder through a memory and bound each fixed-input branch rank. | M05 → [prefix](../science/converse.md#fixed-branches-and-moving-coordinates) |
| M07 | Why can the last sample matter? | Give a decoder with a classical record that returns an unmeasured quantum input. | M04–M06 → [three models](../science/model.md#three-access-models) |
| M08 | Why average over frames? | Relate a worst-case bound to a Haar average and explain how a random common rotation acts. | M03, M07 → [symmetry](WATROUS_BRIDGE.md#averaging-over-frames) |
| M09 | Which fluctuations add? | Compute the variance of a centered sum on independent copies and identify the vanishing cross terms. | M04 → [moment estimates](../science/converse.md#rotation-identities) |
| M10 | Why does operator order matter? | Multiply a matrix unit by its adjoint in both orders and identify the two populations. | M09 → [two prices](TUTORIAL.md#two-prices-for-one-direction) |
| M11 | What makes a direction hard to find? | Obtain the inverse-gap response from the lower block of the eigenvalue equation. | M01–M02, M09 → [pilot](../science/stream.md#find-the-frame) |
| M12 | How should two receivers be compared? | State the same input, loss and limit for each receiver while counting the different resources. | M03, M06–M11 → [theorems](../science/model.md#results) |

## Narrative and innovation

| ID | Central question | Understanding target | Depends on and leads to |
| --- | --- | --- | --- |
| M13 | How rough can the pilot be? | Explain why a vanishing fraction of the sample can make fourth-order loss negligible. | M11–M12 → [pilot budget](../science/stream.md#find-the-frame) |
| M14 | What if lower levels tie? | Use sorted eigenvalues and an operator error bound without choosing a unique lower basis. | M13 → [local chart](../science/hybrid.md#local-coordinates) |
| M15 | Which two states exchange? | Follow one excitation through a two-level rotation. Derive the [second parity plane](../science/parity.md#the-measured-coordinates) for a binary test. | M04, M11 → [rotation](../science/stream.md#correct-the-state) |
| M16 | Why use different angles? | Diagnose the first-order bias of a common angle when two spectral gaps differ. | M15 → [qutrit](TUTORIAL.md#why-the-angles-differ) |
| M17 | What does the average interaction do? | Take the first partial-trace derivative and identify the desired tangent vector. | M14–M16 → [drift](../science/stream.md#the-noise-calculation) |
| M18 | Which error terms accumulate? | Telescope the exact and ideal channels and retain the diagonal second-order transfer. | M09, M17 → [noise](../science/stream.md#the-noise-calculation) |
| M19 | What is the cost of the stream? | Count pilots and gates. Contrast the [weak decision schedule](../science/parity.md#uniformly-weak-interactions) with purification. Explain how [amplification and damping](../science/noisy-stream.md) change the storage error without changing the leading coefficient. | M13–M18 → [resource count](../science/stream.md#circuit-and-resource-accounting) |
| M20 | What must equality preserve? | Interpret a derivative of the output as a weighted inner product of branch vectors. | M08, M10, M19 → [square residual](../science/projection.md#a-tangent-vector-the-memory-cannot-keep) |
| M21 | Can the last copy fill in the missing level? | Project the prefix outside the stored subspace and locate the term that disappears. | M06–M07, M20 → [projection](../science/projection.md#remove-the-final-specimen) |
| M22 | Why is the projected norm positive on average? | Use a centered commutator and control branch-dependent fluctuations. Apply it to both columns in the [calibration proof](../science/calibration.md). | M09–M10, M21 → [strict loss](../science/projection.md#sum-over-the-branches) |
| M23 | How can rank be tracked while the input rotates? | Replace the last specimen by a smooth mixture over fixed kets without revealing its label. | M07–M08, M22 → [mixture](../science/converse.md#fixed-branches-and-moving-coordinates) |
| M24 | What fixes the signal in each direction? | Integrate a first derivative over frames while controlling the error from a moving weight. | M20, M23 → [first identity](../science/converse.md#rotation-identities) |
| M25 | What fixes the two noise prices? | Split a second derivative into distinct-site and same-site terms. Identify the surviving diagonal mean. | M09–M10, M24 → [second moments](../science/converse.md#rotation-identities) |
| M26 | Where can operator order be reversed? | Explain the column parallelism in an omitted direction and the need to conjugate its weight. | M06, M25 → [two squares](../science/converse.md#two-square-completions) |
| M27 | Which directions should be kept? | Allocate a bounded diagonal weight with fixed sum to obtain the inverse-gap penalty. | M22, M26 → [allocation](../science/model.md#three-levels) |
| M28 | Can the measured components share copies? | Account for pointer noise and the backaction of the first reading on the second. | M10, M27 → [pointer calculation](../science/hybrid.md#measuring-the-directions-beyond-the-cutoff) |
| M29 | How is a physical message formed? | Normalize the coherent loading map, clip the measured components and add errors in orthogonal directions. | M14, M28 → [decoder](../science/hybrid.md#decoding-and-loss) |
| M30 | Which tradeoff has been settled? | Separate a joint encoder from a stream. Use the [gap bound](../science/noisy-memory.md) to explain the one-qubit noise threshold and identify the open critical coefficient. | M19, M22, M27–M29 → [synthesis](../science/README.md#what-remains-different-in-a-stream) |
