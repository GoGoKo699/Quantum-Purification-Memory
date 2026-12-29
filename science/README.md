# How the two memory results fit together

A preliminary measurement gives a good enough axis to turn an eigenvector problem into the task of correcting several small complex amplitudes. A weak exchange corrects each amplitude while introducing noise proportional to the population of its lower level. Reading both parts of an amplitude into a classical record costs more. The proofs explain why an adaptive choice of directions cannot erase that difference.

| Question | Route | Decisive step |
| --- | --- | --- |
| Which error is minimized? | [Model and results](model.md) | The final specimen is separate from the coherent memory. |
| Can one register match joint processing? | [Stream](stream.md) | The coherent shift is first order in the angle, the noise is second order. |
| Why must a smaller register lose? | [Projection](projection.md) | The final specimen drops out after a prefix projection. |
| What does one missing direction cost? | [Converse](converse.md) | Reversing an ordered moment outside the branch range changes the noise price. |
| Can every saved level be used efficiently? | [Joint encoder](hybrid.md) | Measure and keep complementary directions on the same copies. |

The stream and the converse prove the minimum dimension. The converse and the joint encoder prove the full tradeoff at one cut. The projection argument is an independent, shorter route to strict necessity.

## What if the memory is noisy?

For one qubit with populations 3/4 and 1/4, start with the [replacement threshold](noisy-memory.md). It bounds both orders of a derivative across every gap. The [construction](noisy-stream.md) amplifies the learned correction and attenuates it at release. The [calibration proof](calibration.md) uses a two-column commutator estimate to show why a single untuned controller cannot cover every vanishing total exposure.

## What changes for a binary decision?

The [two parity rotations](parity.md) use the same memory and specimen access as the qubit stream. A known pair replaces the unknown axis. A final bit replaces the output state. The exact recursion shows how to accumulate the signal while retaining enough polarization to accept the next specimen.

## What remains different in a stream

A receiver with all prefix copies can couple a common pointer to their joint fluctuations and still load a coherent output. Implementing the same operation online would require carrying the pointer or a substitute across the intervening cuts. The one-cut theorem gives no such permission to a stream. Whether an alternative streaming procedure recovers that price below the threshold is a separate question.

For the two previously known endpoints, see [purification and estimation](../references/RELATED_WORK.md). For concrete calculations, start with the [three-level example](model.md#three-levels) or the [verification guide](../verification/README.md).
