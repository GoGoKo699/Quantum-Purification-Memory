"""Finite linear-algebra checks of the branch projection in the memory bound."""

import numpy as np
from numpy.testing import assert_allclose


def collective(local, count):
    """Sum one-site copies of a matrix in the tensor product."""
    d = len(local)
    return sum(np.kron(np.kron(np.eye(d**k), local), np.eye(d**(count-1-k)))
               for k in range(count))


def check_projection(memory):
    p = np.array([0.55, 0.25, 0.15, 0.05])
    d, count = len(p), 3
    gaps = p[0] - p[1:]
    weights = np.sqrt(p[1:] / p[0]) / gaps
    basis = np.eye(d)
    rng = np.random.default_rng(412 + memory)
    shape = (d**count, memory)
    columns = rng.normal(size=shape) + 1j * rng.normal(size=shape)
    columns[0, 0] += 25  # give the first vector a positive commutator expectation
    subspace = np.linalg.qr(columns)[0]
    x = subspace[:, 0]
    raised = np.column_stack([
        weights[j-1] * (collective(np.outer(basis[j], basis[0]), count) @ x)
        for j in range(1, d)])
    residual = raised - subspace @ (subspace.conj().T @ raised)

    # Remove all stored directions perpendicular to x by taking a right kernel.
    constraints = subspace[:, 1:].conj().T @ raised
    kernel = np.linalg.svd(constraints, full_matrices=True)[2].conj().T[:, memory-1:]
    assert kernel.shape == (d-1, d-memory)
    assert_allclose(constraints @ kernel, 0, atol=1e-13)
    assert_allclose(kernel.conj().T @ kernel, np.eye(d-memory), atol=1e-13)
    projected = np.linalg.norm(residual @ kernel)**2
    assert np.linalg.norm(residual)**2 >= projected - 1e-12

    # Compare the projected norm with centered forward and reverse norms.
    reverse = commutator = 0.0
    for v in kernel.T:
        w = np.r_[0, weights * v]
        op = collective(np.outer(w, basis[0]), count)
        backward = op.conj().T @ x
        reverse += np.linalg.norm(backward - x * np.vdot(x, backward))**2
        local = np.vdot(w, w) * np.outer(basis[0], basis[0]) - np.outer(w, w.conj())
        commutator += np.vdot(x, collective(local, count) @ x).real
    assert_allclose(projected, commutator + reverse, atol=2e-12, rtol=0)
    assert commutator > 0 and reverse > 0

    # The separate diagonal comparison uses the product-state mean.
    spectrum = weights**2 * gaps
    trace = np.sum(spectrum[:, None] * abs(kernel)**2)
    assert trace >= np.sort(spectrum)[:d-memory].sum() - 1e-13
    print(f"M={memory}, projected {projected:.7f}, "
          f"commutator {commutator:.7f}, reverse {reverse:.7f}")


if __name__ == "__main__":
    for levels in (1, 2, 3):
        check_projection(levels)
