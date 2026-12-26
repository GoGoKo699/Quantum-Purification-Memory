"""Check the complex square completion and the three-level cost table."""
from fractions import Fraction as F

import numpy as np
from numpy.testing import assert_allclose


def check_reverse_norm():
    # The chosen complex span is orthogonal to its conjugate.
    e = np.eye(3, dtype=complex)
    x = (e[0] + e[1] + 1j * e[2]) / np.sqrt(3)
    v = np.array([1, 1j]) / np.sqrt(2)
    weight = np.outer(v, v.conj())
    generators = [np.outer(e[j], e[0]) for j in (1, 2)]
    forward = np.column_stack([op @ x for op in generators])
    reverse = np.column_stack([op.conj().T @ x for op in generators])
    z = np.outer(x, v.conj()) * np.vdot(x, forward @ v)
    assert_allclose(z @ weight, z, atol=1e-14)
    cost = np.linalg.norm(z @ v)**2
    signal = np.vdot(z @ v, forward @ v).real
    norm = np.trace(reverse.conj().T @ reverse @ weight.conj()).real
    slack = cost - 2 * signal + norm
    assert_allclose(slack, 4/9, rtol=0, atol=1e-13)
    print(f"Complex square slack {slack:.9f}")


def check_costs():
    a, p2, p3 = F(3, 5), F(3, 10), F(1, 10)
    for levels, expected in enumerate([F(136, 15), F(86, 15), F(56, 15)], 1):
        cost = sum((p if j <= levels else a) / (a - p)**2
                   for j, p in enumerate([p2, p3], 2))
        assert cost == expected
        print(f"M={levels}, single-cut coefficient {cost}")


if __name__ == "__main__":
    check_reverse_norm()
    check_costs()
