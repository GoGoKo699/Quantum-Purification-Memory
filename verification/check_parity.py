"""Test the two real parity rotations on the original thermal and tilted inputs."""

from math import ceil, sqrt

import numpy as np
from numpy.testing import assert_allclose


X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])


def state(x, h):
    return (np.eye(2) + x * X + h * Z) / 2


def rotation(angle):
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, -s], [s, c]])


def run(specimens, R, b, c):
    """Evolve the two hypotheses separately, memory first. Return every mean."""
    memory = np.stack([state(0, R), state(0, R)])
    path = []
    for odd, even in zip(b, c):
        gate = np.zeros((4, 4))
        gate[np.ix_([1, 2], [1, 2])] = rotation(odd)   # 01, 10
        gate[np.ix_([0, 3], [0, 3])] = rotation(even)  # 00, 11
        joint = np.einsum("pij,pkl->pikjl", memory, specimens).reshape(2, 4, 4)
        out = gate @ joint @ gate.T
        memory = out.reshape(2, 2, 2, 2, 2).trace(axis1=2, axis2=4)
        null, tilt = memory
        path.append([np.trace(X @ (tilt-null))/2, np.trace(Z @ (tilt+null))/2])
    assert_allclose(memory.trace(axis1=1, axis2=2), 1, atol=2e-11, rtol=0)
    return np.array(path)


def check(v, n=6400):
    r, z = 0.999, v / sqrt(n)
    assert z <= 1/25
    theta = np.arctan2(z, 2*r)
    center = rotation(-theta/2)
    specimens = center @ np.stack([state(0, r), state(z, r)]) @ center.T
    q, w = r*np.sin(theta), np.hypot(r, z/2)
    lam = sqrt(1-q*q)
    R = w/lam
    assert_allclose(specimens, [state(-q, w-z*z/(4*w)), state(q, w+z*z/(4*w))],
                    atol=2e-15, rtol=0)

    m = ceil(sqrt(n))
    j = np.arange(n+m+1)
    S = np.sqrt(-np.expm1(j*np.log1p(-q*q)))
    H = lam**j
    target = R*np.column_stack([S, H])
    U = np.arctan2(q*H[:-1], S[:-1])
    D = np.arctan2(q, lam*S[:-1])
    b, c = (U+D)/2, (U-D)/2

    exact = run(specimens, R, b[:n], c[:n])
    assert_allclose(exact, target[1:n+1], atol=2e-11, rtol=0)
    assert_allclose(np.sum(exact**2, axis=1), R**2, atol=4e-11, rtol=0)

    # Start from the same physical state and skip m gate settings, no copies.
    weak = run(specimens, R, b[m:], c[m:])
    initial_error = np.linalg.norm(target[m]-target[0])
    assert np.max(np.linalg.norm(weak-target[m+1:], axis=1)) <= initial_error+2e-11
    assert np.max(np.linalg.norm(weak, axis=1)) <= R+2e-11
    assert np.all(abs(weak[:, 0]) <= exact[:, 0]+2e-11)
    peak = np.max(np.abs([b[m:], c[m:]]))
    assert peak <= np.arcsin(sqrt(1/(m+1)+q*q))

    print(f"v={v:g}, n={n}, disk equality passed, bias {exact[-1, 0]:.9f}, "
          f"shift {m} bias {weak[-1, 0]:.9f}, peak angle {peak:.6f} rad")


if __name__ == "__main__":
    check(3)
    check(0.5)
