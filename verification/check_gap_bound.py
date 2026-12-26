"""Check the information bound for one unflagged qubit and N-1 gaps."""
from fractions import Fraction as Q
from itertools import product
from math import log

import numpy as np
from scipy.integrate import quad


def weight(t):
    return 2 * (1 + t) * max(0, t - Q(1, 2))**2


def ordered(state, tangent, t):
    inv = np.linalg.inv(state)
    adj = tangent.conj().T
    w = float(weight(t))
    return np.trace(inv @ (w * tangent @ adj + (1-w) * adj @ tangent)).real


def check_gap():
    # After clearing denominators, the polynomial degrees in k,t,v are
    # at most 5,3,3. A larger rational grid tests the identity exactly.
    def r(t):
        return 3*t - 4*t**3
    grid = [Q(i, 10) for i in range(5, 11)]
    for k, t, v in product(grid, grid, [Q(j, 5) for j in range(-4, 5)]):
        lhs = (1 + v*r(k*t))*(1 - k*k*v*v)
        lhs -= k*k*(1 + k*v*r(t))*(1 - v*v)
        assert lhs == (1-k*k)*(1-k*t*v)*(1+2*k*t*v)**2
    # Test both intervals and crossings on complex, non-diagonal matrices.
    rng = np.random.default_rng(719)
    eye = np.eye(2)
    for _ in range(300):
        t, k = rng.random(2)
        a, x = rng.normal(size=(2, 2, 2)) + 1j*rng.normal(size=(2, 2, 2))
        rho = a @ a.conj().T + eye/100
        rho /= rho.trace()
        x -= x.trace()*eye/2
        after = ordered(k*rho+(1-k)*eye/2, k*x, t)
        assert after <= ordered(rho, x, k*t) + 1e-11
    rho = np.diag([5/6, 1/6])
    x = np.array([[0, 0], [1, 0]])
    assert abs(ordered(rho, x, .75) - 2.25) < 1e-14
    assert abs(ordered(.75*rho+eye/8, .75*x, 1) - 2.25) < 1e-14
    print("Cubic identity, 300 complex transitions and equality at 2.25 passed")


def check_bounds():
    n = 100000
    # Include the last input at zero remaining gaps.
    powers = (1-1/n)**np.arange(n)
    scores = (1 + 4*(1+powers)*np.maximum(powers-.5, 0)**2)/3
    finite = n/(4 + scores.sum())
    answer = 3/(log(2)+2/3)
    assert abs(finite - answer) < .0003
    integral = quad(lambda x: float(weight(np.exp(-x))), 0, 1,
                    points=[log(2)])[0]
    assert abs(3/(1+2*integral) - answer) < 1e-12
    cut = np.exp(-1) + quad(lambda x: np.exp(x-1)/(1-2*x/3), 0, 1)[0]
    assert 1 < cut < answer
    print(f"Scaled bound at {n}: {finite:.8f}, limit {answer:.8f}, cut {cut:.8f}")


if __name__ == "__main__":
    check_gap()
    check_bounds()
