"""Compare two anomaly integrals with an independent physical-radius computation."""

import mpmath as mp

mp.mp.dps = 35
from mpmath import cos, sin, sqrt, pi, quad, mpf


def test(beta, mu, R, y):
    z = y / R
    e = sqrt(1 - z)
    b = R * (1 + e)
    a = y / (1 + e)

    def phi(r):
        return -1 / (1 + r) - mu / (beta + r)

    L2 = 2 * (phi(b) - phi(a)) / (a ** (-2) - b ** (-2))
    E = phi(a) + L2 / (2 * a * a)
    assert L2 > 0 and E < 0 and abs(E - phi(b) - L2 / (2 * b * b)) < mp.eps * 10**5

    # Integrate in physical areal radius using the nearer turning point
    # for energy subtraction.  Use x=sin^2(t) to remove endpoint poles.
    def speed(t, first):
        r = a + (b - a) * sin(t) ** 2
        c = a if first else b
        w = (
            L2 * (r + c) / (r * c) ** 2
            - 2 / ((1 + r) * (1 + c))
            - 2 * mu / ((beta + r) * (beta + c))
        )
        if first:
            return r, 2 * cos(t) * sqrt((b - a) / w)
        return r, 2 * sin(t) * sqrt((b - a) / (-w))

    def piece(t, first, j):
        r, dt = speed(t, first)
        return dt if j == 0 else sqrt(L2) * dt / r**2

    def obs(j):
        return (
            quad(lambda t: piece(t, True, j), [0, pi / 4])
            + quad(lambda t: piece(t, False, j), [pi / 4, pi / 2])
        ) / pi

    tau, q = obs(0), obs(1)

    def f(t):
        x = 1 + e * cos(t)

        def part(d):
            return (z + 2 * d * x / (x + d)) / (z + 2 * d + d * d)

        return (
            R ** mpf("1.5") * x / sqrt((part(1 / R) + mu * part(beta / R)) / (1 + mu))
        )

    def g(t):
        x = 1 + e * cos(t)
        D = lambda d: y * y + 2 * d * y + d * d * z
        w = mu * D(1) / D(beta)
        return (1 + 2 * (1 / (y + x) + w * beta / (y + beta * x)) / (1 + w)) ** (
            -mpf("0.5")
        )

    T = quad(f, [0, pi / 2, pi]) / pi
    Q = quad(g, [0, pi / 2, pi]) / pi
    err = max(abs(T / (tau * sqrt(1 + mu)) - 1), abs(q - Q))
    assert err < mpf("1e-25")
    assert R ** mpf("1.5") <= T <= 2 * R ** mpf("1.5") + sqrt(R)
    # Deliberately drop the mass normalization in (4)'s input.
    assert abs(T / tau - 1) > mpf("1e-8")
    return T, q, err


errs = []
for pars in [
    ("0.01", "0.15", "2", "1.9999999"),
    ("0.01", "0.15", "2", "0.03"),
    ("0.01", "0.15", "200", "0.03"),
    ("0.01", "0.15", "20000", "0.03"),
    ("0.025", "25", "10", "2"),
    ("0.0001", "0.01", "100", "0.001"),
    ("0.2", "0.000001", "0.01", "0.002"),
    ("0.2", "1000000", "500", "4"),
]:
    T, q, err = test(*map(mpf, pars))
    errs.append(err)
    print(pars, "T =", mp.nstr(T, 10), "q =", mp.nstr(q, 10))
print("max relative period or absolute angle error", mp.nstr(max(errs), 5))
