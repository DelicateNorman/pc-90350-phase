"""Numerical consistency tests; no part of the counting proof uses quadrature."""

import mpmath as m


def phase_test(beta, mu, y):
    # J uses normalized masses.  The parabolic periapse is y/2.
    b, M = beta, 1 + mu

    def J(r):
        return r * r * (1 / (r + 1) + mu / (r + b)) / M

    s = J(y / 2)
    L = m.sqrt(s)
    # Direct physical-radius quadrature r = periapse/(1-v^2)
    p = y / 2

    # substitute v=sin(theta)
    def actual(t):
        r = p / m.cos(t) ** 2
        c = (1 - 1 / ((r + 1) * (p + 1)) + mu * (1 - b * b / ((r + b) * (p + b)))) / M
        return 2 * L / m.sqrt(p * c)

    u = m.quad(actual, [0, m.pi / 4, m.pi / 2]) / m.pi
    # Second route: negative-axis phase. Integrate by parts on each
    # nonconstant interval, so no unbounded derivative of arcsin is sampled.
    h0 = (mu * b + b * b) / (mu + b * b)

    # U(h) = N/D, U=1 at the endpoints other than h0.
    def N(h):
        return (mu + b * b) * (h - h0)

    def D(h):
        return 4 * M * h * (1 - h) * (h - b)

    def U(h):
        return N(h) / D(h)

    def T(h):
        return 4 * h**3 * U(h) / ((1 + b) * h - b)

    roots = m.polyroots(
        [-4 * M, 4 * M * (1 + b), -4 * M * b - mu - b * b, mu * b + b * b],
        maxsteps=400,
        extraprec=70,
    )
    roots = [r.real for r in roots if abs(r.imag) < m.eps * 100 and h0 < r.real < 1]
    xs = [h0] + sorted(roots)

    def I(a, c):
        def F(h):
            return L / m.sqrt(s + T(h))

        def angle(h):
            return m.asin(m.sqrt(min(1, max(0, U(h)))))

        val = m.pi * F(c) / 2 - (0 if a == h0 else m.pi * F(a) / 2)

        def part(h):
            return angle(h) * m.diff(F, h)

        return val - m.quad(part, [a, (a + c) / 2, c])

    assert len(xs) in (2, 4)
    v = m.mpf("0.5") + sum(I(a, c) for a, c in zip(xs[::2], xs[1::2])) / m.pi
    assert abs(u - v) < m.sqrt(m.eps) * 100
    return u, abs(u - v), len(xs) // 2


for prec in (32, 55):
    m.mp.dps = prec
    errors = []
    for b, mass in [
        ("0.5", "0.2"),
        ("0.01", "0.15"),
        ("0.0001", "0.01"),
        ("0.025", "25"),
    ]:
        vals = []
        for y in ["0.001", "0.03", "0.2", "2", "30"]:
            u, err, parts = phase_test(*map(m.mpf, (b, mass, y)))
            vals.append(m.nstr(u, 9))
            errors.append(err)
        print(prec, b, mass, parts, vals, flush=True)
    print("max discrepancy", m.nstr(max(errors), 6), flush=True)
