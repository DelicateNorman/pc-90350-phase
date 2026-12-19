"""Symbolic checks of identities used in the analytic proof."""

import sympy as s


def check(f):
    assert s.factor(s.together(f)) == 0


b, m, y, z, x, a, u, v, h, r, q = s.symbols("b m y z x a u v h r q", positive=True)
# derivatives of K and the hyperbolic form of the sharp envelope
D = lambda d: y * y + 2 * d * y + z * d * d
U = lambda d: d / (y + d * x)
tot = m * D(1) / D(b)
K = (U(1) + tot * U(b)) / (1 + tot)
c = (y + x) / (y + b * x)
h1 = -2 * y * (y + 1) / D(1)
hb = -2 * y * (y + b) / D(b)
check(
    (1 + tot) ** 2 * s.diff(K, y) / tot
    + (1 + 1 / tot) / (y + x) ** 2
    + (1 + tot) * b / (y + b * x) ** 2
    - (1 - b) * (h1 - hb) / ((y + x) * (y + b * x))
)
p = lambda R: (R + 1) / (R + b)
W = lambda t: b * t + 1 / t
check(1 + b - W(p(r)) - (1 - b) ** 2 * r / ((r + 1) * (r + b)))
check((1 + 1 / tot) / c + (1 + tot) * b * c - W(c) - W(tot * c))
check(
    (D(1) / D(b)).subs({y: 2 * a * r / (a + r), z: 4 * a * r / (a + r) ** 2})
    - p(a) * p(r)
)
print("logarithmic derivative and four terms of the envelope: exact")

# Boundary of the inverse branch, h from the weighted mean.
A = (m / (1 - h) - b**2 / (h - b)) / (2 * (1 + m))
D1 = 1 + 2 * A * (h - 1)
Db = b * b + 2 * A * (h - b)
check(1 / D1 + m * b * b / Db - (1 + m))
check(1 / D1 + m * b / Db - h * (1 / D1 + m / Db))
check((1 / D1 + m / Db) * ((1 + b) * h - b) - (1 + m))
check(s.diff(A, h) - (m / (1 - h) ** 2 + b * b / (h - b) ** 2) / (2 * (1 + m)))
Z = A / (2 * h)
B = b * b * (2 * h - b) * (1 - h) ** 2 / ((1 - 2 * h) * (h - b) ** 2)
check(4 * (1 + m) * h * h * s.diff(Z, h) - (1 - 2 * h) * (B - m) / (1 - h) ** 2)
check(
    s.diff(B, h)
    - 2
    * b
    * b
    * h
    * (1 - b)
    * (1 - h)
    * (3 * h - 1 - b)
    / ((h - b) ** 3 * (1 - 2 * h) ** 2)
)
check(B.subs(h, (1 + b) / 3) - b * b * ((2 - b) / (1 - 2 * b)) ** 3)
print("boundary parameter, phase slope, threshold and minimum: exact")

# Reciprocal anomaly and the order-two and order-three mixed Wronskians.
for d in (1, b):
    check(
        (2 / x) * (y + 2 * d) / (y + d * x)
        - 1
        - (2 - x) / x * (1 + 2 * d / (y + d * x))
    )
t = s.Symbol("t", positive=True)
f = (t + u) ** (-s.Rational(3, 2))
g = (t + v) ** (-s.Rational(3, 2))


def wr(L):
    return s.Matrix([[s.diff(F, t, i) for F in L] for i in range(len(L))]).det(
        method="domain-ge"
    )


for L in ([f, s.diff(f, u)], [f, s.diff(f, u), s.diff(f, u, 2)], [f, s.diff(f, u), g]):
    print("confluent determinant", s.factor(wr(L)))
