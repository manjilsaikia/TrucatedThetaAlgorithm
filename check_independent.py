#!/usr/bin/env python3
"""
Independent check of certificate.py, using only Python's Fraction and int.

It does not use the antidifference G, the four-case formulas or python-flint
polynomials.  For many (k, r, M, v) it recomputes from first principles

    true  = coefficient of q^n in U_{k,r}/prod(1-q^b)            (power series),
    bound = sum_j (-1)^(j-r) w_j (Q(n-x_j)-Q(n-y_j)) - E sum_j w_j  +- last term
                                                                 (termwise sum),
and verifies
    (1) p_B(n) = Q_B(n) + eps_B(n) with eps_B(n) in the claimed range, and the
        range attained (full period, k <= 3);
    (2) true >= bound and true >= 0;
    (3) bound = sum_i beta_i binom(d,i) x^i (1-x)^(d-i), x = v/L, where beta_i is
        read from the JSON certificate files.
"""
import json, os
from fractions import Fraction as Fr
from math import comb, prod
from odd_truncations import tail_quotient

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "certificates")
T = lambda m: m * (m + 1) // 2


def load(name):
    with open(os.path.join(HERE, name)) as fh:
        d = json.load(fh)
    Q = [Fr(c) for c in d["Q_B (constant term first)"]]
    return d, Q, Fr(d["eps_min"]), Fr(d["eps_max"])


def ev(Q, x):
    v = Fr(0)
    for c in reversed(Q):
        v = v * x + c
    return v


def beta(row, r, s):
    rho, sig = r - 1, s - 2
    return Fr(sum(int(c) * rho ** a * sig ** b for a, b, c in row["terms"]), int(row["den"]))


def check(name, rmax=4, smax=8):
    d, Q, lo, hi = load(name)
    k, B, odd, E = d["k"], d["parts"], d["odd_truncation"], hi - lo
    if prod(B) <= 5000:                                       # check (1)
        per = prod(B)
        p = [1] + [0] * (2 * per)
        for b in B:
            for i in range(b, len(p)):
                p[i] += p[i - b]
        e = [p[n] - ev(Q, n) for n in range(2 * per)]
        assert min(e) == lo and max(e) == hi and e[:per] == e[per:]
    x, y, w = (lambda j: T(k + 2 * j)), (lambda j: T(k + 2 * j + 1)), (lambda j: comb(k + j, k))
    count = 0
    for r in range(1, rmax + 1):
        Mmax = r + smax + 1
        true = tail_quotient(k, r, B, x(Mmax + 1) - 1, odd)
        assert min(true) >= 0
        for M in range(r, Mmax + 1):
            even = (M - r) % 2 == 0
            s = M - r if even else M - r - 1
            for n in range(x(M), x(M + 1)):
                first = n < y(M)
                M0 = M if first else M + 1
                v, L = (n - x(M), y(M) - 1 - x(M)) if first else (n - y(M), x(M + 1) - 1 - y(M))
                bound = sum((-1) ** (j - r) * w(j) * (ev(Q, n - x(j)) - ev(Q, n - y(j))) - E * w(j)
                            for j in range(r, M0))
                if odd:
                    bound += w(r - 1) * (ev(Q, n - y(r - 1)) + lo)
                if first:
                    bound += w(M) * (ev(Q, v) + lo) if even else -w(M) * (ev(Q, v) + hi)
                assert true[n] >= bound                       # check (2)
                case = ("I" if even else "II") if first else ("III" if even else "IV")
                rows = d["cases"][case]
                deg, X = len(rows) - 1, Fr(v, L)
                val = sum(beta(rows[i], r, s) * comb(deg, i) * X ** i * (1 - X) ** (deg - i) for i in range(deg + 1))
                assert val == bound                           # check (3)
                if s >= 2 or not even:
                    assert bound >= 0
                count += 1
    print(f"{name}: k={k}, parts={B}: {count} values of n checked, all assertions hold", flush=True)


if __name__ == "__main__":
    for f in sorted(os.listdir(HERE)):
        if f.endswith(".json"):
            check(f)
