#!/usr/bin/env python3
"""
Check of Theorem 1.4 and Proposition 2.3 on initial coefficients, in exact integer arithmetic.

The series A_k(q) are computed from their definition (1.1).  The script then compares, up to q^NMAX,
  * A_k with P * Theta_k                                                  (Theorem 1.2),
  * P * sum_i (-1)^i q^{T_{h+i}} with sum_t binom(h+2t,t) A_{h+2t}        (Theorem 2.2),
  * P * U_{k,r} with binom(k+r,k) sum_{m>=r} (r/m) binom(k+2m,m-r) A_{k+2m}   (Proposition 2.3),
and checks the sign, the vanishing range and the first nonzero coefficient in Theorem 1.4.
This is only a test; the proofs are in the paper.

Usage:   python3 error_formula.py
"""
from math import comb

NMAX, KMAX, RMAX = 400, 11, 7
T = lambda m: m * (m + 1) // 2
TOP = next(j for j in range(NMAX) if T(j) > NMAX)          # A_j = O(q^{NMAX+1}) for j >= TOP

P = [1] + [0] * NMAX
for m in range(1, NMAX + 1):
    if m % 2 or m % 4 == 0:
        for i in range(m, NMAX + 1):
            P[i] += P[i - m]


def times_P(terms):
    out = [0] * (NMAX + 1)
    for e, c in terms:
        for i in range(NMAX + 1 - e):
            out[i + e] += c * P[i]
    return out


def theta(k, first=0, last=None):
    i = first
    while T(k + i) <= NMAX and (last is None or i < last):
        yield T(k + i), (-1) ** ((i + 1) // 2) * comb(k + i // 2, k)
        i += 1


def combine(pairs):
    out = [0] * (NMAX + 1)
    for c, a in pairs:
        out = [x + c * y for x, y in zip(out, a)]
    return out


# A_k from the definition: multiply by (1 + z q^m/(1+q^{2m})) for m = 1,2,...
A = [[0] * (NMAX + 1) for _ in range(TOP)]
A[0][0] = 1
for m in range(1, NMAX + 1):
    factor = [((2 * t + 1) * m, (-1) ** t) for t in range(NMAX // m + 1) if (2 * t + 1) * m <= NMAX]
    for k in range(TOP - 1, 0, -1):
        for e, c in factor:
            for i in range(NMAX + 1 - e):
                if A[k - 1][i]:
                    A[k][i + e] += c * A[k - 1][i]

for k in range(TOP):
    assert A[k] == times_P(theta(k))
    assert min(A[k]) >= 0 and not any(A[k][:T(k)])
    assert k < 2 or min(A[k][T(k):]) > 0
print(f"Theorem 1.2 and Theorem 2.4: ok for 0<=k<={TOP-1}, n<={NMAX}")

for h in range(TOP):
    left = times_P([(T(h + i), (-1) ** i) for i in range(TOP - h)])
    assert left == combine((comb(h + 2 * t, t), A[h + 2 * t]) for t in range((TOP - 1 - h) // 2 + 1))
print(f"Theorem 2.2: ok for 0<=h<={TOP-1}")

for k in range(KMAX + 1):
    for r in range(1, RMAX + 1):
        U = [(e, (-1) ** r * c) for e, c in theta(k, 2 * r)]
        mult = []
        for m in range(r, (TOP - 1 - k) // 2 + 1):
            num = comb(k + r, k) * r * comb(k + 2 * m, m - r)
            assert num > 0 and num % m == 0
            mult.append((num // m, A[k + 2 * m]))
        assert times_P(U) == combine(mult)
    for N in range(1, 2 * RMAX + 1):
        s, F = (-1) ** ((N - 1) // 2), times_P(theta(k, 0, N))
        err, t = [s * (x - y) for x, y in zip(F, A[k])], T(k + N)
        assert not any(err[:t]) and all(x > 0 for x in err[t:])
        assert t > NMAX or err[t] == comb(k + N // 2, k)
print(f"Proposition 2.3: ok for 0<=k<={KMAX}, 1<=r<={RMAX}")
print(f"Theorem 1.4: ok for 0<=k<={KMAX}, 1<=N<={2*RMAX}")
