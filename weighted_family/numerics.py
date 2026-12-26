#!/usr/bin/env python3
"""
Tests in exact integer arithmetic.

1. Theorem 1.4 for 0 <= k <= KMAX and N <= 2*RMAX, n <= NMAX.  Only even N = 2r needs
   to be tested: the odd case N = 2r-1 follows from it.
2. Nonnegativity of U_{k,r}(q) / prod_{b in B_k}(1-q^b) for 15 <= k <= KMAX, r <= RMAX, n <= NMAX
   (Section 9).  Theorem 1.7(a) covers k <= 40; for 41 <= k <= KMAX this is a numerical test only.
The program also prints a table of the upper and lower bounds for a(n) (k = 2).

Usage:   python3 numerics.py [KMAX RMAX NMAX]        (default 60 40 10000)
"""
import sys, time
from math import comb
from flint import fmpz_poly
from certificate import part_set

T = lambda m: m * (m + 1) // 2


def pod_series(N):
    """1/prod_{m odd or 4|m}(1-q^m) up to q^N: partitions with distinct odd parts."""
    a = [1] + [0] * N
    for m in range(1, N + 1):
        if m % 2 or m % 4 == 0:
            for i in range(m, N + 1):
                a[i] += a[i - m]
    return a


def theta_terms(k, first, N):
    """terms i >= first of Theta_k: (exponent, coefficient)."""
    i = first
    while T(k + i) <= N:
        yield T(k + i), (-1) ** ((i + 1) // 2) * comb(k + i // 2, k)
        i += 1


def poly(terms, N):
    a = [0] * (N + 1)
    for e, c in terms:
        a[e] += c
    return fmpz_poly(a)


if __name__ == "__main__":
    KMAX, RMAX, NMAX = (int(x) for x in sys.argv[1:4]) if len(sys.argv) > 3 else (60, 40, 10000)
    P = pod_series(max(NMAX, 1000))
    print("Table: [q^n]F_{2,N} for N=1..8, and a(n) = a_2(n)")
    for n in (10, 20, 40, 60, 80, 100):
        t = list(theta_terms(2, 0, n))
        row = [sum(c * P[n - e] for e, c in t[:N]) for N in range(1, 9)]
        print(f"  n={n:>3}: {row}   a(n)={sum(c * P[n - e] for e, c in t)}")
    t0, PP, tested = time.time(), fmpz_poly(P[:NMAX + 1]), 0
    for k in range(KMAX + 1):
        for r in range(1, RMAX + 1):
            U = poly(((e, (-1) ** r * c) for e, c in theta_terms(k, 2 * r, NMAX)), NMAX)
            c = (PP * U).coeffs()[:NMAX + 1]
            assert all(x >= 0 for x in c), ("counterexample", k, 2 * r, next(n for n, x in enumerate(c) if x < 0))
            tested += 1
    print(f"Theorem 1.4: confirmed for 0<=k<={KMAX}, 1<=N<={2*RMAX}, n<={NMAX} "
          f"({tested} series, {time.time()-t0:.0f} s)")
    t0, tested = time.time(), 0
    for k in range(15, KMAX + 1):
        p = [1] + [0] * NMAX
        for b in part_set(k):
            for i in range(b, NMAX + 1):
                p[i] += p[i - b]
        p = fmpz_poly(p)
        for r in range(1, RMAX + 1):
            U = poly(((e, (-1) ** r * c) for e, c in theta_terms(k, 2 * r, NMAX)), NMAX)
            c = (p * U).coeffs()[:NMAX + 1]
            assert all(x >= 0 for x in c), ("negative coefficient", k, r)
            tested += 1
    print(f"Finite products B_k: all coefficients nonnegative for 15<=k<={KMAX}, 1<=r<={RMAX}, n<={NMAX} "
          f"({tested} series, {time.time()-t0:.0f} s)")
