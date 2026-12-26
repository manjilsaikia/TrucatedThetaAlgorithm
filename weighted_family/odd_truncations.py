#!/usr/bin/env python3
"""
Section 5 of the paper (k = 2).

(a) For odd N = 2r-1 three factors suffice:
        ( U_{2,r} + T_r q^{y_{r-1}} ) / ((1-q)(1-q^3)(1-q^5))  is in N[[q]] for all r >= 1.
(b) The part sets are minimal: removing any part produces a negative coefficient.
    One explicit negative coefficient is printed for each maximal proper subset.
"""
import json, os
from itertools import combinations
from math import comb
from certificate import Certificate, to_json, part_set


def tail_quotient(k, r, B, N, odd=False):
    """Coefficients up to q^N of (U_{k,r} [+ w_{r-1} q^{y_{r-1}}]) / prod_{b in B}(1-q^b)."""
    T = lambda m: m * (m + 1) // 2
    a, j = [0] * (N + 1), r
    while T(k + 2 * j) <= N:
        w = (-1) ** (j - r) * comb(k + j, k)
        a[T(k + 2 * j)] += w
        if T(k + 2 * j + 1) <= N:
            a[T(k + 2 * j + 1)] -= w
        j += 1
    if odd and T(k + 2 * r - 1) <= N:
        a[T(k + 2 * r - 1)] += comb(k + r - 1, k)
    for b in B:
        for i in range(b, N + 1):
            a[i] += a[i - b]
    return a


def witness(k, B, odd, rmax=6, N=600):
    for r in range(1, rmax + 1):
        for n, c in enumerate(tail_quotient(k, r, B, N, odd)):
            if c < 0:
                return {"N": 2 * r - 1 if odd else 2 * r, "n": n, "coefficient": c}
    return None


if __name__ == "__main__":
    c = Certificate(2, [1, 3, 5], odd=True)
    res = c.run()
    good = res["good"]
    print(f"k=2, odd N, parts {{1,3,5}}: certified={good}, polynomials={res['count']}, monomials={res['monomials']}, "
          f"eps in [{c.emin}, {c.emax}]")
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "certificates")
    os.makedirs(here, exist_ok=True)
    with open(os.path.join(here, "certificate_k2_odd_truncations.json"), "w") as fh:
        json.dump(to_json(c, res), fh)
    print("\nNegative coefficients for maximal proper subsets")
    for k, B, odd in ((1, part_set(1), False), (2, part_set(2), False), (3, part_set(3), False), (2, [1, 3, 5], True)):
        for sub in combinations(B, len(B) - 1):
            print(f"  k={k} {'odd N ' if odd else 'even N'} parts {sub}: {witness(k, sub, odd)}")
