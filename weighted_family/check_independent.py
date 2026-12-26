#!/usr/bin/env python3
"""
Independent check of certificate.py, using only Python's Fraction and int.

It does not use the antidifference G, the four-case formulas or python-flint
polynomials.  For many (k, r, M, v) it recomputes from first principles

    true  = coefficient of q^n in U_{k,r}/prod(1-q^b)            (power series),
    bound = sum_j (-1)^(j-r) w_j (Q(n-x_j)-Q(n-y_j)) - E sum_j w_j  +- last term
                                                                 (termwise sum),
and verifies, for every stored certificate (results/certificates/*.json),
    (1) p_B(n) = Q_B(n) + eps_B(n) with eps_B(n) in the claimed range, and the
        range attained (full period, when the period is at most 5000);
    (2) true >= bound and true >= 0;
    (3) bound = sum_i beta_i binom(d,i) x^i (1-x)^(d-i), x = v/L, where beta_i(r,s) is
        read from the certificate: from the two-variable polynomials beta_i(1+rho, s_X+tau),
        and, for s < s_X, also from the stored polynomials beta_i(r_from+rho, s), which must
        give the same value;
    (4) bound >= 0 wherever the certificate claims it (s >= s_X, or s < s_X and r >= r_from),
        and every (r, s) is covered: by such a claim, by a listed direct check, or by the
        trivial case s = 0 in cases I and III.
Finally, (5) for every k in results/certificate_summary.json it recomputes from the power
series all coefficients that certificate.py lists as checked directly (step (4)(iii)), and
checks that they are nonnegative and that every k <= 40 is reported as certified.
"""
import json, os, sys
from fractions import Fraction as Fr
from math import comb, prod
from odd_truncations import tail_quotient

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
HERE = os.path.join(BASE, "certificates")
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


def poly2(row, rho, tau):
    return Fr(sum(int(c) * rho ** a * tau ** b for a, b, c in row["terms"]), int(row["den"]))


def poly1(row, rho):
    return Fr(sum(int(c) * rho ** a for a, c in row["terms"]), int(row["den"]))


def betas(case, r, s):
    """beta_0..beta_d at (r, s) and whether the certificate claims that they are >= 0."""
    two = [poly2(row, r - 1, s - case["s0"]) for row in case["rows"]]
    claimed = s >= case["s0"]
    f = case["fixed_s"].get(str(s))
    if f is not None:
        one = [poly1(row, r - f["r_from"]) for row in f["rows"]]
        assert one == two, "the two stored forms of beta disagree"
        claimed = r >= f["r_from"]
    return two, claimed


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
    count, cache = 0, {}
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
                case_name = ("I" if even else "II") if first else ("III" if even else "IV")
                case = d["cases"][case_name]
                if (case_name, r, s) not in cache:
                    cache[(case_name, r, s)] = betas(case, r, s)
                bs, claimed = cache[(case_name, r, s)]
                deg, X = len(bs) - 1, Fr(v, L)
                val = sum(bs[i] * comb(deg, i) * X ** i * (1 - X) ** (deg - i) for i in range(deg + 1))
                assert val == bound                           # check (3)
                if claimed:                                   # check (4)
                    assert bound >= 0
                else:
                    assert [r, s] in case["direct"] or (s == 0 and case_name in ("I", "III") and (1 in B or case_name == "I"))
                count += 1
    print(f"{name}: k={k}, parts={B}: {count} values of n checked, all assertions hold", flush=True)


def check_direct():
    """Check (5): the coefficients that certificate.py computed directly, recomputed here."""
    with open(os.path.join(BASE, "certificate_summary.json")) as fh:
        summ = json.load(fh)
    assert all(summ.get(str(k), {}).get("certified") for k in range(1, 41)), "some k <= 40 is not certified"
    ncoef = 0
    for key, entry in summ.items():
        k, B = entry["k"], entry["parts"]
        for name, case in entry["cases"].items():
            for r, s in case["direct"]:
                M = r + s if name in ("I", "III") else r + 1 + s
                lo, hi = (T(k + 2 * M), T(k + 2 * M + 1)) if name in ("I", "II") else (T(k + 2 * M + 1), T(k + 2 * M + 2))
                c = tail_quotient(k, r, B, hi - 1)[lo:hi]
                assert min(c) >= 0
                ncoef += len(c)
                print(f"direct check k={k}, case {name}, r={r}, s={s}: {len(c)} coefficients, minimum {min(c)}")
    print(f"certificate_summary.json: k=1..{max(map(int, summ))} certified; {ncoef} directly checked coefficients recomputed, all >= 0")


if __name__ == "__main__":
    try:
        for f in sorted(os.listdir(HERE), key=lambda f: (len(f), f)):
            if f.endswith(".json"):
                check(f)
        check_direct()
    except AssertionError as err:
        print("CHECK FAILED:", err)
        sys.exit(1)
