#!/usr/bin/env python3
"""
Lower bounds for the number of parts (Theorem 1.7(b), Lemma 5.2, Remark 5.3).

With d = |B|-1 and the polynomial H_d defined by H_d(xi) + H_d(xi-2) = xi^d - (xi-1)^d, Lemma 5.2 says

    G(M; x_M + 2*M*xi) = c * 2^d / k! * M^(k+d) * H_d(xi) + O(M^(k+d-1)),

where c is the leading coefficient of Q_B.  The program checks:

 1. H_d(xi) = 2^(d-1) (E_d(xi/2+1) - E_d((xi+1)/2)) satisfies the defining equation, and
    Phi_d(x) = x^d - H_d(x) is not the zero polynomial (d <= 42); Phi_3 and Phi_4 are printed.
 2. The coefficient of n^(d-1) in G(j;n) for d = k+2 is c(k+1)(k+2)binom(k+j,k+1), which vanishes at j = 0
    (k <= 40).
 3. Lemma 5.2 as an exact polynomial identity for several (k, B): G(M; x_M + 2*M*xi) has degree <= k+d in M,
    and its coefficient of M^(k+d) is c 2^d/k! H_d(xi).
 4. The negative coefficients predicted by the proof of Theorem 1.7(b), found along the lines
    n = x_M + floor(x0 (k+2M)), M = r + (0 or 1) mod 2, and the first negative coefficients for small r.
 5. For |B| = k+3 and r >= 1 the leading coefficient does not change sign (Remark 5.3(2)):
    (k+1)(k+2) > (2/k!) max_{0<=x<=1} max(|Phi_{k+2}(x)|, |H_{k+2}(x-1)|)  for k <= 40,
    where the maxima are bounded above by the largest absolute values of the Bernstein coefficients.

Usage:   python3 lower_bounds.py           (about fifteen seconds)
"""
import sys, time
from math import comb, factorial
import sympy as sp
import certificate as C

x = sp.Symbol("x")
T = lambda m: m * (m + 1) // 2
failures = 0


def rat(v):
    return sp.Rational(int(v.p), int(v.q))


def report(ok, text):
    global failures
    failures += 0 if ok else 1
    print(("  ok    " if ok else "  FAIL  ") + text, flush=True)


def H(d):
    return sp.expand(2 ** (d - 1) * (sp.euler(d, x / 2 + 1) - sp.euler(d, (x + 1) / 2)))


def Phi(d):
    return sp.expand(x ** d - H(d))


def max_abs_on_unit_interval(p):
    """An upper bound for |p| on [0,1]: the largest absolute value of a Bernstein coefficient of p."""
    p = sp.Poly(p, x)
    d = p.degree()
    c = [p.coeff_monomial(x ** t) for t in range(d + 1)]
    return max(abs(sum(sp.Rational(comb(i, t), comb(d, t)) * c[t] for t in range(i + 1))) for i in range(d + 1))


# ------------------------------------------------------------------ 1
print("1. The polynomials H_d and Phi_d")
ok = all(sp.expand(H(d) + H(d).subs(x, x - 2) - x ** d + (x - 1) ** d) == 0 and Phi(d) != 0 for d in range(1, 43))
report(ok, "H_d(x)+H_d(x-2) = x^d-(x-1)^d and Phi_d != 0 for 1 <= d <= 42")
print("     Phi_3(x) =", sp.factor(Phi(3)), "   Phi_4(x) =", Phi(4),
      "   min of Phi_4 on [0,1] =", min(float(sp.Poly(Phi(4), x).eval(t)) for t in [0, 1] + list(sp.Poly(sp.diff(Phi(4), x), x).real_roots()) if 0 <= t <= 1))
print("     Phi_2(x) =", Phi(2))

# ------------------------------------------------------------------ 2
print("2. The top coefficient in n of G(j;n) for d = k+2")
j = sp.Symbol("j")
ok = True
for k in range(1, 41):
    g = (k + 1) * (k + 2) * sp.binomial(k + j, k + 1).expand(func=True)
    rhs = (k + 2) * sp.binomial(k + j, k).expand(func=True) * (k + 2 * j + 1)
    ok &= sp.expand(g + g.subs(j, j + 1) - rhs) == 0 and g.subs(j, 0) == 0
report(ok, "g(j)+g(j+1) = (k+2) binom(k+j,k)(k+2j+1) and g(0) = 0 for g = (k+1)(k+2)binom(k+j,k+1), k <= 40")
for k, B in ((1, [1, 3, 4, 5]), (2, [1, 3, 4, 5, 7]), (3, [2, 3, 5, 7, 11, 13])):
    cert = C.Certificate(k, B)
    d, c = len(B) - 1, cert.Q[-1]
    top = {}
    for (a, e, f), val in cert.G.to_dict().items():
        if f == d - 1:
            top[int(a)] = val
    g = (k + 1) * (k + 2) * sp.binomial(k + j, k + 1).expand(func=True) * rat(c)
    gp = sp.Poly(g, j)
    ok = all(rat(top.get(i, C.fmpq(0))) == gp.coeff_monomial(j ** i) for i in range(gp.degree() + 1)) \
        and all(i <= gp.degree() for i in top)
    report(ok, f"k={k}, B={B}: coefficient of n^{d-1} in G(j;n) equals c(k+1)(k+2)binom(k+j,k+1)")

# ------------------------------------------------------------------ 3
print("3. Lemma 5.2 as a polynomial identity")
for k, B in ((1, [1, 3, 5]), (1, [2, 3, 5]), (2, [1, 3, 4, 5]), (2, [1, 3, 4, 5, 7]), (3, [1, 3, 4, 5, 7]),
             (3, [2, 3, 5, 7, 11]), (3, [1, 3, 4, 5, 7, 11]), (4, [1, 3, 4, 5, 7, 11]), (5, [1, 3, 4, 5, 7, 11, 13])):
    cert = C.Certificate(k, B)
    d, c = len(B) - 1, cert.Q[-1]
    R, S = C.R, C.S
    P = cert.G.compose(R, S, C.tri(k + 2 * R) + 2 * R * S)       # G(M; x_M + 2 M xi), M = R, xi = S
    dd = P.to_dict()
    degM = max(int(a) for (a, e, f) in dd)
    top = {int(e): v for (a, e, f), v in dd.items() if int(a) == k + d}
    want = sp.Poly(rat(c) * 2 ** d / factorial(k) * H(d), x)
    ok = degM <= k + d and all(rat(top.get(i, C.fmpq(0))) == want.coeff_monomial(x ** i)
                               for i in range(max(list(top) + [want.degree()]) + 1))
    report(ok, f"k={k}, B={B}: degree in M is {degM} <= k+d = {k + d}, top coefficient = c 2^d/k! H_d(xi)")


# ------------------------------------------------------------------ 4
def pB(B, N):
    a = [0] * (N + 1)
    a[0] = 1
    for b in B:
        for v in range(b, N + 1):
            a[v] += a[v - b]
    return a


def coeff(k, r, n, p):
    tot, jj = 0, r
    while T(k + 2 * jj) <= n:
        xx, yy = T(k + 2 * jj), T(k + 2 * jj + 1)
        tot += (-1) ** (jj - r) * comb(k + jj, k) * (p[n - xx] - (p[n - yy] if n >= yy else 0))
        jj += 1
    return tot


print("4. Negative coefficients predicted by the proof of Theorem 1.7(b)")
print("   (first M along n = x_M + floor(x0 (k+2M)) with (-1)^(M-r) = sigma, and the coefficient there)")
for k, B, x0, rs, Mmax in ((1, [1, 3, 5], sp.Rational(1, 2), (0, 1, 2, 4, 8), 120), (1, [2, 3, 5], sp.Rational(1, 2), (1, 2, 4, 8), 120),
                           (2, [1, 3, 4, 5], sp.Rational(3, 4), (1, 2, 3, 4), 400), (3, [1, 3, 4, 5, 7], 0, (1, 2, 4), 700),
                           (3, [2, 3, 5, 7, 11], 0, (1, 2), 120), (1, [1, 3, 4, 5], sp.Rational(3, 4), (0,), 120),
                           (2, [1, 3, 4, 5, 7], 0, (0,), 120)):
    d = len(B) - 1
    val = sp.Poly(Phi(d), x).eval(x0)
    sigma = -1 if val > 0 else 1
    p = pB(B, T(k + 2 * Mmax + 1))
    for r in rs:
        found = None
        for M in range(r, Mmax):
            if (-1) ** (M - r) != sigma:
                continue
            n = T(k + 2 * M) + int(sp.floor(x0 * (k + 2 * M)))
            cv = coeff(k, r, n, p)
            if cv < 0:
                found = (M, n, cv)
                break
        report(found is not None, f"k={k}, B={B}, r={r}: Phi_{d}({x0}) = {val}, sigma = {sigma:+d}: "
                                  f"first negative coefficient on the line at M={found[0]}, n={found[1]}: {found[2]}" if found else
                                  f"k={k}, B={B}, r={r}: none found with M < {Mmax}")
print("   First negative coefficients of U_{2,r}/prod_{b in {1,3,4,5}}(1-q^b) (a search up to n = 9000):")
p = pB([1, 3, 4, 5], 9000)
for r in (1, 2, 3):
    n = next((n for n in range(9001) if coeff(2, r, n, p) < 0), None)
    report(n is not None, f"r={r}: n={n}, coefficient {coeff(2, r, n, p) if n is not None else None}")
p = pB([1, 3, 4, 5, 7], 3000)
n = next((n for n in range(3001) if coeff(2, 0, n, p) < 0), None)
report(n is not None, f"Theta_2/prod_(B_2)(1-q^b): first negative coefficient at n={n}: {coeff(2, 0, n, p) if n is not None else None}")

# ------------------------------------------------------------------ 5
print("5. No sign change of the leading coefficient for |B| = k+3 and r >= 1")
t0, worst = time.time(), None
for k in range(1, 41):
    d = k + 2
    m = max(max_abs_on_unit_interval(Phi(d)), max_abs_on_unit_interval(H(d).subs(x, x - 1)))
    margin = float((k + 1) * (k + 2) - 2 * m / factorial(k))
    worst = margin if worst is None else min(worst, margin)
    if margin <= 0:
        report(False, f"k={k}: margin {margin}")
report(worst > 0, f"(k+1)(k+2) - (2/k!) max(|Phi_(k+2)|, |H_(k+2)(x-1)|) > 0 for 1 <= k <= 40 "
                  f"(smallest margin {worst:.4f}, {time.time() - t0:.0f} s)")

print("all checks passed" if failures == 0 else f"{failures} CHECKS FAILED")
sys.exit(1 if failures else 0)
