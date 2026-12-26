# An algorithmic approach to truncated theta-type series

Supplementary programs and data for the paper of the same title by Manjil P. Saikia.

The paper gives an algorithm that certifies, in exact arithmetic, that a tail of a theta-type series divided by a product of
finitely many factors `1 - q^b` has nonnegative coefficients. It applies the algorithm to two kinds of series, and the programs for
each are in their own folder.

* **`weighted_family/`** — Merca's weighted family. For `k >= 1` let `A_k(q)` be the signed generating function of partitions with
  exactly `k` distinct part sizes, each occurring an odd number of times, and let `F_{k,N}(q)` be `P(q)` (partitions with distinct odd
  parts) times the first `N` terms of the theta-type series `Theta_k(q)`.
  1. For every `k >= 0` and `N >= 1`, the series `(-1)^floor((N-1)/2) * ( F_{k,N}(q) - A_k(q) )` has nonnegative coefficients
     (Theorem 1.4). This has a short proof, which combines two results of Merca and does not need a computer. The case `k = 2`
     contains a conjecture of Merca.
  2. For `1 <= k <= 40`, the infinite product `P(q)` in this statement can be replaced by a finite product with `k+3` factors
     (Theorem 1.7(a)), and for `k = 2` and odd `N` by one with three factors (Theorem 1.8). These results are proved by the programs in
     this folder. They do not follow from the first result.
  3. For every `k >= 1` exactly `k+3` factors are needed: with at most `k+2` factors `1 - q^b` (any positive `b`, repetitions
     allowed) every truncation has infinitely many negative coefficients, while with any `k+3` pairwise coprime factors each
     truncation has only finitely many (Theorem 1.7(b), (c)); the three factors of Theorem 1.8 are also optimal. The proofs are
     asymptotic (Lemmas 5.2 and 5.3); `lower_bounds.py` checks their ingredients and finds the predicted negative coefficients.
* **`triple_quintuple/`** — tails of the Jacobi triple product (`J`, called `U` in the programs) and of the quintuple product (`V`,
  `V'`). For each coprime pair `1 <= S < R/2` with `R <= 30`, these tails, divided by only **four** factors `1 - q^b` with
  `b = ±S (mod R)`, have nonnegative coefficients; one further factor is needed for finitely many truncations (Theorem 1.11). The parts
  are the four pairwise coprime admissible integers with the smallest sum (ties broken lexicographically), and the additional part is
  the smallest admissible integer not among them. Four factors also suffice in Merca's conjectures related to the Rogers–Ramanujan
  functions (Theorem 1.12). The additional part cannot be avoided in general: for `(R,S) = (17,1)` no four admissible parts work
  for `V_{17,1,0}`, and the four parts in Theorem 1.12 are as few as possible among admissible parts (Proposition 8.5, `witnesses.py`).
  The folder contains the programs, the certificates, an independent checker and tests of the checker.

Python 3.9 or later is required:

    pip install -r requirements.txt

The results in `*/results/` were produced with Python 3.13.18, python-flint 0.9.0, SymPy 1.14.0 and NumPy on Linux. SymPy is used only by
`weighted_family/lower_bounds.py`. The running times quoted below are for one core of an ordinary computer.

All computations use exact integers and rational numbers. All programs exit with status 1 if a check fails.

## `weighted_family/`

| File | Purpose | Paper |
|---|---|---|
| `certificate.py` | Algorithm 3.5; proves Theorem 1.7(a) for `k = 1,...,40`, and checks the condition in Remark 4.1 (column `strict`). Whether a shift `s_X` or a threshold `r_{X,s}` exists is decided by leading coefficients, and the least one is found by doubling and bisection | Sections 3 and 4, Table 1 |
| `odd_truncations.py` | Theorem 1.8 and the negative coefficients showing minimality with respect to inclusion | Section 5, Table 2 |
| `lower_bounds.py` | Theorem 1.7(b), (c) and the optimality in Theorem 1.8: checks Lemma 5.2 as a polynomial identity for several `(k, B)`, the identity (5.4), the polynomials `Phi_d`, the identities in the proof of Lemma 5.3 for `d <= 42`, and finds the negative coefficients of Remark 5.4(1) and in the situations of Theorem 1.7(b) and Theorem 1.8 with repeated or non-coprime parts | Section 5 |
| `check_complete.py` | **Complete** independent check of all certificates for `k <= 40` and for Theorem 1.8: recomputes `Q_B` and `eps_b` by other formulas (verified through Lemma 8.4), evaluates the Bernstein coefficients at integer points by summing the terms, recovers every polynomial of step (4) by exact interpolation with the proved degree bounds `k+d` in `r` and `k+2d+1` in total, and checks all coefficients; the counts must agree with Table 1 (8,826 polynomials, 11,727,626 monomials) | Section 4 |
| `check_independent.py` | Sampling check with Python's `Fraction`; reads the stored explicit certificates and compares them with the power series at many points, and recomputes the coefficients that `certificate.py` checks directly | Section 4 |
| `error_formula.py` | Test of the error formula (Theorem 2.3) and of Theorem 1.4 on coefficients up to `q^400`, with `A_k` computed from its definition | Section 2 |
| `numerics.py` | Test of Theorem 1.4 for `k <= 60`, `N <= 80`, `n <= 10000`, and of the finite products for `15 <= k <= 60` (Theorem 1.7(a) covers `k <= 40`); also prints a table of bounds for `a(n)` that is not in the paper | Section 9 |
| `make_explicit_polynomials.py` | Writes `explicit_polynomials.tex` | Sections 4 and 5 |
| `explicit_polynomials.pdf` | All polynomials for `k = 2` in readable form | Sections 4 and 5 |
| `results/*.txt` | Output of the programs | |
| `results/certificate_summary.json` | For every `k <= 40`: the shifts `s_X`, the thresholds `r_{X,s}` and the directly checked pairs `(r, s)` of step (4) | Table 1 |
| `results/certificates/*.json` | Explicit certificates for `k <= 4`, for `k = 15` (the first `k` that needs a larger shift) and for Theorem 1.8 | |

    cd weighted_family
    python3 certificate.py            # about 25 minutes (k <= 14: a few seconds; use --kmax 14)
    python3 odd_truncations.py        # about a second
    python3 lower_bounds.py           # about fifteen seconds
    python3 check_independent.py      # a few seconds; run certificate.py and odd_truncations.py first
    python3 check_complete.py         # about twenty minutes (k <= 20: about a minute; use --kmax 20)
    python3 error_formula.py          # a few seconds
    python3 numerics.py               # about two minutes

There is no floating-point arithmetic except in the printed decimal values of `E_k` and the running times, and in the
reported margin of the last (consistency) check of `lower_bounds.py`. `check_complete.py` uses FLINT only for exact rational
linear algebra (the inverse Vandermonde matrices of the interpolation), and none of the formulas of `certificate.py`.

`certificate.py` runs Algorithm 3.5 with `r_0 = 1`. In step (4) each case `X` of Proposition 3.4 gets the least even shift
`s_X >= 2` for which all polynomials `beta_i(1+rho, s_X+tau)` have nonnegative coefficients; for the finitely many smaller values of
`s` it checks the polynomials `beta_i(r+rho, s)` in `rho` alone, from the least threshold `r = r_{X,s}` on, and it computes the
coefficients for smaller `r` directly. For `k <= 14` the basic form (`s_X = 2`, `r_{X,s} = 1`) suffices; for `15 <= k <= 40` some
shifts are 4 or 6, and for `k = 39` one block of 44 coefficients is computed directly. The column `s_X` of the output lists
`s_I, s_II, s_III, s_IV`, `polys` counts the polynomials of step (4), and `direct` counts the directly computed coefficients.
`--kmin` and `--kmax` select the range of `k`, and `--json 1,2,3,4,15` the values of `k` for which explicit certificates are written.

Each JSON certificate contains the part set, the polynomial `Q_B`, the bounds of the periodic part, and, for each of the cases
I–IV, the shift `s0` and the Bernstein coefficients. An entry `{"den": D, "terms": [[a,b,c],...]}` in `rows` means

    beta_i(1+rho, s0+tau) = (1/D) * sum c * rho^a * tau^b,

and an entry `{"den": D, "terms": [[a,c],...]}` in `fixed_s[s]["rows"]` means `beta_i(r_from+rho, s) = (1/D) * sum c * rho^a`, where
`r_from` is the threshold. `direct` lists the pairs `(r, s)` whose coefficients were computed directly.

## `triple_quintuple/`

| File | Purpose | Paper |
|---|---|---|
| `certify.py` | Runs Algorithms 3.5 and 7.2 and the treatment of the finitely many remaining tails, and writes the certificates | Sections 3, 7 and 8 |
| `check.py` | Independent checker for the certificates (no shared code, no FLINT); also checks the whole collection against the manifest | Section 8, Lemma 8.4 |
| `test_statements.py` | Direct numerical test of the statements of Theorems 1.11 and 1.12 for all `k <= 40` and `n <= 40000`, and of Conjecture 1.10 from the definitions | Section 8 |
| `thresholds.py` | Checks the threshold criterion of Proposition 7.4 for every certificate, confirms that the stored thresholds are the least ones, and reports the largest degree (bound 7) | Section 7 |
| `ablation.py` | Reruns the search with the additional part of Lemma 7.5 forbidden, and compares Lemma 3.1 with a full-period computation of the error range | Section 8 |
| `remarks.py` | The three-factor search and the minimality of the parts in Theorem 1.12 (Remarks 8.2 and 8.3) | Section 8 |
| `witnesses.py` | Proposition 8.5 (five parts are needed for `V_{17,1,0}` and `J_{14,1,1}`; at least four admissible parts for Theorem 1.12) by the branching argument of its proof, and the global minimality of the sets `B_{R,S}` among all pairwise coprime admissible four-sets (Section 8) | Section 8 |
| `mutation_test.py` | Tests `check.py` on 21 kinds of deliberate errors in certificates and in the manifest | Section 8 |
| `manifest.csv`, `manifest_rr.csv` | The data printed in Table 4 and Table 3, against which `check.py` checks the collection | Tables 3 and 4 |
| `benchmark.py` | Times `certify.py` and `check.py` on each case and records the sizes of the certificates | Section 8 |
| `make_tables.py` | Writes the columns `R, S, B, b', k0` of Table 4, and a summary table and growth data that are not printed in the paper | Table 4 |
| `certificates/*.json` | 414 certificates for `U` (= `J`), `V`, `V'` with `R <= 30`, and 8 for Theorem 1.12 | Table 4 |
| `results/*` | Output of the programs | |

    cd triple_quintuple
    python3 certify.py              # a few seconds; rewrites certificates/
    python3 check.py                # about half a minute
    python3 mutation_test.py        # a few seconds
    python3 test_statements.py      # about 15 seconds
    python3 remarks.py              # under a second
    python3 thresholds.py           # a second
    python3 witnesses.py            # a few seconds
    python3 ablation.py             # about ten minutes
    python3 benchmark.py            # about 30 seconds; the timings depend on the machine
    python3 make_tables.py

`check.py` uses only Python's `fractions` and `numpy` (for integer cumulative sums in 64 bits; before each such computation it checks a
bound showing that no overflow can occur).

**Indexing.** Inside the programs and certificates, `r` is the index of the first block of a tail, as in Section 7 of the paper. In
Theorem 1.11 and Table 4 the tails are indexed by Merca's `k`: for `J` (`U`) and `V'` we have `k = r`, and for `V` we have `k = r - 1`
(the tail `Σ_k - Σ` starts at block `k + 1`; Lemma 6.1).

**Certificate format.** Each file `certificates/<family>_R<R>_S<S>.json` contains

* `B`: the four parts; `Q`: the polynomial part `Q_B` (constant term first); `eps`: the periodic parts `eps_b(0..b-1)`;
  `eps_min`, `eps_max`: their bounds (Lemma 3.1; verified through Lemma 8.4);
* `antiderivative`: the polynomial `W(m;n)` with `W(m+1;n) - W(m;n) = f(m;n)` (families `V`, `Vp`) or `G(m;n)` with
  `G(m;n) + G(m+1;n) = f(m;n)` (families `U`, `RR`), as a list of `[deg_m, 0, deg_n, coefficient]`;
* `events`: the event list, that is, the order of the exponents within a period (Lemma 6.3; families `V`, `Vp`);
* `r0`: Algorithm 3.5 or 7.2 certifies all `r >= r0` (Theorems 3.6 and 7.3);
* `small`: for each `r < r0`, the values `s0` and `N0` (the fixed-`r` certificate covers `n >= N0`, the coefficients below `N0` are
  computed directly) and the additional part, if one is needed (Lemma 7.5).

`check.py` re-derives the lower bounds of Propositions 3.4 and 7.1 from this data, recomputes their Bernstein coefficients, and checks
every condition used in the proofs.
