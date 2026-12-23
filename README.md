# An algorithmic approach to truncated theta-type series

Supplementary programs and data for the paper of the same title by Manjil P. Saikia.

For `k >= 1` let `A_k(q)` be the signed generating function of partitions with exactly `k` distinct part sizes, each
occurring an odd number of times, and let `F_{k,N}(q)` be `P(q)` (partitions with distinct odd parts) times the first `N`
terms of the theta-type series `Theta_k(q)`. The paper contains two kinds of results.

1. For every `k >= 0` and `N >= 1`, the series

       (-1)^floor((N-1)/2) * ( F_{k,N}(q) - A_k(q) )

   has nonnegative coefficients (Theorem 1.4). This has a short proof, which combines two results of Merca and does not need a
   computer. The case `k = 2` contains a conjecture of Merca.
2. For `1 <= k <= 14`, the infinite product `P(q)` in this statement can be replaced by a finite product with `k+3` factors
   (Theorem 1.7), and for `k = 2` and odd `N` by one with three factors (Theorem 1.8). These results are proved by the
   programs in this repository. They do not follow from the first result.

## Files

| File | Purpose | Paper |
|---|---|---|
| `certificate.py` | Algorithm 3.5; proves Theorem 1.7 for `k = 1,...,14`, and checks the condition in Remark 4.1 (column `strict`) | Sections 3 and 4, Table 1 |
| `odd_truncations.py` | Theorem 1.8 and the negative coefficients showing minimality with respect to inclusion | Section 5, Table 2 |
| `check_independent.py` | Independent check with Python's `Fraction`; reads the stored certificates | Section 4 |
| `error_formula.py` | Test of the error formula (Proposition 2.4) and of Theorem 1.4 on coefficients up to `q^400`, with `A_k` computed from its definition | Section 2 |
| `numerics.py` | Test of Theorem 1.4 for `k <= 60`, `N <= 80`, `n <= 10000`, and of the finite products for `15 <= k <= 60`, which are not covered by Theorem 1.7; also prints a table of bounds for `a(n)` that is not in the paper | Section 6 |
| `make_explicit_polynomials.py` | Writes `explicit_polynomials.tex` | Sections 4 and 5 |
| `explicit_polynomials.pdf` | All polynomials for `k = 2` in readable form | Sections 4 and 5 |
| `results/*.txt` | Output of the programs | |
| `results/certificates/*.json` | Certificates for `k <= 4` and for Theorem 1.8 | |

## Running the programs

Python 3.9 or later is required.

    pip install -r requirements.txt
    python3 certificate.py            # a few seconds
    python3 odd_truncations.py        # about a second
    python3 check_independent.py      # a few seconds; run the two programs above first
    python3 error_formula.py          # a few seconds
    python3 numerics.py               # about two minutes

All computations use exact integers and rational numbers. There is no floating-point arithmetic except in the printed
decimal values of `E_k` and the running times.

`python3 certificate.py --kmax 15` shows that `k = 15` is not certified with the default part set. This means only that
the sufficient conditions fail, not that the inequality is false. `--json K` writes explicit certificates for all `k <= K`.

## Certificate format

Each JSON file contains the part set, the polynomial `Q_B`, the bounds of the periodic part, and, for each of the cases
I-IV, the Bernstein coefficients `beta_0,...,beta_d`. An entry `{"den": D, "terms": [[a,b,c],...]}` means

    beta_i(1+rho, 2+tau) = (1/D) * sum c * rho^a * tau^b.

For cases II and IV the condition for `s = 0` is checked by the program and is
obtained from the same polynomial at `tau = -2`.
