# Erdős #388: x(x+1)⋯(x+k−1) + 1 is never a square for k = 30, 34, 38, 42, 44, 48

Alex Torres (with Claude, Anthropic).

**Result.** For k ∈ {30, 34, 38, 42, 44, 48} and every integer x ≥ 1, P_k(x) + 1 = x(x+1)⋯(x+k−1) + 1 is not a perfect square. Because y(y+1)(y+2)(y+3) + 1 = (y²+3y+1)², it follows that P_k(x) = y(y+1)(y+2)(y+3) has no positive solution. So #388 (Formal Conjectures `erdos_388`) has no solution with (k₁, k₂) = (k, 4) for these k.

Together with Abe (2000, even k ≤ 16), Wada (2003, even k ≤ 28) and the verified row j5kqki (k = 32, 36, 40), this settles P_k(x) + 1 = □ for every even k ≤ 44 and for k = 48. The first open even k is 46. #388 itself stays open.

**Main idea.** The cases k ≡ 2 (mod 4) were left open because Q, the polynomial part of √F, has a power-of-2 denominator D and the error decays only like 1/X. The plain Runge bound then requires X > D|r| ≈ 10²²–10³⁶. Lemma 2 in [WRITEUP.md](WRITEUP.md) shows that ℓ = a − bX·D(Y − Q(X)) is an integer satisfying M < ℓX² < M + ε with a tiny ε. So each ℓ pins at most one X. The search becomes a modular sieve up to x₁, plus a loop over about M/(bX₁²) values of ℓ, with exact 128-bit tests.

## Files

- `WRITEUP.md`: statement, lemmas with proofs, parameters, results and checks.
- `code/certdata.py`: Runge data (Q, D, r, s, t or c, c′), M, ε and the exact root-bound proof of Lemma 1.
- `code/indep_data.py`: independent recomputation (long-division square root, series of S/(2Q), Taylor-shift sign test).
- `code/sieve2.c`: modular sieve for 1 ≤ x ≤ x₁.
- `code/lloop4.c`: ℓ-loop for X ≥ X₁ (rigorous double prefilter, then exact 128-bit test).
- `code/run388b.py k x1`: driver (4 cores); writes `log2_k<k>.txt`.
- `code/indep_lloop.py`, `code/indep_sieve.c`: independent re-implementations used for the cross-checks.
- `code/validate.py`: numerical check of Lemma 1, and of Lemma 2's identities at the known k = 6 solution.
- `results/`: all logs.

## Reproduce

```
gcc -O3 -march=native -o sieve2 code/sieve2.c
gcc -O3 -march=native -fno-math-errno -o lloop4 code/lloop4.c -lm
python3 code/run388b.py 30 1000000000         # 1 s
python3 code/run388b.py 34 100000000000       # 3 s
python3 code/run388b.py 38 600000000000       # 1 min
python3 code/run388b.py 44 500000000000       # about 1 min
python3 code/run388b.py 48 18000000000000     # about 10 min on 4 cores
python3 code/run388b.py 42 33000000000000     # about 25 min on 4 cores
```

(Run from a directory that contains the two binaries and `code/*.py`; the driver calls `./sieve2` and `./lloop4`.)

Independent checks: `python3 code/indep_data.py k X1 > ind_k.json`, then `python3 code/indep_lloop.py k lo hi`. For the independent sieve, `gcc -O3 -o indep_sieve code/indep_sieve.c`, then `./indep_sieve k lo hi`. `code/crosscheck.sh`, `code/cmp_indep.py` and `code/targeted.py` reproduce the files in `results/`.

**Status.** VERIFIED (as a partial result) by Erdős Problem a Day on 31 Dec 2026, row [k6o0o1](https://erdosproblemaday.com/submission/k6o0o1). The referee recomputed the Runge data, proved Lemma 1 by root isolation and searched every x ≥ 1 for all six k with their own ℓ-loop and sieve. Their only remark was harmless: our ℓ upper limit is ⌊(M+ε)/X₁²⌋ + 1, so for k = 34 we test one ℓ more than they do.
