# Erdős #388: no solutions with (k₁, k₂) = (k, 4) for k = 30, 34, 38, 42, 44, 48

Author: Alex Torres (computation and write-up done with Claude, Anthropic).

## Result

**Theorem.** For k ∈ {30, 34, 38, 42, 44, 48}, the number x(x+1)⋯(x+k−1) + 1 is never a perfect square for any integer x ≥ 1.

Since y(y+1)(y+2)(y+3) + 1 = (y² + 3y + 1)², it follows that x(x+1)⋯(x+k−1) = y(y+1)(y+2)(y+3) has no solution in positive integers for these k. The two blocks may overlap and may come in either order. So the Formal Conjectures set of #388 has no element with (k₁, k₂) = (k, 4) for these k.

**Context.** Write P_k(x) = x(x+1)⋯(x+k−1).
- Abe (2000) settled P_k(x) + 1 = □ for even k ≤ 16, and Wada (2003) for even 18 ≤ k ≤ 28.
- The verified row j5kqki (J. Martínez Llinares, 30 Dec 2026) did k = 32, 36 and 40, and left k = 30, 34 and 38 open. We re-confirm 32, 36 and 40 here with our own method.

With the theorem, the equation is settled for **every even k ≤ 44 and for k = 48**. Its only positive solutions for even k ≤ 48 are:
- k = 4, for every x;
- k = 6, x = 2 (2·3·4·5·6·7 + 1 = 71², i.e. 2⋯7 = 7·8·9·10, overlapping blocks).

The first open even length is k = 46.

**Why k ≡ 2 (mod 4) was harder.** For k ≡ 0 (mod 4) the polynomial part Q of √F has integer coefficients, and the error √F − Q decays like X⁻². For k ≡ 2 (mod 4), Q has denominator D = 2¹¹ to 2¹⁸ and the error decays only like X⁻¹. The textbook Runge bound "|D(Y − Q(X))| < 1" then needs X > D|r|: 4.6·10²² for k = 30 and 7·10³⁵ for k = 42. That is far beyond any search. Lemma 2 below removes this obstacle: it uses that X·D(Y − Q(X)) − D r is b⁻¹ times an integer, which brings back an X⁻² decay. Then each integer ℓ allows at most one X.

## 1. Set-up

Let k = 2m be even, X = 2x + k − 1 (an odd integer ≥ k + 1 for x ≥ 1), and

  F(X) = ∏_{i=1}^{m} (X² − (2i−1)²) + 4^m.

Since 2^k P_k(x) = ∏_{j=0}^{k−1} (X − (k−1) + 2j) = ∏_{i=1}^{m} (X² − (2i−1)²), we have 2^k (P_k(x) + 1) = F(X). So

  P_k(x) + 1 = w²  ⟺  F(X) = (2^m w)².

We prove the stronger statement that F(X) is not a square for any odd X ≥ k + 1.

**Runge data.** Let Q(X) be the polynomial part of the Laurent expansion of √F at infinity. Let D be the least common denominator of its coefficients; D is always a power of 2. Set S = F − Q², which has degree m − 1 for m odd and m − 2 for m even. Since F is a polynomial in X²:
- m odd (k ≡ 2 mod 4): √F = Q + r/X + s/X³ + t/X⁵ + …, with r, s, t < 0.
- m even (k ≡ 0 mod 4): √F = Q + c/X² + c′/X⁴ + …, with c, c′ < 0, and D = 1 for k = 44, 48.

Write D r = a/b in lowest terms (for m even put a = 0, b = 1). The exact values are printed in `results/log2_k*.txt` and recomputed by `code/certdata.py` and, independently, by `code/indep_data.py`.

| k | m | D | b | a mod b | M (≈) | X₁ used |
|---|---|---|---|---|---|---|
| 30 | 15 | 2¹¹ | 16 | 3 | 5.96·10²⁶ | 2·10⁹ + 29 |
| 34 | 17 | 2¹⁵ | 2 | 1 | 6.03·10³⁰ | 2·10¹¹ + 33 |
| 38 | 19 | 2¹⁶ | 4 | 1 | 1.51·10³⁵ | 1.2·10¹² + 37 |
| 42 | 21 | 2¹⁸ | 2 | 1 | 2.28·10³⁹ | 6.6·10¹³ + 41 |
| 44 | 22 | 1 | 1 | 0 | 9.52·10³³ | 10¹² + 43 |
| 48 | 24 | 1 | 1 | 0 | 8.51·10³⁷ | 3.6·10¹³ + 47 |

Here M = b·D·|s| for m odd and M = |c| for m even.

## 2. The enclosure (Lemma 1)

Set R_hi and R_lo as follows:
- m odd: R_hi = Q + r/X + s/X³ and R_lo = R_hi + 2t/X⁵.
- m even: R_hi = Q + c/X² and R_lo = R_hi + 2c′/X⁴.

**Lemma 1.** For every real X ≥ X₁: 0 < R_lo(X) < √F(X) < R_hi(X).

*Proof (checked in exact rational arithmetic).* Consider the three polynomials G_up = X^α (R_hi² − F), G_lo = X^β (F − R_lo²) and X^γ R_lo, where the powers clear the denominators.
- Each has a positive leading coefficient.
- Each satisfies |a_{n−i}| ≤ |a_n| β₀^i for an integer β₀, so every complex root has modulus ≤ 2β₀ (Fujiwara's bound). The bounds are 76 to 214 for the k above, far below X₁ (`certdata.py`).
- Independently, `indep_data.py` checks that every coefficient of G(X₁ + y) is positive.

Hence all three are positive for X ≥ X₁. ∎

## 3. The reduction (Lemma 2)

**Lemma 2 (m odd).** Let X ≥ X₁ be an integer with F(X) = Y², Y > 0. Put N = D(Y − Q(X)) and ℓ = a − bXN. Then:
1. ℓ is an integer, and ℓ ≡ a (mod b);
2. M < ℓ X² < M + 2bD|t|/X²;
3. bX divides a − ℓ.

*Proof.*
1. DQ has integer coefficients, so N ∈ ℤ and ℓ ∈ ℤ, and ℓ ≡ a (mod b).
2. By Lemma 1, T := DX(Y − Q(X)) − Dr lies strictly between Ds/X² + 2Dt/X⁴ and Ds/X², both negative. Since ℓ = a − bXN = −bT, we get bD|s|/X² < ℓ < bD|s|/X² + 2bD|t|/X⁴.
3. a − ℓ = bXN. ∎

**Lemma 2′ (m even, D = 1).** If F(X) = Y² with X ≥ X₁, then ℓ := Q(X) − Y is an integer and |c| < ℓX² < |c| + 2|c′|/X².

**Consequence.** Every solution X ≥ X₁ comes from an integer ℓ with 1 ≤ ℓ ≤ (M + ε)/X₁², where ε = 2bD|t|/X₁² (resp. 2|c′|/X₁²), and in the class a mod b. Moreover X = ⌈√(M/ℓ)⌉ and ℓX² − M ≤ ε. The gap between consecutive values of ℓX² is ℓ(2X−1), which is enormous compared with ε, so each ℓ allows at most one X. The search over X ≥ X₁ thus becomes a loop over ≈ M/(b X₁²) values of ℓ, with one exact test each.

The total cost is about X₁/2 sieve positions (bit-parallel) plus D|s|/X₁² values of ℓ. It is balanced when X₁ is of order (D|s|)^{1/3}; the constants favour a larger X₁, because one sieve position costs about 0.08 ns and one ℓ about 5 ns. In practice that means 10⁹ to 3·10¹³ sieve positions and 10⁷ to 3·10¹¹ values of ℓ, instead of the 10²² to 10³⁶ values of X that the plain Runge bound leaves.

## 4. Computation

- **(A) Sieve, 1 ≤ x ≤ x₁** (`code/sieve2.c`). For a prime p > k, x survives p only if P_k(x) + 1 is 0 or a quadratic residue mod p. We use up to 400 primes in (k, 4000). The twelve smallest primes above k are applied as precomputed 64-bit patterns over 2¹³-word segments; the rest are tested one by one on the few survivors. Every final survivor is tested exactly by computing F(X) and its integer square root.
- **(B) ℓ-loop, X ≥ X₁** (`code/lloop4.c`).
  - For each ℓ ≡ a (mod b) with ℓ ≤ (M+ε)/X₁², a vectorised double-precision prefilter rejects ℓ when √(M/ℓ) is provably far from an integer. Its error bound is |x̂ − √(M/ℓ)| ≤ 2⁻⁵⁰ x̂, plus the tolerance ε/(2Mden√(Mℓ)).
  - Every other ℓ gets the exact test: X = ⌈√(M/ℓ)⌉ computed and corrected in 128-bit integers, then ℓX²·Mden − Mnum ≤ ε·Mden. The differences are below 2¹²⁷, so arithmetic mod 2¹²⁸ is exact.
  - Each candidate X is then tested exactly: is F(X) a square? The few ℓ with √(M/ℓ) > 4·10¹⁸ are done in Python with big integers.
- Driver: `code/run388b.py k x₁` (4 processes for each part).

### Results

| k | x₁ (sieve) | sieve survivors | ℓ values tested | ℓ candidates (all non-squares) | wall time, 4 cores |
|---|---|---|---|---|---|
| 30 | 1.00e+09 | 0 | 9,306,928 | 9 (squares: 0) | <1 s |
| 34 | 1.00e+11 | 0 | 75,334,156 | 1 (squares: 0) | 3 s |
| 38 | 6.00e+11 | 0 | 26,139,111,156 | 53 (squares: 0) | 50 s |
| 42 | 3.30e+13 | 0 | 261,325,535,384 | 17 (squares: 0) | 1328 s |
| 44 | 5.00e+11 | 0 | 9,523,819,743 | 16 (squares: 0) | 36 s |
| 48 | 1.80e+13 | 0 | 65,636,243,329 | 8 (squares: 0) | 474 s |

All candidates fail the exact test (many have X even, so they could not have come from an integer x). **No solution exists for any of the six k.** The total wall time is about 32 minutes on 4 cores, about 2 CPU-hours.

## 5. Checks

1. **Controls.**
   - The sieve returns exactly x = 2 for k = 6, and every x for k = 4.
   - At the known solution k = 6, X = 9 (Y = 568), Lemma 2's identities hold exactly: N = −7, ℓ = 63 ≡ a (mod b), and bX | a − ℓ.
   - A planted solution (M = ℓ₀X₀² − 3) is found by the ℓ-loop.
2. **Independent Runge data** (`indep_data.py`). Q is computed by polynomial long-division square root, and r, s, t (resp. c, c′) by series division of S by 2Q. This is valid because √F − Q − S/(2Q) = O(X^{−m−2}). The resulting M, b, a mod b and ε agree exactly with `certdata.py`, and the sign conditions are re-proved by Taylor shifts at X₁.
3. **Numerical check of Lemma 1.** For 200 random X ≥ X₁ per k, T(X) is computed from a 400-digit square root and lies strictly inside the proven interval (`validate.py`).
4. **Two implementations of each part.**
   - ℓ-loop: `lloop388.c` (scalar) and `lloop4.c` (vectorised prefilter) give identical candidate sets for k = 30, 34, 38 and 44. `indep_lloop.py` (pure-Python exact integers, no prefilter, Runge data from `indep_data.py`) reproduces the whole ℓ-loop for k = 30 and k = 34. For k = 38, 42, 44 and 48 it covers three slices of 2·10⁶ values each (start, middle, end), plus 20 windows of ±10⁵ around randomly chosen candidates of the main run. Candidate sets are identical everywhere (`results/indep_compare.txt`, `results/indep_targeted.txt`).
   - Sieve: `sieve388.c` and `sieve2.c` agree on every count. `indep_sieve.c` uses a disjoint set of primes (48 primes from 4001 to 4391) and a plain per-x loop. It finds 0 survivors on the whole sieve range for k = 30 and k = 34, and on the first and last 2·10⁹ values of x for k = 38, 42, 44 and 48 (`results/indep_sieve_results.txt`).
   - All control runs are in `results/controls.txt`.
5. **Re-confirmation of j5kqki.** The same pipeline finds no solution for k = 32, 36 and 40.

## 6. What is not done

- k = 46 (D = 2¹⁹, b = 8, D|s| ≈ 2.05·10⁴³). The method applies unchanged, but the balanced choice is X₁ ≈ 2·10¹⁵. That is beyond the range where the double-precision prefilter is useful (X > 2⁴⁷). With a double-double prefilter we estimate 20 to 40 core-hours; we have not run it.
- Odd k (no Runge structure, since F has odd degree), except k = 5 and 7 (Pintér, 2026).
- Other k₂ ≥ 5.
- #388 itself stays open.

## References

- N. Abe, On the Diophantine equation x(x+1)⋯(x+n)+1 = y², Proc. Japan Acad. Ser. A 76 (2000).
- H. Wada, On the Diophantine equation x(x+1)⋯(x+n)+1 = y² (odd 17 ≤ n ≤ 27), Proc. Japan Acad. Ser. A 79 (2003).
- Á. Pintér, arXiv:2612.14525 and arXiv:2612.14536 (Dec 2026).
- Erdős Problem a Day, row j5kqki (verified 30 Dec 2026), k = 32, 36, 40.
- C. Runge, J. reine angew. Math. 100 (1887); for this family see Y. Bilu, M. Kulkarni, B. Sury, Acta Arith. 113 (2004).
