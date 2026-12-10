# Independent replays for Tao's optimization constants (and an Erdős-problem computation)

These are second-party replays of certificates recorded in or proposed to [teorth/optimizationproblems](https://github.com/teorth/optimizationproblems). Each replay is written from the definition on the constant's page and shares no code with the submitter's verifiers. The earlier 100a replay lives in [weiwenlan/c100-independent-replay](https://github.com/weiwenlan/c100-independent-replay).

## 1b: Erdős minimum overlap, [Pang2026b] `0.380855628332897922*`

Certificate: `heights_9633792_D1e18_u64.bin.gz` from [pangjiea/erdos-1b-record @ `dfaf8cb`](https://github.com/pangjiea/erdos-1b-record/tree/dfaf8cba427598fbaf4c753db1b40b0671238596). Its uncompressed SHA-256 is `e84a7d83…2af77c8`.

Reduction, taken from the page's definition: take f = q_i/D on N equal cells of [-1,1] and g = 1 − f on [-1,1], with both zero outside. The overlap ∫ f(t) g(x+t) dt is affine between consecutive multiples of the cell width h = 2/N, and it equals (h/D²)·T(k) at x = kh. Here T(k) = Σ q_i (D − q_{i−k}), summed over 0 ≤ i−k < N. So the supremum over x ∈ [−2,2] equals 2·max_{|k|<N} T(k)/(N D²).

[`1b/replay_1b.py`](1b/replay_1b.py) does the following:
- checks 0 ≤ q_i ≤ D and Σ q_i = N·D/2;
- computes the full autocorrelation Σ q_i q_{i−k} exactly, with FLINT `fmpz_poly` multiplication. The submitters used a 3-prime NTT, so this is a different algorithm and different code;
- adds D times the exact overlap mass and takes the maximum over all 2N−1 shifts;
- re-sums T directly with Python integers at the maximiser and at four neighbours;
- runs a negative control: it moves 10⁹ units of mass between two cells and confirms the maximum changes.

**Result: PASS.** The maximum over all shifts is T = 1834541952694222666433009588651410848486439, at k = +2,490,184. Both values match the claim exactly. The bound is 2T/(N D²) = 0.380855628332897921489…, and the full output is in [`1b/results_log.txt`](1b/results_log.txt).

## 1d: signed third autocorrelation, [VH2026d] `1.451299672123143*`

The certificate is `c1d_upper_n13107200.i64le.gz` from [mvanhorn/beat-alphaevolve @ `42f907f`](https://github.com/mvanhorn/beat-alphaevolve/tree/42f907f4591e1c57cde8fb5333e6ec8f7ef8d6ba/c1d_signed_autocorrelation_v3), with file SHA-256 `47559952…e86c0`.

The reduction, from the page's definition: let f = v_i on N equal cells of [−1/4, 1/4], so h = 1/(2N). Then f∗f is piecewise linear with knots at multiples of h, and it equals h·c_m at knot m, where c_m = Σ v_i v_{m−i}. So max_t |f∗f| / (∫f)² = 2N·max_m |c_m| / S².

[`1d/replay_1d.py`](1d/replay_1d.py) computes every c_m by **Kronecker substitution with a single GMP integer multiplication** (gmpy2). That is neither an NTT nor FLINT polynomial arithmetic, and the submitter's two verifiers use those. It works as follows:
- It shifts v to u = v − min v ≥ 0, packs u into fixed-width slots of a 1.78-billion-bit integer, squares it, and unpacks the result.
- It corrects each c_m by adding 2a·(window sum) + a²·(window length).
- It takes max |c_m| over all 2N − 1 knots and re-sums c_m directly at the maximiser.

[`1d/test_replay_1d.py`](1d/test_replay_1d.py) checks the method against brute force on random signed sequences.

**Result: PASS.** The maximum is max |c_m| = 1677986022110284179039237446303998 at m = 5,036,348, and S = 174094712740155512639. The bound 2N·max|c_m|/S² = 43987396778007833583006186112391525171200 / 30308969004077266164028312825900888744321 = 1.451299672123142774536…. All of these match the claim exactly. The run took 38 s and 2.9 GB, and its output is in [`1d/results_log.txt`](1d/results_log.txt).
## 100a: [Mil2026] `0.552317444*`, a multi-probe certificate

The certificate is `certificate.json` from [milo417/optimizationproblems-certificates @ `6d5035d`/c100a](https://github.com/milo417/optimizationproblems-certificates/tree/6d5035d1adf8526d5f754285a537f0fb05e45446/c100a), SHA-256 `f89c9f59…c95f68a`. It has 23 patches: a 24-point main probe with 300 congruent occupancy-pattern moves, two 9-point arithmetic progressions, and 20 collinear triples.

[`100a/replay_c100_multi.py`](100a/replay_c100_multi.py) extends the earlier 100a replay as follows:
- Each patch has its own denominator.
- For each move, it checks that the two sides have identical exact pairwise distance matrices, and it adds g(M|L) − g(M|R) to the score.
- Congruence classes are pooled across all patches.
- It checks the spectral floor on [0, 16384] with Arb endpoint values and the linear-interpolation remainder M·h²/8. Here M is a local bound, using |J₀''(x)| ≤ min(1/2, x^{-1/2} + 1/x). The tail is handled by |J₀(x)| ≤ x^{-1/2}.

**Result: PASS.** Every value matches the submission:
- B = 341282108596, with the main probe giving 341282108596 and every auxiliary maximum 0.
- K = 56534751844.
- H(0) = 1038517893408, over 83 radii.
- All 6,983 classes of size ≥ 3 sum to 0.
- H ≥ −27289327732 everywhere, shown on 13,569 intervals with a minimum certified slack of 19.2.
- The exact margin at u is 3329059832501475297/3125000000000000.

[`100a/controls_multi.py`](100a/controls_multi.py) checks that each of the following corrupted certificates is rejected:
- the floor raised by 3000;
- u lowered by 10⁻⁹;
- one degree-3 weight changed by +1;
- one move's correspondence permuted.

The full output is in [`100a/results_log_mil2026.txt`](100a/results_log_mil2026.txt).

## 1b: [Bal2026] `0.380855628331948071*`

The same [`1b/replay_1b.py`](1b/replay_1b.py) was run on `heights_9633792_D1e18_u64.bin.gz` from [BalAlperen/erdos36-c1b-upper-bound @ `c01de37`](https://github.com/BalAlperen/erdos36-c1b-upper-bound/tree/c01de37eaa8158f64f3848367ac3edf7e42af2c5), with uncompressed SHA-256 `d8b6942b…9ada3f35`.

**Result: PASS.** The maximum is T = 1834541952689647333175603105065071528065754, at k = +3,609,488, and the bound is 2T/(N D²) = 43679570302134460313704835834882655430137/114688000000000000000000000000000000000000. Both match the claim exactly. A mass-moving control changes the maximum. The full output is in [`1b/results_log_bal2026.txt`](1b/results_log_bal2026.txt).
## Erdős problem 872: the primitive-set saturation game, L(n) and S(n) for n ≤ 80

This is a replay of [teorth/erdosproblems#708](https://github.com/teorth/erdosproblems/issues/708). [`erdos872/game872.c`](erdos872/game872.c) is a separately written exact solver, and [`erdos872/brute872.py`](erdos872/brute872.py) is a plain minimax with no reductions.

**Rules.** Players alternately pick an integer from {2,…,n} that keeps the chosen set primitive. The value of the game is the number of moves until the set is maximal. Prolonger maximises it and Shortener minimises it. L(n) is the value when Prolonger moves first, and S(n) when Shortener moves first.

**Solver.** The state is the set A of integers that are still legal. The search is fail-soft alpha-beta with a fixed-size, always-replace table of [lo, hi] bounds, keyed by A and the side to move.

**The one reduction it uses.** Let I ⊆ A be the legal integers that are comparable to no other legal integer. Each such move removes only itself, and every element of I will eventually be played. A player who wants to keep the value can answer any I-move with another I-move. So removing two elements of I changes the value by exactly 2, and the solver removes 2⌊|I|/2⌋ of them.

**Checks.**
- The solver agrees with `brute872.py` for every n ≤ 22.
- With a 2^22-entry table instead of 2^27, it gives identical values for every n ≤ 80. So overwriting table entries does not affect the results.

**Result.** For n = 1,…,75 the values agree with every term published in #708, for both L and S. The solver also gives n = 76,…,80, in 37 seconds in total:

| n | 76 | 77 | 78 | 79 | 80 |
|---|---|---|---|---|---|
| L(n) | 30 | 30 | 30 | 31 | 31 |
| S(n) | 23 | 23 | 23 | 24 | 24 |

All values are in [`erdos872/values_n1_80.txt`](erdos872/values_n1_80.txt).
## 1a: Sidon autocorrelation, [VH2026c] `1.502664613363157*` and [Lin2026] `1.502664613357246*`

The reduction is the same as for 1d. For f = a_i ≥ 0 on N equal cells of [−1/4, 1/4], the bound is max f∗f / (∫f)² = 2N·max_m c_m / S², where c_m = Σ a_i a_{m−i}.

Each certificate was replayed by both of the methods below. For each certificate, the method listed first differs from every method its submitter used: [VH2026c] used an NTT and FLINT, and [Lin2026] used an NTT and GMP Kronecker.
- **GMP Kronecker substitution**, with [`1d/replay_1d.py`](1d/replay_1d.py). Since f ≥ 0 here, max |c| = max c.
- **FLINT `fmpz_poly` squaring**, with [`1a/replay_1a_flint.py`](1a/replay_1a_flint.py).

| | [VH2026c] (`ba82a66e…5051e6`) | [Lin2026] (`e48427f4…c8ec9`) |
|---|---|---|
| S | 5101316922406401 | 5743572248036459456 |
| max c_m, lag | 9323237873351577058921940 at 3,464,135 | 11818608087513202412813562564852 at 73,535 |
| exact bound | 39104493905150013064544528629760 / 26023434342829914681000605772801 | 12102254681613519270721088066408448 / 8053862834085592906083711784163041 |

**Result: PASS for both certificates, by both methods.** Every value in the table matches the claim exactly. The output is in [`1a/results_log.txt`](1a/results_log.txt).

Also [Bal2026b] (`1.502664613353559*`, proposed in teorth/optimizationproblems#671; `heights_4194304.i64le.gz` at [BalAlperen/c1a-upper-bound @ `3be301e`](https://github.com/BalAlperen/c1a-upper-bound/tree/3be301efa761995bafaf48f16ece17a89e31b926), SHA-256 `2229e98a…bac64`): both methods give max c_m = 377362224315257687409370027911673 at lag 1,794,104, S = 45897933469928749082 and the bound 791385943447191289665935172775020855296 / 526655074202501425277981056443328960681, exactly as claimed — **PASS** ([`1a/results_log_bal2026b.txt`](1a/results_log_bal2026b.txt)).
## IEANTN #369: BKLNW Table 15, row `b = log 1e10`

[`ieantn369/bklnw_table15.c`](ieantn369/bklnw_table15.c) checks the Table 15 bounds against θ(x) on (e^b, 1.6·10¹¹], in both directions:
- lower bound: x(1 − M_k/log^k x) ≤ θ(x);
- upper bound: θ(x) ≤ x(1 + M_k/log^k x).

It covers all 13 rows with e^b < 1.6·10¹¹, for k = 1,…,5.

How it computes θ:
- θ is accumulated over a segmented sieve, using Kahan-compensated double sums of `log p`.
- A rigorous error bound is reported alongside: N·ulp(log) plus the Kahan error, which comes to 7.3·10⁻⁵ at 1.6·10¹¹.
- [`ieantn369/test_theta.py`](ieantn369/test_theta.py) checks θ(10⁷) against an `fsum` sieve.

The extremes are evaluated as follows:
- **Lower side:** at x → p⁻ for every prime p, where θ = θ(p) − log p.
- **Upper side:** at x = p, and at x → e^b⁺.

**Result**, over 6,463,533,937 primes. The output is in [`ieantn369/results_1.6e11.txt`](ieantn369/results_1.6e11.txt).

- **The only failure is the one in #369.** θ(11467849447⁻) = 11467662364.529177, and the lower-side quantity there is (x − θ)·log x / x → 3.778700056·10⁻⁴, which is above M₁ = 3.7787·10⁻⁴ by 5.6·10⁻¹². The error bound moves that quantity by at most about 10⁻¹⁴, so this is a genuine failure.
- **Everything else holds.** Every other row, k and side holds on its range, with the smallest positive slack 6.3·10⁻¹⁰.
- **The proposed fix works.** 3.7788·10⁻⁴ holds for the `log 1e10` row on (10¹⁰, 1.6·10¹¹], with slack about 10⁻⁸.
- **The second miss lies outside its row's range.** Just below the prime 19035709163, the quantity is 2.67746·10⁻⁴, above 2.6773·10⁻⁴. That point is outside the `b = log 19035709163` row's range, as #369 says.
## AI disclosure

GitHub Copilot, an AI agent, wrote and ran the code under the direction of the repository owner, who reviewed it.