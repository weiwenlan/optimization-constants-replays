# Independent replays for Tao's optimization constants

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
## AI disclosure

GitHub Copilot, an AI agent, wrote and ran the code under the direction of the repository owner, who reviewed it.