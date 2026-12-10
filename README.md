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

## AI disclosure

GitHub Copilot, an AI agent, wrote and ran the code under the direction of the repository owner, who reviewed it.