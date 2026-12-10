"""Independent exact replay of a step-function upper bound for C_1b
(Erdos minimum overlap), written from the constant page's definition.

f = q_i / D on N equal cells of [-1, 1] (width h = 2/N), g = 1 - f on [-1,1],
both zero outside.  For a shift by k cells,
    I(k h) = h/D^2 * T(k),   T(k) = sum_i q_i (D - q_{i-k}) over 0 <= i-k < N,
and I is affine between consecutive grid shifts, so
    sup_{x in [-2,2]} I(x) = 2/(N D^2) * max_{|k| < N} T(k).
The full autocorrelation sum_i q_i q_{i-k} is computed exactly with FLINT
(fmpz_poly multiplication), independently of the submitters' NTT code;
the maximiser and its neighbours are re-summed directly with Python ints.

usage: replay_1b.py heights.bin.gz N D [expected_T expected_k]"""
import gzip
import hashlib
import sys
import time
from fractions import Fraction

import numpy as np
from flint import fmpz_poly

path, N, D = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
expT = int(sys.argv[4]) if len(sys.argv) > 4 else None
expk = int(sys.argv[5]) if len(sys.argv) > 5 else None
t0 = time.time()
raw = gzip.open(path).read()
print("raw sha256", hashlib.sha256(raw).hexdigest())
arr = np.frombuffer(raw, dtype="<u8")
assert len(arr) == N, len(arr)
q = [int(v) for v in arr]


def replay(q, label=""):
    assert all(0 <= v <= D for v in q), "height out of range"
    S = sum(q)
    assert 2 * S == N * D, f"mass {Fraction(2 * S, N * D)} != 1"
    P = fmpz_poly(q)
    Qr = fmpz_poly(q[::-1])
    C = (P * Qr).coeffs()            # C[m] = sum_i q_i q_{i-(m-N+1)}
    C += [0] * (2 * N - 1 - len(C))
    pre = [0] * (N + 1)
    for i, v in enumerate(q):
        pre[i + 1] = pre[i] + v
    best, bk = -1, None
    for m in range(2 * N - 1):
        k = m - (N - 1)
        Sk = (pre[N] - pre[k]) if k >= 0 else pre[N + k]
        T = D * Sk - int(C[m])
        if T > best:
            best, bk = T, k
    print(f"{label}max T = {best} at k = {bk}  ({time.time() - t0:.0f}s)")
    return best, bk


T, k = replay(q)


def direct(k):
    lo, hi = max(0, k), min(N, N + k)
    return sum(q[i] * (D - q[i - k]) for i in range(lo, hi))


for kk in (k - 8, k - 1, k, k + 1, k + 8):
    print(f"direct T({kk}) = {direct(kk)}")
assert direct(k) == T
val = Fraction(2 * T, N * D * D)
print("bound 2T/(N D^2) =", val.numerator, "/", val.denominator)
print("decimal", f"{val.numerator * 10**30 // val.denominator}")
if expT is not None:
    assert T == expT and k == expk, "mismatch with the claimed certificate"
    print("MATCHES the claimed T and k")

# negative control: move 10^9 units of mass between two cells next to the
# maximiser's support; the exact maximum must change
c = q[:]
i0 = next(i for i in range(N // 2, N - 3)
          if 10**9 <= c[i] <= D - 10**9 and 10**9 <= c[i + 3] <= D - 10**9)
c[i0] += 10**9
c[i0 + 3] -= 10**9
T2, _ = replay(c, "control: ")
assert T2 != T
print("control changed the maximum as expected")
