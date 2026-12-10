"""Exact replay of a nonnegative step-function upper bound for C_1a (or any
autoconvolution-maximum certificate) with FLINT fmpz_poly squaring.

f = a_i on N equal cells of [-1/4,1/4]; f*f is piecewise linear with knots at
multiples of h = 1/(2N) and equals h c_m there, c_m = sum_i a_i a_{m-i}; so
max_t f*f / (int f)^2 = 2N max_m c_m / S^2.  (For a nonnegative f all c_m
are >= 0, so this is also the maximum of |f*f|.)
usage: replay_1a_flint.py cert.i64le.gz N [expected_M expected_lag]"""
import gzip
import hashlib
import sys
import time
from fractions import Fraction

import numpy as np
from flint import fmpz_poly

t0 = time.time()
path, N = sys.argv[1], int(sys.argv[2])
expM = int(sys.argv[3]) if len(sys.argv) > 3 else None
expk = int(sys.argv[4]) if len(sys.argv) > 4 else None
gz = open(path, "rb").read()
print("file sha256", hashlib.sha256(gz).hexdigest())
a = np.frombuffer(gzip.decompress(gz), dtype="<i8")
assert len(a) == N and int(a.min()) >= 0
vals = a.tolist()
S = sum(vals)
c = (fmpz_poly(vals) ** 2).coeffs()
best, bm = -1, None
for m, x in enumerate(c):
    x = int(x)
    if x > best:
        best, bm = x, m
print(f"S = {S}; zeros = {int((a == 0).sum())}; max c_m = {best} at m = {bm} ({time.time() - t0:.0f}s)")
direct = sum(vals[i] * vals[bm - i] for i in range(max(0, bm - N + 1), min(N - 1, bm) + 1))
assert direct == best
print("direct c at m:", direct)
val = Fraction(2 * N * best, S * S)
print("bound = 2N max c / S^2 =", val.numerator, "/", val.denominator)
print("decimal", val.numerator * 10**24 // val.denominator)
if expM is not None:
    assert best == expM and bm == expk, "mismatch with the claim"
    print("MATCHES the claimed maximum and lag")
