"""Independent exact replay of a step-function upper bound for C_1d (signed
third autocorrelation), from the constant page's definition.

f = v_i on N equal cells of [-1/4, 1/4] (width h = 1/(2N)).  f*f is piecewise
linear with knots at multiples of h, and at the knot m h it equals h c_m with
c_m = sum_i v_i v_{m-i}.  So
    max_t |f*f| / (int f)^2 = max_m |c_m| / (h S^2) = 2N max_m |c_m| / S^2.
The convolution is computed by Kronecker substitution with one GMP integer
multiplication (gmpy2), not by an NTT and not by FLINT polynomial
arithmetic: v is shifted to u = v - a >= 0 (a = min v), u*u is packed and
unpacked in fixed-width slots, and c_m = (u*u)_m + 2a W_m + a^2 n_m, with W_m
the sum of u over the window of m and n_m its length.
usage: replay_1d.py cert.i64le.gz N [expected_abs_c expected_m]"""
import gzip
import hashlib
import sys
import time
from fractions import Fraction

import gmpy2
import numpy as np

t0 = time.time()
path, N = sys.argv[1], int(sys.argv[2])
expc = int(sys.argv[3]) if len(sys.argv) > 3 else None
expm = int(sys.argv[4]) if len(sys.argv) > 4 else None
gz = open(path, "rb").read()
print("file sha256", hashlib.sha256(gz).hexdigest())
v = np.frombuffer(gzip.decompress(gz), dtype="<i8")
assert len(v) == N


def conv_max(v):
    a = int(v.min())
    u = (v - np.int64(a)).astype(np.uint64)
    umax = int(u.max())
    assert umax < 2**63
    slot = (2 * umax.bit_length() + N.bit_length() + 1 + 7) // 8   # bytes per coefficient
    buf = np.zeros((N, slot), dtype=np.uint8)
    buf[:, :8] = u.view(np.uint8).reshape(N, 8)
    U = gmpy2.mpz(int.from_bytes(buf.tobytes(), "little"))
    P = U * U
    print(f"  GMP product of {U.bit_length()}-bit integers ({time.time() - t0:.0f}s)", flush=True)
    raw = int(P).to_bytes((2 * N) * slot, "little")
    rows = np.frombuffer(raw, dtype=np.uint8)[:(2 * N - 1) * slot].reshape(2 * N - 1, slot)
    cs = [0]
    for x in u.tolist():
        cs.append(cs[-1] + x)
    best, bm = -1, None
    for m in range(2 * N - 1):
        lo, hi = max(0, m - N + 1), min(N - 1, m)
        uu = int.from_bytes(rows[m].tobytes(), "little")
        c = uu + 2 * a * (cs[hi + 1] - cs[lo]) + a * a * (hi - lo + 1)
        ac = abs(c)
        if ac > best:
            best, bm = ac, m
    return best, bm, a


S = sum(v.tolist())
best, bm, a = conv_max(v)
print(f"S = {S}; min v = {a}; max |c_m| = {best} at m = {bm} ({time.time() - t0:.0f}s)")
direct = sum(int(v[i]) * int(v[bm - i]) for i in range(max(0, bm - N + 1), min(N - 1, bm) + 1))
print("direct c at m:", direct)
assert abs(direct) == best
val = Fraction(2 * N * best, S * S)
print("bound = 2N max|c| / S^2 =", val.numerator, "/", val.denominator)
print("decimal", val.numerator * 10**24 // val.denominator)
if expc is not None:
    assert best == expc and bm == expm, "mismatch with the claim"
    print("MATCHES the claimed max |c| and knot")
