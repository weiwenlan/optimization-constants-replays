"""Independent replay of multi-probe C_100 certificates (patches with
denominators, congruent occupancy-pattern moves, auxiliary probes), e.g.
[Mil2026].  Written from the proof description; reuses only this
repository's own exact geometry from replay_c100.py.

Per patch: points (a,b,c,e)/den; score(M) = sum_{s subset M} c_s
  + sum_moves [ g(M restricted to L) - g(M restricted to R) ],
with L, R the two ordered sides of the move's correspondence and g the
tabulated weights (bit t of the word = occupancy of the t-th listed vertex).
Checks:
  * unit triangles from coordinates; B = sum over patches of the maximum
    score over triangle-free masks (subset-sum transform + direct spot checks);
  * every move's two sides have identical pairwise distance matrices;
  * every congruence class (O(2) x R^2, across all patches) of subsets of
    size >= 3 has total weight 0;
  * H(t) = sum_r w_r J0(r t) >= a on [0, T] by Arb endpoint values and the
    linear-interpolation remainder M h^2 / 8 with a local bound
    |J0''(x)| <= min(1/2, x^-1/2 + 1/x), and on [T, oo) by |J0(x)| <= x^-1/2;
  * the exact density inequality at u.
usage: replay_c100_multi.py certificate.json [T]"""
import json
import random
import sys
import time
from fractions import Fraction as Q
from itertools import combinations

import numpy as np
from flint import arb, ctx

import replay_c100 as rc

ctx.prec = 128
t0 = time.time()
cert = json.load(open(sys.argv[1]))
T = int(sys.argv[2]) if len(sys.argv) > 2 else 16384
u = Q(cert["upper_bound"])
a = int(cert["floor"] if "floor" in cert else cert["spectral_floor"])
assert u > 0

Btot = Ktot = 0
pair_w = {}
classes = {}
for pi, patch in enumerate(cert["patches"]):
    den = Q(patch.get("den", 1))
    pts = [tuple(x / den for x in rc.point(*map(Q, p))) for p in patch["points"]]
    n = len(pts)
    D, tris, canon = rc.geometry(pts)
    terms = [(int(m), int(c)) for m, c in patch["terms"]]
    moves = patch.get("moves", [])
    assert all(0 < m < 1 << n for m, c in terms if c)
    budget = sum(abs(c) for _, c in terms) + 2 * sum(max((abs(w) for _, w in mv["weights"]), default=0) for mv in moves)
    assert budget < 2**62
    for m, c in terms:
        if not c:
            continue
        S = rc.bits(m, n)
        if len(S) == 1:
            Ktot += c
        elif len(S) == 2:
            d2 = D[S[0]][S[1]]
            pair_w[d2] = pair_w.get(d2, 0) + c
        else:
            k = canon(S)
            classes[k] = classes.get(k, 0) + c
    # finite maximum
    g = np.zeros(1 << n, dtype=np.int64)
    for m, c in terms:
        g[m] += c
    for i in range(n):
        g = g.reshape(-1, 2, 1 << i)
        g[:, 1, :] += g[:, 0, :]
        g = g.reshape(-1)
    idx = np.arange(1 << n, dtype=np.int64)
    ok = np.ones(1 << n, dtype=bool)
    for tr in tris:
        tm = sum(1 << v for v in tr)
        ok &= (idx & tm) != tm
    adm = np.flatnonzero(ok)
    val = g[adm].copy()
    movetab = []
    for mv in moves:
        L, R = zip(*mv["map"])
        assert len(set(L)) == len(L) == len(set(R))
        assert all(D[L[i]][L[j]] == D[R[i]][R[j]] for i, j in combinations(range(len(L)), 2)), "non-isometric move"
        w = np.zeros(1 << len(L), dtype=np.int64)
        seen = set()
        for k, v in mv["weights"]:
            assert 0 <= k < len(w) and k not in seen
            seen.add(k)
            w[k] = v
        wl = np.zeros(len(adm), dtype=np.int64)
        wr = np.zeros(len(adm), dtype=np.int64)
        for t, (l, r) in enumerate(zip(L, R)):
            wl |= ((adm >> l) & 1) << t
            wr |= ((adm >> r) & 1) << t
        val += w[wl] - w[wr]
        movetab.append((L, R, dict(mv["weights"])))
    B = int(val.max())
    Mstar = int(adm[val.argmax()])

    def score(M):
        s = sum(c for m, c in terms if m & M == m)
        for L, R, wd in movetab:
            wl = sum(((M >> l) & 1) << t for t, l in enumerate(L))
            wr = sum(((M >> r) & 1) << t for t, r in enumerate(R))
            s += wd.get(wl, 0) - wd.get(wr, 0)
        return s

    rng = random.Random(pi)
    for M in [Mstar] + [int(x) for x in rng.sample(list(adm), min(100, len(adm)))]:
        j = np.searchsorted(adm, M)
        assert score(M) == val[j]
    Btot += B
    print(f"patch {pi}: n={n} den={den} triangles={len(tris)} admissible={len(adm)} "
          f"terms={len(terms)} moves={len(moves)} max={B}", flush=True)

bad = [k for k, v in classes.items() if v]
assert not bad, f"{len(bad)} congruence classes with nonzero total"
pair_w = {k: w for k, w in pair_w.items() if w}
H0 = sum(pair_w.values())
print(f"B={Btot} K={Ktot} H(0)={H0} radii={len(pair_w)} higher classes={len(classes)} (all 0)  ({time.time() - t0:.0f}s)", flush=True)

# ---- spectral floor ----------------------------------------------------
rad = [(rc.radius_arb(d2), w) for d2, w in pair_w.items()]
aa = arb(a)


def j2bound(x):            # sup |J0''| on [x, oo), x an arb lower endpoint
    xl = x.lower()
    if xl < 1:
        return arb(1) / 2
    xs = arb(xl)
    b = 1 / xs.sqrt() + 1 / xs
    return b if b < arb(1) / 2 else arb(1) / 2


cache = {}


def Hat(t):
    if t not in cache:
        ta = arb(t.numerator) / t.denominator
        cache[t] = sum((r * ta).bessel_j(0) * w for r, w in rad)
    return cache[t]


stack = [(Q(0), Q(T))]
count, worst = 0, None
while stack:
    lo, hi = stack.pop()
    h = hi - lo
    la = arb(lo.numerator) / lo.denominator
    M = sum(abs(w) * r * r * j2bound(r * la) for r, w in rad)
    ha = arb(h.numerator) / h.denominator
    hl, hh = Hat(lo), Hat(hi)
    lb = (hl if hl < hh else hh) - M * ha * ha / 8
    if lb >= aa:
        count += 1
        gap = (lb - aa).lower()
        worst = gap if worst is None or gap < worst else worst
    else:
        assert not (hl < aa) and not (hh < aa), f"H({float(lo)}) below the floor"
        assert h > Q(1, 2**40), "bisection too deep"
        mid = (lo + hi) / 2
        stack += [(lo, mid), (mid, hi)]
J0, J1 = arb(1).bessel_j(0), arb(1).bessel_j(1)
assert arb(5) / 4 * J0 * J0 + (J0 / 2 - J1) ** 2 < 1
assert all(r * T >= 1 for r, _ in rad)
tail = sum(abs(w) / (r * T).sqrt() for r, w in rad)
assert tail <= -aa, "tail bound fails"
print(f"H(t) >= {a} on [0,{T}] in {count} intervals (min slack {float(worst.mid()):.6g}); "
      f"tail {float(tail.mid()):.6g} <= {-a}  ({time.time() - t0:.0f}s)")

# ---- density inequality --------------------------------------------------
assert H0 - a > 0 and Ktot + a + u * (H0 - a) > 0
margin = u * (Ktot + a + u * (H0 - a)) - Btot
assert margin >= 0
print(f"density margin at u={u}: {margin} (~{float(margin):.6f})  PASS")
