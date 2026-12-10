"""Negative controls for replay_c100_multi.py: each corrupted certificate
must be rejected.  usage: controls_multi.py certificate.json T"""
import copy
import json
import os
import subprocess
import sys
import tempfile
from fractions import Fraction

src = json.load(open(sys.argv[1]))
T = sys.argv[2]


def run(c):
    fd, p = tempfile.mkstemp(suffix=".json")
    with os.fdopen(fd, "w") as f:
        json.dump(c, f)
    out = subprocess.run([sys.executable, "replay_c100_multi.py", p, T], capture_output=True, text=True)
    os.remove(p)
    return out.returncode == 0 and "PASS" in out.stdout, (out.stdout + out.stderr).strip().splitlines()[-1]


def mutate_floor(c):
    c["floor"] = c["floor"] + 3000


def mutate_u(c):
    u = Fraction(c["upper_bound"]) - Fraction(1, 10**9)
    c["upper_bound"] = f"{u.numerator}/{u.denominator}"


def mutate_triple(c):
    t = next(t for t in c["patches"][0]["terms"] if bin(t[0]).count("1") == 3)
    t[1] += 1


def mutate_move(c):
    mv = c["patches"][0]["moves"][0]["map"]
    mv[0][1], mv[1][1] = mv[1][1], mv[0][1]


for name, f in [("floor raised by 3000", mutate_floor), ("u lowered by 1e-9", mutate_u),
                ("one degree-3 weight +1", mutate_triple), ("move correspondence permuted", mutate_move)]:
    c = copy.deepcopy(src)
    f(c)
    ok, last = run(c)
    assert not ok, f"FAIL: {name} accepted"
    print(f"OK   rejected: {name}  ({last[:90]})")
print("all controls rejected")
