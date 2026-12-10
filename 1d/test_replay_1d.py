"""Check replay_1d.py's Kronecker convolution against brute force on small
random signed sequences (run in the same directory as replay_1d.py)."""
import gzip
import subprocess
import sys

import numpy as np

rng = np.random.default_rng(5)
for t in range(4):
    N = int(rng.integers(50, 400))
    v = rng.integers(-2**54, 2**54, size=N, dtype=np.int64)
    if t == 3:
        v = np.abs(v)            # all nonnegative case
    with gzip.open(f"t{t}.gz", "wb") as fh:
        fh.write(v.astype("<i8").tobytes())
    c = [sum(int(v[i]) * int(v[m - i]) for i in range(max(0, m - N + 1), min(N - 1, m) + 1)) for m in range(2 * N - 1)]
    a = [abs(x) for x in c]
    mm = max(range(len(a)), key=lambda k: a[k])
    out = subprocess.run([sys.executable, "replay_1d.py", f"t{t}.gz", str(N), str(a[mm]), str(mm)],
                         capture_output=True, text=True)
    assert "MATCHES" in out.stdout, out.stdout + out.stderr
    print(f"case {t}: N={N} ok")
print("Kronecker convolution matches brute force")
