"""Cross-check theta(x) from bklnw against an exact-rational-free fsum sieve."""
import math
import subprocess
import sys

N = int(float(sys.argv[1]))
s = bytearray([1]) * (N + 1)
s[0] = s[1] = 0
for i in range(2, int(N ** 0.5) + 1):
    if s[i]:
        s[i * i::i] = bytearray(len(s[i * i::i]))
th = math.fsum(math.log(i) for i in range(N + 1) if s[i])
out = subprocess.run(["./bklnw", str(N)], capture_output=True, text=True).stdout.splitlines()[0]
print(out)
print(f"python fsum theta({N}) = {th:.6f}, primes = {sum(s)}")
c = float(out.split("theta(XMAX)=")[1].split()[0])
assert abs(c - th) < 1e-5, (c, th)
print("theta agrees")
