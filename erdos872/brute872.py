"""Plain minimax for the Erdos 872 game, no reductions, for small n.
Cross-checks game872.c.  usage: brute872.py n_max"""
import sys
from functools import lru_cache

for n in range(1, int(sys.argv[1]) + 1):
    elems = list(range(2, n + 1))
    comp = {x: frozenset(y for y in elems if x % y == 0 or y % x == 0) for x in elems}

    @lru_cache(None)
    def val(legal, prolonger):
        if not legal:
            return 0
        vals = [1 + val(legal - comp[x], not prolonger) for x in legal]
        return max(vals) if prolonger else min(vals)

    print(n, val(frozenset(elems), True), val(frozenset(elems), False), flush=True)
