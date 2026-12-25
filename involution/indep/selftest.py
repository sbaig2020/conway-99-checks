"""self-test of core.psd_rank / psd_rank_int against the definition by principal minors (PSD <=> all principal minors >= 0;
rank of a PSD matrix = largest order of a nonzero principal minor)."""
import random, itertools
from fractions import Fraction as Fr
from core import psd_rank, psd_rank_int

def det(M):
    n = len(M)
    if n == 0: return 1
    if n == 1: return M[0][0]
    return sum((-1) ** j * M[0][j] * det([row[:j] + row[j+1:] for row in M[1:]]) for j in range(n) if M[0][j])

def by_minors(M):
    n = len(M); rank = 0
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            d = det([[M[i][j] for j in S] for i in S])
            if d < 0: return False, None
            if d > 0: rank = r
    return True, rank

rng = random.Random(11); bad = 0; cnt = {True: 0, False: 0}
for _ in range(6000):
    n = rng.randint(1, 5); r = rng.randint(0, n)
    V = [[rng.randint(-3, 3) for _ in range(r)] for _ in range(n)]
    M = [[sum(a * b for a, b in zip(V[i], V[j])) for j in range(n)] for i in range(n)]
    if rng.random() < 0.5:
        i, j = rng.randrange(n), rng.randrange(n); d = rng.choice([-2, -1, 1, 2]); M[i][j] += d
        if i != j: M[j][i] += d
    a, b, c = by_minors(M), psd_rank(M), psd_rank_int(M)
    bad += (a != b) + (a != c); cnt[a[0]] += 1
print("psd_rank / psd_rank_int vs principal minors: mismatches", bad, "on", sum(cnt.values()), "matrices", cnt)
assert bad == 0
