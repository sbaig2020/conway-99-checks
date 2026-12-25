"""Cube files for the case splits (literal syntax of UNITS in f7.py / f7b.py). No symmetry is used unless 'break' is given.
usage: fcases.py f5            -> 16 cubes: neighbour of X = {1,3} in quad(2,3) x neighbour of X in quad(2,4)
       fcases.py f4 DEPTH [break]  -> bijections quad(0,1)-quad(2,3) [, quad(0,2)-quad(1,3) [, quad(0,3)-quad(1,2)]] (lines 0-based);
                                      break: only bijections with {1,3} -> {5,7}"""
import sys, itertools
Q = lambda s, t: [(a, b) for a in (2*s+1, 2*s+2) for b in (2*t+1, 2*t+2)]
e = lambda p, q: f"{p[0]},{p[1]}-{q[0]},{q[1]}"
if sys.argv[1] == "f5":
    for p in Q(2, 3):
        for q in Q(2, 4): print(e((1, 3), p), e((1, 3), q))
else:
    depth, brk = int(sys.argv[2]), "break" in sys.argv; lv = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))][:depth]
    opts = [[" ".join(e(Q(*a)[i], Q(*b)[pi[i]]) for i in range(4)) for pi in itertools.permutations(range(4)) if not (brk and n == 0 and pi[0] != 0)] for n, (a, b) in enumerate(lv)]
    for c in itertools.product(*opts): print(" ".join(c))
