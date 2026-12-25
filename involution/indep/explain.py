"""explain one leaf of a dumped sub-instance: verdict of each of my rules, and the engine's leaf sets per flag.
usage: explain.py <instance.pkl> "<types tuple>" "<states tuple>" """
import sys, os, pickle, ast
import c_search as CS, instfile as IF
from core import NAMES, psd_rank_int, graph_ok
n, bl, sel = pickle.load(open(sys.argv[1], 'rb')); ctx = CS.Ctx(n, bl); I, fs = ctx.inst(sel); m = len(sel)
typ, states = ast.literal_eval(sys.argv[2]), ast.literal_eval(sys.argv[3])
s2 = [(o, typ[o]) for o in range(m)]; it = iter(states); st = {(a, b): next(it) for a in range(m) for b in range(a + 1, m)}
print("cube", n, "block", bl, "file orbits", [o for o, t in sel], "reps", I.orbits, "residual bounds", I.Q.res)
print("graph rule:", graph_ok(I.masks(s2, st), 14))
print("pair rule:", all(st[(a, b)] in I.pair_states(a, typ[a], b, typ[b]) for a in range(m) for b in range(a + 1, m)))
for nm in NAMES:
    print(f"  {nm}: Schur {m}x{m} (psd, rank) = {psd_rank_int(I.schur(nm, s2, st))}, bound {I.Q.res[nm]};  sub-ranks of leading blocks:",
          [psd_rank_int(I.schur(nm, s2[:d], st)) for d in range(1, m + 1)])
path = os.path.join(CS.HERE, 'work', f'explain_{os.getpid()}.txt'); IF.write_sub(ctx.F, path, fs)
for b in CS.BINS:
    for fl in (0, 3, 16):
        info, L = CS.engine_leaves(b, path, m, fl); print(os.path.basename(b), "flags", fl, "leaves", len(L), "contains this leaf:", (typ, states) in L, "levels", info['levels'])
os.remove(path)
