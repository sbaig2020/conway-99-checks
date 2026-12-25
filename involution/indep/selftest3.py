"""negative control of the comparison harness: an engine run with one rank bound lowered by 1 (header edited) or with one type
removed from the file MUST show up as missing S-leaves."""
import sys, os, random
import c_search as CS, instfile as IF
ctx = CS.Ctx(0, 3); rng = random.Random(8); path = os.path.join(CS.HERE, 'work', 'neg.txt'); det = [0, 0, 0, 0]
for case in range(6):
    orbs = rng.sample(range(10), 4); sel = [(o, sorted(rng.sample(range(len(ctx.types[o])), 30))) for o in orbs]
    I, fs = ctx.inst(sel); LW = I.search_fc('W')[1]; LS = CS.S_filter(I, LW)
    if not LS: continue
    IF.write_sub(ctx.F, path, fs); info, L = CS.engine_leaves(CS.BINS[0], path, 4, 0); assert LS <= L == LW
    # (1) tight: ps bound 4 -> 3
    lines = open(path).read().split("\n"); h = lines[0].split(); h[6] = str(int(h[6]) - 1); lines[0] = " ".join(h); open(path, "w").write("\n".join(lines))
    info, L1 = CS.engine_leaves(CS.BINS[0], path, 4, 0); det[0] += 1; det[1] += bool(LS - L1)
    # (2) drop a type that occurs in an S-leaf from the file (indices of later types shift: compare by content)
    leaf = sorted(LS)[0]; o0 = 0; t0 = leaf[0][0]
    fs2 = [(o, [t for i, t in enumerate(tl) if not (n == o0 and i == t0)]) for n, (o, tl) in enumerate(fs)]
    IF.write_sub(ctx.F, path, fs2); info, L2 = CS.engine_leaves(CS.BINS[0], path, 4, 0)
    L2 = {((ty[0] + (ty[0] >= t0),) + ty[1:], st) for ty, st in L2}
    det[2] += 1; det[3] += bool(LS - L2)
os.remove(path)
print(f"harness negative control: lowered bound detected {det[1]}/{det[0]}, removed type detected {det[3]}/{det[2]}")
