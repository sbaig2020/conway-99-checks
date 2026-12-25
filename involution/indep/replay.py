"""replay the random choices of a c_search.py 'deep' run up to one case and dump that sub-instance (no searches are run).
usage: replay.py <seed> <ncases> <target cube> <target case> <outfile.pkl> <cube:block> ...   (same CTPRE as the run)"""
import sys, os, pickle, random
import c_search as CS
seed, ncases, tc, tk, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rng = random.Random(seed)
for n, bl in [tuple(map(int, x.split(":"))) for x in sys.argv[6:]]:
    ctx = CS.Ctx(n, bl); nb = ctx.F['hdr'][2]
    for case in range(ncases):
        m = rng.choice([5, 5, 6])
        orbs = rng.sample(range(nb), m) if rng.random() < 0.7 else rng.sample(range(len(ctx.rep)), m)
        pre = orbs[:3]; tp = rng.choice(CS.TPRE); seeds = CS.descents(ctx, pre, rng, 2, 30); sel = []
        for d, o in enumerate(pre):
            tl = set(sd[d] for sd in seeds)
            while len(tl) < tp: tl.add(rng.randrange(len(ctx.types[o])))
            sel.append((o, sorted(tl)))
        for o in orbs[3:]: sel.append((o, list(range(len(ctx.types[o])))))
        rng.shuffle(sel)
        if (n, case) == (tc, tk):
            pickle.dump((n, bl, sel), open(out, 'wb')); print("dumped", n, bl, [o for o, t in sel], [len(t) for o, t in sel]); sys.exit()
