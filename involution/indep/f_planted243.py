"""Part F: the engine on the REAL srg(243,22,1,2) with central involution x -> -x, instance file written by MY OWN exporter (core.Known
tables; only the file layout is taken from the project).  Known part = 0, 22 labels, lines 1 and 2 (63 vertices); m unknown
orbits with the real type plus decoys.  The engine must report the real sub-structure as a leaf, and its leaf set is compared with
my exhaustive search (rule set W).  Residual bounds are large here (36/25/36/25), so this tests reading of the tables, the graph
rule and the pair rule on a real graph, not the rank-tight look-ahead.   usage: f_planted243.py <ncases> [seed]"""
import sys, os, random, time
import graphs_real as GR, instfile as IF
from core import Model, Known, Inst, NAMES, STATES, unknown_reps
HERE = os.path.dirname(os.path.abspath(__file__))
BINS = [b for b in os.environ.get('CINVBINS', os.path.join(HERE, 'cinv_v5') + ',' + os.path.join(HERE, 'cinv_v3')).split(',') if b]

def write_instance(Q, orbit_types, path, nb):
    mo = Q.mo; nk = len(Q.KV); r, s, cr, cs = mo.r, mo.s, mo.cr, mo.cs
    loopd = {'pr': 2 - 2 * s - 4 * cr, 'ps': -2 + 2 * r + 4 * cs, 'mr': -2 - 2 * s, 'ms': 2 * r + 2}     # not used (no loops), must be present
    out = [f"{nk} {len(orbit_types)} {nb} 1 2 {mo.k} {Q.res['ps']} {Q.res['ms']}", " ".join(map(str, Q.sigk))]
    for x in Q.KV: out.append(" ".join(str(int(y in Q.nbr[x])) for y in Q.KV))
    for nm in IF.FILE_SPACES:
        d1 = loopd[nm] * Q.L[nm]; assert d1 == int(d1)
        out.append(f"{Q.dg[nm]} {int(d1)} {' '.join(map(str, Q.off[nm]))} {Q.B00[nm]}"); out.append(" ".join(map(str, Q.B0[nm])))
        for row in Q.B[nm]: out.append(" ".join(map(str, row)))
    for tl in orbit_types:
        out.append(f"0 {len(tl)}")
        for nbt in tl: ti = Q.tidx(nbt); out.append(f"{len(ti)} " + " ".join(map(str, ti)))
    open(path, "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    ncases = int(sys.argv[1]); rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    mo, nbr, neg = GR.to_pairs_model(*GR.golay243())
    KV = [x for x in mo.names if x == 0 or isinstance(x, int) or x[0] <= 2]; KS = set(KV)
    Q = Known(mo, KV, {x: nbr[x] & KS for x in KV}); reps = unknown_reps(mo, KS); real = {w: frozenset(nbr[w] & KS) for w in reps}
    lines = [x for x in KV if not isinstance(x, int)]
    path = os.path.join(HERE, 'work', f'p243_{os.getpid()}.txt'); tot = dict(cases=0, real_found=0, equal=0, leaves=0, runs=0)
    for case in range(ncases):
        m = rng.choice([3, 3, 4]); ws = rng.sample(reps, m); nd = rng.choice([1, 2, 3]); types = []; pos = []
        for w in ws:
            tl = {real[w]}
            while len(tl) < nd + 1:
                nbt = set(real[w]); out_ = rng.choice(sorted((x for x in nbt if not isinstance(x, int)), key=str)); nbt.discard(out_); nbt.add(rng.choice(lines))
                if rng.random() < 0.3: nbt.discard(rng.choice(sorted(nbt, key=str)))
                tl.add(frozenset(nbt))
            tl = sorted(tl, key=lambda t: sorted(map(str, t))); rng.shuffle(tl); types.append(tl); pos.append(tl.index(real[w]))
        I = Inst(Q, ws, types); t0 = time.time(); LW = I.search_fc('W')[1]
        truth = (tuple(pos), tuple(int(ws[b] in nbr[ws[a]]) + 2 * int(mo.sig(ws[b]) in nbr[ws[a]]) for a in range(m) for b in range(a + 1, m)))
        assert truth in LW, "my own search loses the real graph"
        write_instance(Q, types, path, m); ok_real = ok_eq = True; n = 0
        for b in BINS:
            for fl in (0, 3, 16):
                info, sols = IF.run(b, path, tmax=300, flags=fl); L = set(IF.canon_solution(s_, m) for s_ in sols); n += 1
                assert info['complete'] == '1'
                ok_real &= truth in L; ok_eq &= (L == LW)
                if truth not in L: print(f"DANGEROUS case {case}: {os.path.basename(b)} flags {fl} does not report the real graph", flush=True)
                elif L != LW: print(f"case {case}: {os.path.basename(b)} flags {fl}: engine {len(L)} leaves, mine {len(LW)} (engine-mine {len(L-LW)}, mine-engine {len(LW-L)})", flush=True)
        print(f'case {case} m {m} decoys {nd} leaves {len(LW)} {time.time()-t0:.0f}s', flush=True)
        tot['cases'] += 1; tot['real_found'] += ok_real; tot['equal'] += ok_eq; tot['leaves'] += len(LW); tot['runs'] += n
    os.remove(path); print("planted srg(243,22,1,2):", tot, "binaries", [os.path.basename(b) for b in BINS])
