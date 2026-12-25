"""Part B: per cube, rebuild the known part, the orbits and the admissible types from cubes14.pkl with core.py and compare with the
instance file the engine receives (file written by the project's cinvpy.cube_export = SHARED code, only used to produce that file).
Dangerous direction: a type admitted here but absent from the file.
usage: b_types.py <outfile> <cube> [<cube> ...]"""
import sys, os, pickle, random, time
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
M3DIR = os.environ.get('M3DIR') or os.path.dirname(HERE)
sys.path.insert(0, M3DIR)
from core import Model, Known, NAMES, STATES, cube_known, known_violation, check_cube_structure, unknown_reps, cube_types
import instfile as IF

K = 14


def file_index_names(mo):
    k = mo.k
    return [0] + list(range(1, k + 1)) + [(1, c) for c in range(3, k + 1)] + [(2, c) for c in range(3, k + 1)]


def load_cube(n):
    cl = pickle.load(open(os.path.join(M3DIR, 'runs_gram', 'cubes14.pkl'), 'rb'))
    return cl[n]


def my_known(n):
    part, M, Psi, stab = load_cube(n)
    mo = Model(K)
    KV, nbr = cube_known(mo, M, Psi)
    return mo, KV, nbr, part


def export_file(n, bl, path):
    import cinvpy                                              # shared code: produces the engine's input
    Qa, T, part = cinvpy.cube_base(n)
    cinvpy.cube_export(Qa, T, bl, path)


def compare(n, path, rng, log):
    t0 = time.time()
    mo, KV, nbr, part = my_known(n)
    check_cube_structure(mo, KV, nbr)
    assert known_violation(mo, KV, nbr) is None
    Q = Known(mo, KV, nbr)
    assert Q.psd and min(Q.res.values()) >= 0
    F = IF.read(path)
    nk, norb, nb, lam, mu, k, res0, res1 = F['hdr']
    names = file_index_names(mo)
    bad = []
    if (nk, norb, lam, mu, k) != (39, 30, 1, 2, 14) or (res0, res1) != (Q.res['ps'], Q.res['ms']):
        bad.append(f"header {F['hdr']} vs my residuals {Q.res}")
    if F['sig'] != [names.index(mo.sig(x)) for x in names]:
        bad.append("sigma line differs")
    if F['adj'] != [[int(y in nbr[x]) for y in names] for x in names]:
        bad.append("known adjacency differs")
    assert names == Q.KV
    # scale of the file tables and the state-dependent entries
    dg = mo.diag_unknown()
    Lf = {}
    for nm in NAMES:
        t = F['tabs'][nm]
        Lf[nm] = Fr(t['dg']) / dg[nm]
        if [Fr(x) / Lf[nm] for x in t['off']] != [mo.offdiag(*s)[nm] for s in STATES]:
            bad.append(f"{nm}: offdiag entries differ")
    reps = unknown_reps(mo, Q.KS)
    stat = dict(orbits=0, mine=0, file=0, mine_not_file=0, file_not_mine=0, rho_checked=0, rho_bad=0, pair_checked=0, pair_bad=0,
                fnm_graph=0, fnm_gram=0, raw=0)
    seenw = set()
    alltypes = []
    for o, (loops, ftypes) in enumerate(F['orbits']):
        if loops != 0:
            bad.append(f"orbit {o}: loop flag {loops}")
        labs = set.intersection(*[set(x for x in t if 1 <= x <= k) for t in ftypes])
        if len(labs) != 2:
            bad.append(f"orbit {o}: labels {labs}")
            continue
        w = tuple(sorted(labs))
        if w not in reps:
            w2 = mo.sig(w)
            assert w2 in reps
            bad.append(f"orbit {o}: file representative {w} is not mine {w2} (harmless, converted)")
        seenw.add(w if w in reps else mo.sig(w))
        fset = {frozenset(names[x] for x in t) for t in ftypes}
        if len(fset) != len(ftypes):
            bad.append(f"orbit {o}: duplicate types in file")
        mine, st = cube_types(Q, w)
        mset = set(mine)
        stat['orbits'] += 1
        stat['raw'] += st['raw']
        stat['mine'] += len(mset)
        stat['file'] += len(fset)
        d1 = mset - fset
        d2 = fset - mset
        stat['mine_not_file'] += len(d1)
        stat['file_not_mine'] += len(d2)
        for nbt in d1:
            bad.append(f"DANGEROUS cube {n} orbit {o} rep {w}: type {sorted(nbt, key=str)} admitted by me, absent from the file")
        for nbt in d2:                                         # why do I reject it?
            if Q.gram_type_ok(Q.tidx(nbt)):
                stat['fnm_graph'] += 1
            else:
                stat['fnm_gram'] += 1
        # table check: rho of every file type
        for t in ftypes:
            ti = Q.tidx(frozenset(names[x] for x in t))
            for nm in NAMES:
                mine_rho = Fr(Q.rho(nm, ti), Q.L[nm])
                file_rho = (Fr(F['tabs'][nm]['dg']) - IF.file_base(F, nm, t, t)) / Lf[nm]
                stat['rho_checked'] += 1
                if mine_rho != file_rho:
                    stat['rho_bad'] += 1
        alltypes.append((w, ftypes))
        # shortcut = direct statement on a few raw types
        for _ in range(2):
            nbt = rng.choice(mine) if mine and rng.random() < 0.5 else None
            if nbt is None:
                import itertools
                a = rng.sample([(1, c) for c in range(3, k + 1)], 2)
                b = rng.sample([(2, c) for c in range(3, k + 1)], 2)
                nbt = frozenset(list(w) + a + b)
            assert Q.gram_type_ok(Q.tidx(nbt)) == Q.gram_type_direct(w, nbt), "Schur shortcut differs from direct Gram test"
    if len(seenw) != 30 or seenw != set(reps):
        bad.append(f"file orbits are not exactly my 30 unknown orbits ({len(seenw)})")
    # table check: base of random type pairs of different orbits
    for _ in range(1500):
        a, b = rng.sample(range(len(alltypes)), 2)
        ta, tb = rng.choice(alltypes[a][1]), rng.choice(alltypes[b][1])
        tia, tib = Q.tidx(frozenset(names[x] for x in ta)), Q.tidx(frozenset(names[x] for x in tb))
        for nm in NAMES:
            stat['pair_checked'] += 1
            if Fr(Q.base(nm, tia, tib), Q.L[nm]) != Fr(IF.file_base(F, nm, ta, tb)) / Lf[nm]:
                stat['pair_bad'] += 1
    if stat['rho_bad'] or stat['pair_bad']:
        bad.append(f"TABLE MISMATCH rho {stat['rho_bad']} pair {stat['pair_bad']}")
    line = (f"cube {n} part {part} rank {[Q.rank[nm] for nm in NAMES]} res {[Q.res[nm] for nm in NAMES]} " +
            " ".join(f"{a}={b}" for a, b in stat.items()) + f" problems={len(bad)} {time.time()-t0:.0f}s")
    print(line, file=log, flush=True)
    for b in bad:
        print("   " + b, file=log, flush=True)
    return stat, bad


if __name__ == "__main__":
    # b_types.py <outfile> <cube> ...      or      b_types.py <outfile> mod <start> <stride>
    out = sys.argv[1]
    rng = random.Random(777)
    kb = set(pickle.load(open(os.path.join(M3DIR, 'runs_gram', 'knownbad14.pkl'), 'rb')))
    cubes = range(int(sys.argv[3]), 3580, int(sys.argv[4])) if sys.argv[2] == 'mod' else map(int, sys.argv[2:])
    os.makedirs(os.path.join(HERE, 'work'), exist_ok=True)
    with open(out, "a") as log:
        for n in cubes:
            try:
                mo, KV, nbr, part = my_known(n)
                check_cube_structure(mo, KV, nbr)
                viol = known_violation(mo, KV, nbr)
                if viol is not None or n in kb:
                    print(f"cube {n} part {part} KNOWNBAD mine={viol} listed={n in kb} problems={int((viol is None) != (n not in kb))}", file=log, flush=True)
                    continue
                path = os.path.join(HERE, 'work', f"b_cube{n}_{os.getpid()}.txt")
                export_file(n, 3, path)
                try:
                    compare(n, path, rng, log)
                finally:
                    os.remove(path)
            except Exception as ex:
                import traceback
                print(f"cube {n} ERROR {type(ex).__name__} {ex} problems=1 | {traceback.format_exc().splitlines()[-3:]}", file=log, flush=True)
