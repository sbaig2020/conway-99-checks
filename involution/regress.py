"""Regression of the list join: the generic path (flag 16, same orbit order) must commit a subset of what the engine commits (flag 0),
at every depth, with the same verdict. Usage: regress.py <workdir> <nproc> <seed> <ncubes> <slices-per-cube>; needs ./cinv_dbg3 (cinv.c + commit print)."""
import sys, os, random, subprocess, pickle, multiprocessing as mp
def one(a):
    n, bl, wk, wd = a
    import cinvpy as X
    Q, T, part = X.cube_base(n); path = os.path.join(wd, f"rg{n}_{bl}.txt")
    if not os.path.exists(path): X.cube_export(Q, T, bl, path + f".{wk}"); os.replace(path + f".{wk}", path)
    S = []; R = []
    for fl in (16, 0):
        r = subprocess.run([os.environ.get("DBGBIN", "./cinv_dbg3"), path, "3000", "99", str(fl), str(wk), "600"], capture_output=True, text=True, env=dict(os.environ, CINVDBG="1"))
        L = r.stdout.splitlines(); S.append({l for l in L if l.startswith("CM")}); R.append([l for l in L if l.startswith("RESULT")][0])
    kv = [dict(x.split("=") for x in l.split()[2:6]) for l in R]
    bad = len(S[0] - S[1]); ok = bad == 0 and kv[0]["leaves"] == kv[1]["leaves"] and kv[0]["complete"] == kv[1]["complete"] == "1"
    dep = {}
    for i in (0, 1):
        for l in S[i]: dep.setdefault(l.split()[0], [0, 0])[i] += 1
    return f"regress cube {n} block {bl} root {wk} generic {len(S[0])} engine {len(S[1])} generic-only {bad} leaves {kv[0]['leaves']}/{kv[1]['leaves']} complete {kv[0]['complete']}/{kv[1]['complete']} by-depth {sorted(dep.items())} -> {'OK' if ok else 'FAIL'}"
if __name__ == "__main__":
    wd, nproc, seed, nc, ns = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    bad = set(pickle.load(open("runs_gram/knownbad14.pkl", "rb"))) if os.path.exists("runs_gram/knownbad14.pkl") else set()
    rng = random.Random(seed); cubes = rng.sample([n for n in range(3580) if n not in bad], nc)
    jobs = [(n, rng.choice([3, 5, 7, 9, 11, 13]), rng.randrange(300), wd) for n in cubes for _ in range(ns)]
    with mp.Pool(nproc) as p:
        for line in p.imap_unordered(one, jobs): print(line, flush=True)
    print("REGRESS_DONE")
