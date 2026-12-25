"""Certificate runs. With env CNF=PREFIX every clause given to the solver is also written to PREFIX.cnf (DIMACS) and CaDiCaL 1.5.3
traces its DRAT proof, saved to PREFIX.drat (binary DRAT) after an UNSAT answer. Without CNF: a plain solver."""
import os, shutil
from pysat.solvers import Solver
def solver(name):
    pre = os.environ.get("CNF")
    if not pre: return Solver(name=name)
    assert name == "cadical153", "proof tracing is wired for cadical153 only"
    S = Solver(name=name, with_proof=True); S._body = open(pre + ".body", "w"); S._cnt = [0, 0]; add0 = S.add_clause
    def add(c, no_return=True):         # the ONLY way clauses reach the solver in f7.py / f7b.py
        c = list(c); assert all(isinstance(l, int) and not isinstance(l, bool) and l for l in c), c      # an empty clause is legal (degenerate k only)
        S._body.write(" ".join(map(str, c + [0])) + "\n"); S._cnt[0] += 1; S._cnt[1] = max([S._cnt[1]] + [abs(l) for l in c])
        return add0(c, no_return)
    S.add_clause = add; return S
def finish(S):
    pre = os.environ.get("CNF")
    if not pre: return
    import pysolvers
    S._body.close()
    with open(pre + ".cnf", "w") as f, open(pre + ".body") as b: f.write(f"p cnf {S._cnt[1]} {S._cnt[0]}\n"); shutil.copyfileobj(b, f)
    os.remove(pre + ".body"); pysolvers.flushpr(S.solver.prfp); S.solver.prfile.seek(0)
    with open(pre + ".drat", "wb") as f: shutil.copyfileobj(S.solver.prfile, f)
    print(f"CERT cnf {pre}.cnf: vars {S._cnt[1]} clauses {S._cnt[0]}; proof {pre}.drat: {os.path.getsize(pre + '.drat')} bytes", flush=True)
