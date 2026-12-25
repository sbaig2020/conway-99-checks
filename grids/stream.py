"""Enc whose clause list is forwarded straight into a solver (keeps Python memory small)."""
import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from srgsat import Enc
class Sink:
    def __init__(s, solver): s.s = solver; s.n = 0
    def append(s, c): s.s.add_clause(c); s.n += 1
    def __iadd__(s, cs):
        for c in cs: s.s.add_clause(c)
        s.n += len(cs); return s
    def __len__(s): return s.n
def patch(part, solver):
    """make part.build use a streaming Enc"""
    class SEnc(Enc):
        def __init__(s): s.n = 0; s.cl = Sink(solver)
    part.Enc = SEnc
