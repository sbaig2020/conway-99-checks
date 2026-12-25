# Machine check of the order-3 step for srg(99,14,1,2)  (independent check; argument by Djematene, Zenodo 10.5281/zenodo.23305122)

NOT a solution of Conway's 99-graph problem (open). This only excludes ONE kind of symmetry.

## Theorems (AnTT, all [machine-checked])
1. `conway.Main.conway_c3` (src/Main.antt): no Q in M_33(Z), M in M_33(Z[w]) with Q^T=Q, Q1=14·1, Q^2+Q=12I+6J, M^H=M, M^2+M=12I, Q_ij-M_ij=(1-w)c_ij (c_ij in Z[w]).
2. `conway.Final.no_free_order3` (src/Final.antt): for G : SimpleGraph (Fin 99) with Mathlib's `IsSrgWith G 99 14 1 2` and an automorphism σ (G ≃g G) with σ(σ(σ v)) = v and σ v ≠ v for all v: False.
   (Order 3 and no fixed point; the 3-fixed-point case of an order-3 automorphism is NOT covered — excluded in the literature by computer [Behbahani–Lam], cited, not verified here.)
   Chain: orbit labelling (Orbits.antt) -> block matrices A_c (Graph.antt) -> Q = ΣA_c, M = ΣwᶜA_c (Blocks.antt) -> conway_c3.
Z[w] is modelled by `E` (Eis.antt): pairs re+im·w, w^2+w+1=0, proved Euclidean (hence PID), star = complex conjugation, injective embedding into C with w ↦ exp(2πi/3).
Sanity tests (Sanity.antt, 35 lemmas) check w^3=1, star w = w², 1-w not a unit/1 not divisible by 1-w, M=3I satisfies the M-hypotheses, etc. The Q-side hypotheses at n=33 cannot be tested (their satisfiability is the open problem).

## Checks (x86-64 Linux, rattle commit 3237c1496bb7566637d2bacf51c67d8c984d4e56)
- `antt check --no-cache src`: exit 0; 16 modules, 375 declarations admitted, 0 rejected, 0 holes (logs/full2.log).
- Second kernel: `ANTT_CACHE_DIR=<fresh>; antt check src` (exit 0), then `antt-core --kernel both --allow-axioms Prim.Axiom.lem,Prim.Axiom.ac,coded.Choice.eps --allow-native-ext nat --show NAME $ANTT_CACHE_DIR` for NAME = conway.Final.no_free_order3 and conway.Main.conway_c3: both kernels (new, proved) accepted, exit 0. Elaborated statements: logs/STATEMENT_*.txt.
- Axioms the theorems rest on: Prim.Axiom.lem, coded.Choice.eps (Prim.Axiom.ac is allowed only because the cache contains an unrelated library item that declares it; the two theorems do not rest on it).
- Trusted: antt kernels, native nat code, lem, eps; read the elaborated statements.
- antt-project.json mounts are absolute paths /home/ubuntu/rattle/antt/...: edit to your checkout.

## Not proved
Order 2, the no-symmetry case, any other automorphism type; existence of the graph is open.
