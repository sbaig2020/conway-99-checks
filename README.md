# Conway's 99-graph problem: three independent checks of known partial results

Conway's 99-graph problem asks whether a strongly regular graph with parameters (99,14,1,2) exists. **It is open, and
nothing in this repository decides it.** The case of a graph with trivial automorphism group is not touched.

This repository holds three computer checks of restrictions that other authors have already claimed. **None of the three
statements is new.** Each is confirmed here by a method different from the original one. Nothing here is refereed.

| Folder | Statement | How it was checked here | Claimed before by |
|---|---|---|---|
| `involution/` | No srg(99,14,1,2) has an automorphism of order 2 fixing exactly one vertex | exhaustive search, one C program, 5,810 CPU h; hand lemmas not machine-checked | Djematene (Zenodo 10.5281/zenodo.23305122 and later versions) |
| `grids/` | No vertex of a srg(99,14,1,2) has five triangles that pairwise span induced 3x3 grids | two SAT encodings, 48 DRAT proofs accepted by drat-trim; hand lemmas not machine-checked | follows from Davis (github.com/1337isnot1337/conway-99) and from a stronger claim of Zhang (github.com/mxym/math) |
| `order3/` | No srg(99,14,1,2) has a fixed-point-free automorphism of order 3 | formal proof, accepted by the AnTT proof checker with 0 holes | Djematene (same record); the formal proof follows his argument |

Read the two notes first:

- `INVOLUTION_NOTE.md`: statement, method, controls, and a list of what is NOT checked.
- `F5_NOTE.md`: the same for the grid statement.
- `order3/README.md`: theorem statements, axioms used, and how the proof was checked.

## What to trust, and how far

- `order3/` is a machine-checked proof of the exact statement printed in its README. It trusts the proof checker and
  the axioms listed there.
- `grids/` is a computation with checked certificates for the SAT part. The reduction from the graph statement to the
  SAT instances is a hand argument.
- `involution/` is a computation without a certificate. Its evidence is planted-solution controls and a partial
  independent re-implementation. No second full run exists. Read Section 7 of the note before citing it.

## How this was produced

The programs, the proofs and the text were written with an AI assistant (Claude, by Anthropic), directed by the
repository owner, in December 2026. Treat everything as unverified work by a non-specialist until someone checks it.
Reports of errors are welcome through the issue tracker.

## Contents

- `involution/`: search program (`cinv.c`, `cinv_v5.c`), driver and lemma code (`cinvpy.py`, `central.py`), case split
  (`srgsat*.py`), queue and audit scripts, the full result files of the run (`runs_gram/prod/`), and the independent
  check (`indep/`, with its outputs). `runs_gram/*.pkl` are Python pickle files (the list of cases used by the run);
  load them only if you trust this repository.
- `grids/`: the two encoders (`f7.py`, `f7b.py`), helpers, the 16 cases (`f5cases.txt`), solver logs (`logs_f5/`) and
  certificate-check logs (`logs_cert/`). The DRAT files themselves (many GB) were not kept; the commands in the note
  regenerate them. `logs_f5/` also holds runs for four triangles; they gave no verdict.
- `order3/`: AnTT sources. `antt-project.json` has absolute mount paths; edit them to your checkout.

The work of the authors named above is cited from their public records. It was not verified here, and it is not
reproduced here.
