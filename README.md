# Mehiri's conjectures on the parity-constrained four-peg Tower of Hanoi

## BLUF

E.-M. Mehiri, "The parity-constrained four-peg Tower of Hanoi problem and its state graph", *Theoret. Comput. Sci.*
**1088** (2026) 116283 (arXiv:2510.22361v2), introduced a four-peg Tower of Hanoi in which one peg accepts only odd discs
and one only even discs, gave recursive algorithms for four transfer objectives, and stated Conjectures 1-4 about them.
This repository proves Conjecture 1 (the largest disc moves exactly once), Conjecture 2 (Mehiri's algorithms are optimal)
and Conjecture 3 for every n; all three are kernel-checked in Lean 4 with Mathlib. Conjecture 4 (counts of optimal
solutions) is false as stated at n = 2 and n = 4; with those two values corrected it holds for every n, by human-readable
arguments plus a computer-assisted proof that is not formalised and was audited only by an independent AI referee.
Status: preprint draft, not peer reviewed; no human mathematician has checked the arguments line by line.

## Main results

Notation (Mehiri). Pegs N1, N2 (neutral), O (odd discs only), E (even discs only); discs 1 < 2 < ... < n start on N1.
Objectives: (a) all discs to N2, optimum A_n; (b) odd discs to O and even discs to E, optimum B_n; (c) odd discs to O and
even discs to N2, optimum C_n; (d) odd discs to N2 and even discs to E, optimum D_n. Mehiri's algorithms use a_n, b_n,
c_n, d_n moves (recursions in the paper, Section 1.1); h^4_n is the four-peg (Frame-Stewart) optimum and nu_x(n) is the
number of optimal solutions of objective x.

**Theorem (paper, Main Theorem).**

1. (Conjecture 1.) For every n >= 1 and each objective, disc n moves exactly once in every optimal solution, and the move
   is the one Mehiri prescribes: N1 -> N2 for (a); N1 -> p(n) for (b), where p(n) is the parity peg of n; N1 -> N2 (n even)
   or N1 -> O (n odd) for (c); N1 -> N2 (n odd) or N1 -> E (n even) for (d).
2. (Conjecture 2.) For every n >= 0: A_n = a_n, B_n = b_n, C_n = c_n and D_n = d_n.
3. (Conjecture 3.) min{b_n, c_n, d_n} >= h^4_n for all n >= 7; with 2, also min{B_n, C_n, D_n} >= h^4_n.
4. (Conjecture 4.) False as stated: nu_d(2) = nu_d(4) = 1, whereas Mehiri's recurrence (63) gives 3. All other instances
   hold: (60) nu_a(n) = nu_b(n-1)^2 for all n >= 1; (61) nu_b(n) = 2 nu_b(n-3) (n even), 3 nu_b(n-3) (n odd) for all
   n >= 5; (62) for all even n >= 2 and all odd n >= 3; (63) for all odd n >= 1 and all even n >= 6.

Mehiri's own Table 2 already lists nu_d(2) = nu_d(4) = 1; the error is in the stated range of the recurrence, not in his
data. Mehiri's Conjecture 5 (diameter of the state graph) is not addressed.

The Lean statements (in `lean/Mehiri/Defs.lean`) are:

```lean
def Conjecture1 : Prop :=
  ∀ n, 1 ≤ n →
    (∀ π : Path allowed (start n) (tgtA n), π.length = A n → π.topMoves = [(.N1, .N2)]) ∧
    (∀ π : Path allowed (start n) (sep n), π.length = B n → π.topMoves = [(.N1, parPeg n)]) ∧
    (∀ π : Path allowed (start n) (tgtC n), π.length = C n →
      π.topMoves = [(.N1, if n % 2 = 0 then .N2 else .O)]) ∧
    (∀ π : Path allowed (start n) (tgtD n), π.length = D n →
      π.topMoves = [(.N1, if n % 2 = 1 then .N2 else .E)])
def Conjecture2 : Prop := ∀ n, A n = a n ∧ B n = b n ∧ C n = c n ∧ D n = d n
def Conjecture3 : Prop := ∀ n, 7 ≤ n → h4 n ≤ min (b n) (min (c n) (d n))
```

and the theorems are `Mehiri.conjecture1 : Conjecture1`, `Mehiri.conjecture3' : Conjecture3` (in `lean/`) and
`Mehiri.conjecture2 : Conjecture2` (in `lean2/`). Here `A n` etc. are defined as the least length of a legal path in the
state graph, with the per-disc peg restriction and the usual top-disc rule; `lean/faithfulness.md` compares every
definition with Mehiri's text.

## Verification status

| Claim | Proof in the paper | Lean 4 (kernel-checked) | Computer checks | Independent audit |
|---|---|---|---|---|
| Conjecture 3, all n | elementary (Section 3) | yes, `conjecture3'` | `scripts/conj3_check.py` (n <= 5000) | - |
| Conjecture 1, all n | elementary, plus 50 displayed linear inequalities in 2^k and an exact evaluation for n <= 300 (Section 4) | yes, `conjecture1` | `scripts/anchor_a.py` | AI referee, own BFS to n = 16 (`review/`): no error |
| Conjecture 2, all n | paper proof that a recursive lower-bound scheme is valid, plus a certificate of 20607 exact inequalities and an exact integer computation for n <= 30 (Section 5) | yes, `conjecture2`, along the same scheme with different parameters | `extract/check_extraction.py`; exact values for n <= 29 by `scripts/boundary.c` | two AI referees (`review3/`, `audit-opus/`): no error |
| Conjecture 4, counterexample | by hand for n = 2, exhaustive computation for n = 4 | no | `scripts/boundary.c`, `scripts/bfs/` | - |
| Conjecture 4, (60), (62) even n, (63) odd n | human-readable, given Conjecture 1 (Sections 6.1-6.3) | no | `conj4/scripts/interleave.py`, `firstleg.py` | - |
| Conjecture 4, remaining cases | reduction on paper to a uniqueness statement (U); (U) by a paper argument plus a computer certificate for n >= 7, and independently by exact computation for n <= 30 (Sections 6.4-6.6) | no (in progress, not claimed) | `U/check_U.py`, `U/check_rigidity.py`, `conj4/scripts/cross2.c` | AI referee (`Uaudit/AUDIT.md`): sound as a computer-assisted proof, presentation gaps only |

All computer checks use exact integer or rational arithmetic. "AI referee" means an independent AI agent that re-derived
the argument and wrote its own implementations; it is not a human referee. The Lean trusted base is the Lean kernel,
Mathlib, and the faithfulness of the definitions in `lean/Mehiri/Defs.lean`, `Puzzle.lean` and `Seqs.lean` to Mehiri's
paper (argued by quotation in `lean/faithfulness.md`, not proved). `#print axioms` for every main theorem reports only
`propext`, `Classical.choice` and `Quot.sound`; the sources contain no `sorry`, `admit`, `native_decide`, added axioms,
`implemented_by` or `extern`.

## Guide to this repository

| Path | Contents |
|---|---|
| `paper/` | `paper.tex`, `paper.pdf`: the preprint. Start here. |
| `lean/` | Lean development, part 1 (13 files, 2945 lines): puzzle, deletion lemma, anchor system, Theorems E, H, I; Conjectures 1 and 3; upper bounds. `build.sh`, `lc.sh`, `Mehiri/Axioms.lean` (axiom report), `faithfulness.md`, `STATUS.md`. |
| `lean2/` | Lean development, part 2: the lower-bound step of Section 5, its soundness proof, the certificate tables (`Mehiri2/Data*.lean`, generated by `gen/`, checked by the kernel), kernel evaluations (`Mehiri2/Run/`), and `Mehiri2/Main2.lean` with `conjecture2`. `Axioms.lean` prints the axiom report. |
| `scripts/` | Exact programs for Sections 2-4 and the exact values used in Sections 5-6: `boundary.c` (gate recursion: exact optima for n <= 29, counts for n <= 25), `anchor_a.py` (Theorems H, I), `conj3_check.py`, `theoremG_check.py`, `upper_bound_sim.py`, `xcheck_boundary.py` (against brute-force BFS), `bfs/` (plain BFS), `out/` (stored outputs). |
| `extract/` | Certificate for Conjecture 2: `extraction.md` (the step as displayed mathematics), `anchors.json` (all 20607 inequalities and tables), `check_extraction.py` (stdlib checker), `mutate.py`. |
| `gate3/` | The original generator of the lower-bound step (`gen.py`, `h3walk.py`, `closed_forms.py`, `cert.py`) and its write-up `derivation.md`. |
| `conj4/` | Conjecture 4: `proof.md`, `scripts/` (`interleave.py`, `firstleg.py`, `cross.c`, `cross2.c`, `check_cross.py`, `bfs_cross.py`), stored outputs. |
| `U/` | Uniqueness statement (U): `proof.md`, `check_U.py`, `check_rigidity.py`, `mutate.py`, `tables.json`. |
| `review/`, `review3/`, `audit-opus/`, `Uaudit/` | Independent AI referee runs: their own implementations, outputs and reports (`review/`: Conjecture 1; `review3/` and `audit-opus/`: Conjecture 2; `Uaudit/`: (U)). |
| `explore/` | Exploration code (relaxations, failed lemmas, anchor experiments). Not needed for any theorem, except that `explore/bnd.py` (with `hanoi3.py`, `lib.py`) is imported by `gate3/gen.py ... validate` and `conj4/scripts/firstleg.py 16`. |
| `proof.md` | The working write-up from which the paper was produced (Theorems A-J). The paper is the definitive version; the Markdown files in subfolders are working notes and keep their original numbering. |

## How to verify

Requirements: Python 3.10+ (standard library; `numpy` only for `gate3/gen.py 19 validate`, `firstleg.py 16` and the
`explore/` code), a C compiler with OpenMP (gcc), and for the Lean part Lean 4.33.1 with Mathlib.

### Lean (Conjectures 1, 2, 3)

The build scripts compile each file with `lean` inside an existing Mathlib project, without building anything there.
Set `FC` to a Lean 4.33.1 + Mathlib project directory in which `lake env` works (for example a fresh
`lake new fc math` project pinned to `leanprover/lean4:v4.33.1` and a matching Mathlib, after `lake exe cache get`).
`elan` must be on `PATH` (the scripts add `$HOME/.elan/bin`).

```sh
export FC=/path/to/lean-4.33.1-mathlib-project
lean/build.sh            # part 1: about 1.5 min, a few GB; prints the axiom report of Mehiri/Axioms.lean
lean2/build.sh           # part 2: one kernel run at a time by default (J=1); see below
```

Resources for part 2. The 26 proof files compile in a few minutes. The 19 kernel evaluations in `lean2/Mehiri2/Run/`
are the expensive part: the large integer levels (I10-I13) were measured at about 25-28 GB of RAM each, and the six
symbolic runs (S0-S5) take about 5 min each. With the default `J=1` they run one at a time (roughly 1-1.5 h; budget
about 30 GB). `J=2` is reasonable on a 64 GB
machine; `J=4` finishes in about 45 min but needs about 110 GB.

Expected: no `error` lines; every `#print axioms` line reads `[propext, Classical.choice, Quot.sound]` (one line,
`reach_cons_delete`, reads `[propext, Quot.sound]`), and the last lines of `lean2/build.sh` show
`conjecture2 : Conjecture2` and the definition of `Mehiri.Conjecture2`. Oleans are written to `lean/olean/` and
`lean2/olean/` (ignored by git). A quick scan for forbidden constructs:

```sh
grep -rnE "\bsorry\b|\badmit\b|native_decide|implemented_by|@\[extern|^\s*axiom " lean lean2 --include=*.lean   # no output
```

### Exact computations

Run from the repository root. Times are from one run on a 32-core machine; memory is small unless stated.

| Command | Checks | Expected output contains | Time |
|---|---|---|---|
| `python3 scripts/conj3_check.py 5000` | Conjecture 3 (Theorem E), steps 1-4 for n <= 5000 | `violations ... []` | < 1 s |
| `python3 scripts/anchor_a.py` | Theorems H, I: inequalities of Appendix B, exact evaluation n <= 300 | `ALL CHECKS PASSED` | < 1 s |
| `python3 scripts/anchor_d3_check.py` | three-peg facts of Section 4.2 by BFS | `... confirmed by BFS for f <= 8` | < 1 s |
| `python3 scripts/upper_bound_sim.py 22` | Mehiri's Algorithms 1-4 move by move | `... for all n <= 22` | < 1 s |
| `python3 scripts/xcheck_boundary.py 7` | gate recursion against brute-force BFS | `... mismatches ... 0` | 1 s |
| `python3 scripts/theoremG_check.py scripts/out/boundary_28.txt` | Theorem G against exact values n <= 29 | `... True` | < 1 s |
| `python3 extract/check_extraction.py --gen` | Conjecture 2 certificate: 20607 + 126 inequalities, integer levels <= 30 | `EXTRACTION CHECK: ALL OK` | 1-2 min, 0.1 GB |
| `python3 extract/mutate.py` | each of the 135 closed-form constants raised by 1 is rejected | `mutation test: 135 of 135 ... rejected by part S` | 5-9 min |
| `python3 gate3/cert.py` | original generator's all-n certificate | `CERTIFICATE OK` | 1 min |
| `python3 gate3/gen.py 19 validate` | generator profiles against exact distances, m <= 19 | `ALL LEVELS: ... True` | 1.5 min |
| `python3 conj4/scripts/interleave.py 11` | interleaving lemma (Section 6.2) for a <= 11 | `... True` | 10 s |
| `python3 conj4/scripts/firstleg.py 16` | first-leg lemma (Section 6.3) | `FIRST-LEG CERTIFICATE: OK` | 5 s |
| `python3 U/check_U.py` | certificate for (U): integers n <= 60, closed forms beyond | `CHECK U: ALL OK` | 2-4 min, 65 MB |
| `python3 U/check_rigidity.py 22 11` | rigidity propositions | `CHECK RIGIDITY: ALL OK` | 20 s |
| `python3 U/mutate.py` | 15 corruptions rejected, 2 controls accepted | `MUTATION TEST: ALL MUTATIONS REJECTED` | 20-45 min |

The C programs (compile with `gcc -O2 -fopenmp`):

```sh
gcc -O2 -fopenmp -o boundary scripts/boundary.c
./boundary 28 24 > boundary_28.txt      # exact optima n <= 29, counts n <= 25: about 20 min on 32 threads, 25 GB
python3 scripts/check_boundary.py boundary_28.txt
gcc -O2 -fopenmp -o cross conj4/scripts/cross.c
OMP_NUM_THREADS=6 ./cross 21 21 2 > cross_21.txt   # 5 s; identical to conj4/scripts/out/cross_21.txt
python3 conj4/scripts/check_cross.py cross_21.txt
gcc -O2 -fopenmp -o cross2 conj4/scripts/cross2.c
./cross2 28 0 2 1 > cross2_28.txt       # optimal crossings n <= 30: 25-35 min on 6 threads, 25 GB
```

`check_boundary.py` reports Conjecture 4 as failing at n = 2 and n = 4 for objective (d) (the counterexample) and at
n = 1 for (c), where the recurrence (62) is undefined (it would need nu_b(-1)). Stored outputs of the long runs are in
`scripts/out/` and `conj4/scripts/out/`. `boundary 20 18` (2 s) reproduces the first 21 levels of
`scripts/out/boundary_28.txt` exactly.

## How to build the paper

```sh
tectonic paper/paper.tex
```

## Prior work and credit

**Prior-work audit (audited 19 December 2026).**

[Mehiri’s v1](https://arxiv.org/abs/2510.22361) (October 2025) asserted the [single largest-disc move](https://arxiv.org/pdf/2510.22361v1#page=6) within a false uniqueness claim and [optimality of the four recurrences](https://arxiv.org/pdf/2510.22361v1#page=4) without proving the intermediate positions necessary. [Version 2](https://arxiv.org/pdf/2510.22361v2#page=9) reopened both as Conjectures 1 and 2. [Remark 1 in v1](https://arxiv.org/pdf/2510.22361v1#page=10) left the Frame–Stewart comparison (3) open. [Table 2 and (63) in v2](https://arxiv.org/pdf/2510.22361v2#page=19) already give both exceptions to 4, with ν_d = 1 instead of the predicted 3 at n = 2 and 4. Our contribution is to prove 1–3, identify the contradiction in 4 and prove the corrected recurrence for all n.

The puzzle, the four algorithms, the candidate sequences a_n, b_n, c_n, d_n and Conjectures 1-4 are due to
E.-M. Mehiri (reference above); his exhaustive counts for small n (Table 2 there) were the starting point for Conjecture 4.
The four-peg optimum h^4_n is the Frame-Stewart number, whose optimality for the classical four-peg puzzle (the Reve's
puzzle) was proved by T. Bousch (2014); see A. M. Hinz, S. Klavžar, C. Petr, *The Tower of Hanoi - Myths and Maths*,
2nd ed., Birkhäuser 2018, for background. We are not aware of earlier proofs of Mehiri's conjectures.

## What remains open

- A shorter, conceptual proof of Conjecture 2. The present proof needs a finite certificate found by computer; the period 6
  in n and the shape of the closed forms have no explanation.
- A Lean formalisation of Conjecture 4 (the step engine of `lean2/` would be reused for the (U) certificate). Until then
  the corrected Conjecture 4 rests on the paper argument and on `U/check_U.py`, whose step engine is copied from the
  extraction checker rather than independently re-implemented.
- Mehiri's Conjecture 5 (the diameter of the state graph equals a_n).
- The numerical pattern for the excess of non-canonical crossings (paper, Section 8, item 4).

## AI-use disclosure

The proofs, the certificates, the programs and the Lean formalisation in this repository were produced by AI agents
(Anthropic's Claude models) under the direction of the author, Finnegan Norris. The paper was drafted by an AI agent.
Independent AI agents acted as referees (`review/`, `review3/`, `audit-opus/`, `Uaudit/`). Verification rests on the Lean
kernel for Conjectures 1-3, and on the exact programs and the independent re-implementations and audits for the rest.
No human mathematician has checked the arguments line by line. The author takes responsibility for the content.

## How to cite

```bibtex
@misc{Norris2026Mehiri,
  author       = {Finnegan Norris},
  title        = {Optimal solutions of the parity-constrained four-peg {T}ower of {H}anoi: {M}ehiri's Conjectures 1--4},
  year         = {2026},
  note         = {Preprint draft, not peer reviewed},
  howpublished = {\url{https://github.com/12fn/mehiri-parity-hanoi}}
}
```

See also `CITATION.cff`. Please also cite Mehiri's paper for the problem and the conjectures.

## License

Code, data and Lean sources: Apache License 2.0 (`LICENSE`). Paper text (`paper/`): CC BY 4.0 (`LICENSE-paper`).
