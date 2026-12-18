# lean2: Mehiri's Conjecture 2, kernel-checked

Goal: `Mehiri.Conjecture2` via B_n ≥ b_n (all n), C_n ≥ c_n (n odd), D_n ≥ d_n (n even), using the existing
development in ../lean (read-only) and the certificate of ../extract/extraction.md (Proposition E = derivation.md G3.2).

Build: `./build.sh` (needs `../lean/build.sh` to have been run first).

## Design
- `Mehiri2/Comp.lean`, `CompStep.lean`: the step as Lean functions, generic over a value type `V` (`Num V`).
  Every bound is computed by a function that is sound by a proof below; nothing is trusted from Python
  except the *tables* (data), which are checked, not assumed.
- `Walk3.lean`: constrained three-peg walks `EW`, `NumOK`, `OrcOK`, `TwOK`.
- `Sem4.lean`: four-peg semantics (nodes, summaries, `ESound`, table claims `TblOK`, `InstOK`).
- Integer levels evaluated with `decide +kernel` over `V = ℕ`; all levels beyond by `V = Form` (α·2^k+β·k+γ)/5376
  with comparisons certified for k ≥ K0.

## Result
`Mehiri.conjecture2 : Conjecture2` in `Mehiri2/Main2.lean`, where (from the read-only ../lean/Mehiri/Defs.lean)
`Conjecture2 := ∀ n, A n = a n ∧ B n = b n ∧ C n = c n ∧ D n = d n`, `A..D` = `dist allowed (start n) (target)`.

```
'Mehiri.conjecture2' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.lower_B' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.lower_obj' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.intOK' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.symOK' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.step_sound' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.conj2_of_lower' depends on axioms: [propext, Classical.choice, Quot.sound]
conjecture2 : Conjecture2
```
(`Axioms.lean`). No sorry/admit/native_decide/axiom/implemented_by/extern in Mehiri2/ (grep). All kernel
evaluation is `decide +kernel`.

## Structure of the proof
1. `conj2_of_lower` (Final.lean): Conjecture 2 ⇐ b ≤ B (all n), c ≤ C (n odd), d ≤ D (n even), using the existing
   upper bounds, thmH / conj2a_iff_conj2b, and Theorem G lower halves `C_even_ge`, `D_odd_ge` (new here).
2. Lower bounds (Main2.lean): `lower_B`, `lower_obj` from table claims `TblOK` at every level m:
   - `intOK` (m ≤ 13): level 0 directly, levels 1..13 by `step_sound'` + kernel checks `chkInt1..13`
     (integer tables `tblInt*` generated from anchors.json — data only, checked, not trusted);
   - `symOK` (m ≥ 13): junction `tblOK_junction` at 13, then induction: `tblOK_shift` (k → k+1) + `step_sound'`
     + `chkSym_all` (6 kernel checks `chkSym0..5` at m = 14/15, transferred to all m by `checkStep_shift`);
   - values: `beta_closed`, `obj_closed` (closed forms = b m, c m / d m).
3. `step_sound` (StepSound.lean + PE*.lean): Proposition E / derivation.md Prop G3.2 — a passing `checkStep`
   turns the level-(m−1) claims into level-m claims (branches B1–B9, βA, Det, obj). Uses Lemma E1 (`lbW_sound`),
   E2 (`E2`), E3 (`topE_sound`, incl. gate completeness `gate_mem`/HeadLegal avoidance), E5 (`certInt`).

## Kernel-checked files (each: no sorry/admit/native_decide/axiom; axioms ⊆ {propext, Classical.choice, Quot.sound})
| File | Content |
|---|---|
| Comp, CompStep, Walk3, Sem4 | definitions: generic step computation, walks `EW`, semantics `TblOK`, `InstOK`, `ESound` |
| EWLemmas | EW walk calculus, EW.decomp (cut of Lemma E1) |
| LbSound | `lbW_sound` (Lemma E1, DP validated by potential check), `twTabRec_sound` |
| Forms | `Form` values, `NF_ok` (Lemma E5 certificates for k ≥ K0), **Lemma E2** `E2` (towers, all n ≥ 4) |
| E3a/E3b/E3c/E3 | **Lemma E3**: reduce/cat/tok/junc soundness, `gate_mem`, `expand_sound`, `lookAt_sound`, `topE_sound` |
| CompInv | `checkStep_shift` (step depends on m only via parity for m ≥ 4) |
| IntInst, SymInst, SymOK | instances + `instN_ok`, `instS_ok`, `tblOK_shift`, `tblOK_junction`, `beta_closed`, `obj_closed` |
| PEBasic..PEBranch, StepSound | **Proposition E** `step_sound`, `step_sound'` |
| Final | `conj2_of_lower`, `C_even_ge`, `D_odd_ge` |
| Run/I1..I13, Run/S0..S5 | `decide +kernel` checks; times 3 s (I1) … 228 s (I11), S0..S5 ≈ 290–310 s each |
| Main2 | `intOK`, `symOK`, `lower_B`, `lower_obj`, **`conjecture2`** |

## Trust base / caveats
- Lean kernel + Mathlib + the ../lean development (Defs, Upper, ThmI, ...), which `../lean/build.sh` checks.
- Python generators (gen/) only produce data tables; every table entry is checked by the kernel.
- Faithfulness of `Conjecture2` to the paper is the ../lean faithfulness.md question (unchanged here).

## Re-check
`./build.sh` (full rebuild in dependency order; Run files one at a time by default, see the RAM note in build.sh), or after a build:
`./lc.sh Axioms.lean`.
