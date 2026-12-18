# STATUS: Lean formalisation of the Mehiri conjecture proofs (proof.md)

Last full rebuild: 2026-12-18. `./build.sh` rebuilds every file from scratch in about 1.5 min and prints the axiom report.
Toolchain: Lean 4.33.1 + Mathlib; the environment variable `FC` must point to a project where `lake env` works (see the top-level README).
No `sorry`, `admit`, `native_decide`, new `axiom`, `implemented_by` or `extern` anywhere in `Mehiri/`
(`grep -n "sorry\|admit\|native_decide\|^axiom\|implemented_by\|extern" Mehiri/*.lean` is empty).
Two `set_option`s are used: `maxRecDepth 100000` (AnchorArith, a `decide` on the small cases) and
`maxHeartbeats 1000000` (Main.detA_bound, a 256-case `omega`). Both are resource limits, not trust changes.

## Per theorem (file: statement; axioms)

All of the following print `[propext, Classical.choice, Quot.sound]` (reach_cons_delete: `[propext, Quot.sound]`).
The full output of `./lc.sh Mehiri/Axioms.lean` is pasted below.

| milestone | Lean name (file) | statement |
|---|---|---|
| M1 | `A B C D`, `Conjecture1/2/3` (Defs.lean), `a b c d h3 h4` (Seqs.lean) | definitions, see faithfulness.md; Table 1 rows checked by `decide` |
| M1 | `B_eq_small` (ThmI) | `B n = b n` for `n ≤ 9` |
| M1 | `A_eq_small` (ThmI) | `A n = a n` for `n ≤ 10` |
| M2 | `conjecture3` (ThmE), `conjecture3' : Conjecture3` (ThmI) | `∀ n ≥ 7, h4 n ≤ min (b n) (min (c n) (d n))` (Theorem E) |
| M3 | `A_le B_le C_le D_le` (Upper) | `A n ≤ a n` etc., all n, via explicit legal move sequences (Algorithms 1-4) |
| M4 | `reach_cons_delete` (Puzzle) | deletion lemma: a k-move path for `p::x → q::y` gives one for `x → y` of length `≤ k − [p≠q]` |
| M4 | `geodesic_top_moves`, `parity_geodesic_top` | on a shortest path the largest disc moves ≤ 2 times, 0 times if same peg (Prop. 3.1/3.2) |
| M4 | `geodesic_single` | if every two-move itinerary is longer than the distance, every geodesic has `topMoves = [(p,q)]` |
| M5 | `thmH_arith`, `thmI_arith_b/c/d` (AnchorArith) | the finite exact inequalities of anchor_a.py, for all m (Theorem H(iii)/(iv), Theorem I comparisons) |
| M5 | `anchor` (AnchorStep) | Proposition 10.1 for every m ≥ 1 (anchor lower bounds for `d(0^m, z)`, z in the gate set, and `β_m ≤ B_m`) |
| M5 | `detA_bound` (Main) | Proposition 10.2: every detour path for (a) has length ≥ (10.4) |
| M5 | `thmH` (Main) | **Theorem H**: `A (m+1) = 2 * B m + 1` for all m |
| M5 | `detB detC_odd detC_even detD_odd detD_even` (ThmI) | Theorem I / G.1 / G.2 lower bounds: Det > optimum for (b), (c), (d) |
| M5 | `conjecture1 : Conjecture1` (ThmI) | **Conjecture 1 for every n ≥ 1, all four objectives** (Theorem I) |
| extra | `conj2a_iff_conj2b` (ThmI) | `A (m+1) = a (m+1) ↔ B m = b m` (Theorem H item 3) |

## Lines of Lean (`wc -l`)

| file | lines | content |
|---|---|---|
| Seqs.lean | 112 | sequences, anchor system (10.3), bound (10.4), Table 1 checks |
| ThmE.lean | 264 | Theorem E (Conjecture 3), Lemma 7.1, G.1/G.2 arithmetic |
| AnchorArith.lean | 277 | anchor_a.py inequalities for all m |
| Puzzle.lean | 522 | generic puzzle, paths, distance, itineraries, normal forms (Prop. 3.2), deletion lemma, geodesic lemmas, class projection |
| ThreePeg.lean | 234 | classical three-peg facts (connectivity, towers, F1-F4) |
| Defs.lean | 73 | the paper's puzzle, objectives, optima, Conjectures 1-3 |
| Parity.lean | 181 | parity-specific: class injectivity, projections of the standard states, mirror, (2.1) |
| Upper.lean | 285 | Algorithms 1-4 as legal move sequences: upper bounds |
| Anchor.lean | 184 | gate sets, anchors Ψ, three-peg anchor inequalities |
| AnchorStep.lean | 246 | Proposition 10.1 (induction step, base, all m) |
| Main.lean | 216 | Proposition 10.2, Theorem H |
| ThmI.lean | 315 | Theorem I, G.1/G.2 lower halves, Conjecture 1, small cases |
| Axioms.lean | 36 | `#print axioms` report |
| **total** | **2945** | |

## What is kernel-checked vs not

- Kernel-checked (all n): Conjecture 1 (all four objectives), Conjecture 3, Theorem H (`A_{n} = 2B_{n−1}+1`),
  the upper bounds `X_n ≤ x_n`, Proposition 10.1 (`β_m ≤ B_m`), Proposition 10.2, all the Det lower bounds of
  Theorems G and I, and the deletion / at-most-two-moves lemmas. Small cases `B_n = b_n` (n ≤ 9) and `A_n = a_n` (n ≤ 10).
- Not formalised in this directory: Conjecture 2 / Theorem J; it is kernel-checked in `../lean2`. `C_n = c_n` and `D_n = d_n` have no
  small cases in Lean, because no state-graph BFS was run in the kernel.
- The faithfulness of the definitions to the paper is argued in faithfulness.md (by quotation), not proved
  against a second, independent encoding of the puzzle.
- Credit: the statements are Mehiri's (arXiv:2510.22361, Conjectures 1 and 3). The proofs follow proof.md
  (Theorems E, H, I; Propositions 3.1, 3.2, 10.1, 10.2; Lemma 7.1).

## `#print axioms` output (verbatim, `./lc.sh Mehiri/Axioms.lean`)

```
'Mehiri.A' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.B' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.conjecture3' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.conjecture3'' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.A_le' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.B_le' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.C_le' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.D_le' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.reach_cons_delete' depends on axioms: [propext, Quot.sound]
'Mehiri.geodesic_top_moves' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.geodesic_single' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.parity_geodesic_top' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.thmH_arith' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.thmI_arith_b' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.thmI_arith_c' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.thmI_arith_d' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.anchor' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.beta_le_B' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.detA_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.thmH' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.detB' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.detC_odd' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.detC_even' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.detD_odd' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.detD_even' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.conjecture1' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.conj2a_iff_conj2b' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.B_eq_small' depends on axioms: [propext, Classical.choice, Quot.sound]
'Mehiri.A_eq_small' depends on axioms: [propext, Classical.choice, Quot.sound]
```
