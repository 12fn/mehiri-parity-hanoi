# Adversarial audit of Theorem J (Mehiri's Conjecture 2 for all n), gate3 lower-bound proof

Auditor: Claude Opus 5.5 subagent (automated, not a human referee). Date: 2026-12-18, 13:15–14:00 UTC.
Scope: `proof.md` §§0–8, 10 (Theorems H and I, numerically only), 11; `gate3/derivation.md`; `gate3/gen.py`,
`h3walk.py`, `closed_forms.py`, `cert.py`, `fit.py`; the problem statement in arXiv:2510.22361v2 (HTML).
I did not edit any of the prover's files. The prover's code was run only from a scratch copy.

## Verdict: SOUND WITH FIXABLE GAPS

I found no counterexample, no invalid inequality and no failing step. Every inequality used to build the relaxation is a
valid lower bound for every n, and the step has no hidden dependence on m. My own implementation, written from
`derivation.md` before I read `gen.py`, reproduces the prover's integers exactly (β_m, obj_m for every m ≤ 140, and the
three profiles **pointwise on every gate state** for m ≤ 14). I also wrote my own all-m symbolic certificate, built
on my own code and a different anchor representation, and it passes: **MY CERTIFICATE OK**.

The gaps are in presentation and verification, not in the mathematics:

1. The proof that "one symbolic run covers a residue class" is still an argument made by reading code, not a lemma.
   It is now supported by two independent programs.
2. The step is still defined by a program; the thousands of itineraries are not written out anywhere.
3. A few statements in the documentation are inconsistent with each other (listed under Minor below).

None of these can make the theorem false. What it would take to raise "computer-assisted + automated audits" to a
publishable proof is at the end.

## 1. Mathematical check (step 1)

The model and the objectives match the paper (arXiv HTML v2). The pegs are N1, N2, O (odd discs only) and
E (even discs only). Objective (b) puts the evens on E and the odds on O; (c) puts the odds on O and the evens on N2;
(d) puts the odds on N2 and the evens on E. The recurrences for a, b, c, d are those of the paper's Proposition 1,
and Conjecture 2 is stated "for every n ≥ 0". The paper's Table 1 values agree with my `cand()`.

I checked each ingredient for validity at every n, not only for small n:

- **Lemma 2.1, Cor. 2.2, Lemma 2.3, (2.1), Prop. 3.1/3.2.** These are correct and elementary. Class projection is
  valid at every size, because moves of odd and even discs are disjoint and each class sees the classical
  three-peg rule.
- **Lemma G3.1 (constrained three-peg walks).** The proof is correct. An event with δ = 0 blocks the largest disc D
  and constrains the smaller discs with δ = 0; an event with δ ≥ 1 exempts D and passes δ − 1 down. At a cut the
  smaller discs form the tower on the third peg (F2). An event realised exactly at a cut can be attributed to either
  side consistently. The statement is exact, so it is also a valid lower bound. I implemented it independently
  (`walk3.py`) and it matches a plain layered BFS on 4000 random instances with n ≤ 6 and up to 5 events, including
  δ > 0.
- **Section 3 look-ahead.** The induction on k' − lo is right in both cases: the case p = q is Prop. 3.1(1), and
  the case p ≠ q enumerates all free digits of the gate nodes. The restriction to lo discs only enlarges the sets.
  Minimising each class's walk separately over the intermediate states is valid because min of a sum ≥ sum of the
  mins. The node sets restricted to lo are products over the classes, so the completion rule even evaluates
  min_w[Ψ(w) + LB(w, z')] exactly.
- **Tokens / "peg p empty" events.** A node in G(X', j) with X' ≠ X has class-X digits in {j, 1}, so peg 2 − j
  carries none of the class-X discs ≤ lo. This is the event (2 − j, 0), correct. Merging consecutive equal events,
  and deleting head or tail events that the fixed endpoint already satisfies, are exact operations (W4).
- **Anchor lemma / first legs.** F_{m−1}, and SI_{m−1} mirrored through σ (an automorphism that fixes sep), bound
  d(source, w) by κ + cost(a, po, w_c|lo). These are configurations on exactly the class-c discs ≤ lo = m − 4.
  Concatenating at the true state w_c|lo, which satisfies w's event, is W1. This is valid.
- **Conditioning on the top three digits.** cond(z) uses (z_m, z_{m−2}) for type I and z_{m−1} for type II.
  Disc m − 1 (type I) or disc m (type II) is fixed at 2, so these really are the three largest digits.
  For SII the **extension** stores anchors derived for z_{m−3} = t as (κ, a·t, po⁺). W5 makes these exact for
  targets with z_{m−3} = t (all δ ≥ 1, so the largest disc is never constrained). Keeping the anchors of the other
  value of t can only lower the min. This is valid. I checked W5 numerically as part of `walk3`, and a mutation that
  swaps t is caught by BFS (see below).
- **Constrained three-peg costs of towers.** All 22 closed forms cost_n(T_a, pegs, T_b) = 2^n + C are proved by
  induction on n, in my run as well as theirs: the base is n = 6, checked numerically for n = 6..11, and the step for
  n ≥ 7 is one symbolic peel. Example: cost(T_0, (0), T_0) = 2^n. The obvious path takes the largest disc 0 → 1 with
  the rest on 2, and back.
- **β_m.** Det_b ≥ β_{m−1} + 2·2^μ follows from Theorem G.3, which I re-derived. In Dir, (A) uses
  d(w, sep) = d(sep, w) and reversal (W7). w_low has digits in {1, 2}, so the event (0, 0) is legitimate.
  max(A_τ, B_τ) bounds the min over w ∈ τ. This is valid.
- **obj_m.** It bounds d(0^m, t_m) = C_m (m odd) or D_m (m even) in full, Det included. This is valid.
- **Theorems G.1/G.2/G.3, H, I and the reduction in Theorem J.** I re-derived G.1, G.2, G.3 and the three Det bounds
  of Theorem I. I evaluated (10.3)/(10.4) in exact integers for n ≤ 1500. Theorem H holds there with an asymptotic
  margin of (10.4)/(2b+1) → 1.0802, and the Theorem I inequalities hold. (10.4) ≤ the exact Det_a for n ≤ 29.
  Prop. 10.1 has no violation against my BFS on all of 𝒯_m for m ≤ 13. I checked the ten pairwise d³ bounds of
  Prop. 10.2 by hand. Assembling A_n, B_n, C_n, D_n from β = b and obj = c/d is correct.

## 2. Independent implementation (step 2), written before reading gen.py

The files are in `audit-opus/`.

- `walk3.py`: constrained walks (my own Lemma G3.1 Dijkstra) with a BFS self-test. `python3 walk3.py 4000`:
  0 mismatches.
- `mystep.py`: the step of derivation.md §§2–4, with its own itinerary enumeration, summaries, completion rule,
  extension, β, obj and pruning. Pruning checks all pairs, so it does not depend on order. My summaries also strip
  events satisfied by the adjacent tower, so my anchor sets differ in form from gen.py's: 18/23 constants per
  residue against their 19/26.
  - `python3 mystep.py 140`: **β_m = b_m and obj_m = c_m (m odd) / d_m (m even) for every m ≤ 140.** The values
    are identical to `gate3/out_gen_140.txt` for all 140 levels (0 mismatches).
  - Extended run to m = 600: β_m = b_m and obj_m = candidate at **all 600 levels** (`out_mystep_600.txt`).
- `validate_bfs.py`: my own BFS of H_m on the *physical* four-peg puzzle. It checks my three profiles against exact
  distances on **every** state of 𝒯_m and 𝒯'_m, plus β_m ≤ B_m and obj_m ≤ the exact value, for **m ≤ 15**.
  Result: 0 violations, β_m = B_m and obj_m = exact at every m (`out_validate_bfs_15.txt`).
- `cross_check.py`: pointwise comparison with gen.py's profiles on every gate state for m ≤ 14: **0 differences**
  (`out_cross_check.txt`).
- `mutate.py`: 12 mutants, each making one term too large by 1 or corrupting tokens or extension; the BFS validator
  catches all 8 that touch a binding term (`out_mutate.txt`). The 4 it does not catch raise the detour (Det)
  branches, which are never binding (Conjecture 1 behaviour), so they are not evidence of a weak validator.
- `mysym.py`: **independent all-m certificate for my own code.** It contains my own Form class (same sign criterion,
  re-derived), my own symbolic configurations and peel-cost, and a fit of *my* anchors on 20..140. Its parts:
  - **S:** for every residue r, the symbolic run of `mystep.step` maps my closed forms of residue r − 1 exactly onto
    those of residue r, at representatives m = 36..41, 90..95 and 1002..1007.
  - **Heights:** the anchor tower heights are asserted (family input and step output) against #free-class discs
    ≤ m − 3, and 2^μ is asserted against 2^{⌊(m−1)/2⌋}.
  - **X:** 186 symbolic costs checked against `walk3` at k = 15, 16, 22.
  - **T:** 22 tower forms proved by induction.
  - **B:** the integer run equals the closed forms at m = 28..36.
  - **R:** the β/obj forms satisfy the b, c, d recursions and match at m = 28..40.
  - My β/obj forms are **identical** to the prover's table in derivation.md §5.2. Result: `MY CERTIFICATE OK`
    (`out_mysym.txt`, 17 s).
- `mutate_cert.py`: each input closed-form constant of my family is perturbed by +1 or −1 (γ), or by +1/7 (α).
  - Result: 141 of 351 perturbed families are rejected by part S.
  - The other 210 perturbations are not rejected, because those input anchors do not bind in that step: the output
    family is unchanged whether their constant is raised or lowered. The output does not depend on them, so their
    values cannot carry an error.
  - This does not weaken the induction. Part S checks every *output* constant of every level, and part B pins the
    real values at the base. So every anchor's closed form is still proved at every level as an output of the
    previous step.
  - The test shows that part S is sensitive wherever sensitivity matters. It is not a test of the inputs that do
    not bind.

## 3. Review of gen.py, h3walk.py, cert.py (step 3)

- **gen.step against derivation §4.** I compared it line by line: the F terms (q = 2 Dir/Det, q = 1 Dir/Det),
  SI (q = 1, q = 2 Dir/Det), SII (Dir/Det plus extension via `cst`/`ext`/`shift`), β (A and B), obj and pruning.
  All match, and the integers and pointwise profiles agree with my independent code.
  - Events in gen are (p, δ = number of exempt largest discs). `NumB.cost` converts them correctly to h3walk's
    (p, scope = n − δ).
- **h3walk.** It is correct: clamping min(h, n), blocking iff h ≥ n, and stripping head and tail events.
  `float('inf')` is safe because every value is ≪ 1e308. The old 10^18 sentinel bug is gone.
- **Residue-class claim (weak point 2).** gen.step depends on m only through cls(i) = i % 2 of absolute disc
  indices (parity and relative positions), lo = m − 4, hi = m − 3, k − lo = 3, relative conditions via `rel`, and
  the backend (tower heights, 2^μ, cost). I found no caps, table sizes or absolute-m branches. Dict and set
  behaviour on Forms is consistent: distinct forms are never equal at any k ≥ K0, because any difference that
  vanishes somewhere would raise `Incomparable`.
  - Pruning only checks against already-kept anchors, which looks order-dependent. It is not: the sort is by κ
    first and dominance needs κ' ≤ κ, so the result is the canonical set of non-dominated anchors.
  - Every primitive commutes with evaluation at k. So for every m ≡ r (mod 6) with ⌊m/2⌋ ≥ 15, the integer run
    takes the same branches. The code-reading argument is correct, and my own code supports it independently.
- **Weak point 3 (2^μ and anchor heights).** I pinned both for **their** run as well (`cross_check.py` part 2):
  - `SymB.two_mu.at(k) = 2^{⌊(m−1)/2⌋}`;
  - every output anchor of `gen.step` on SymB has height #free-class discs ≤ m − 3, at m = 36..41 and 90..95;
  - `family()`'s reconstruction at level m + 1 assigns the same heights.

  Result: True.
- **cert.py.**
  - `Form.sign` is a correct criterion for integer k ≥ K0.
  - In part T (simultaneous induction over all keys), `WORKLIST` grows during the proof loop, so every key used is
    proved.
  - The base is m = 30 and the symbolic step needs k ≥ 15, i.e. m ≥ 30 (m = 31 is the first step), so the
    induction is closed. Part B also checks 31–36, which is redundant.
  - Part R's identities are right: b_m = obj_{m−1} + 2^{⌊(m−1)/2⌋}, c_{2k+1} = b_{2k−1} + (5/2)2^k − 1,
    d_{2k} = b_{2k−2} + (3/2)2^k − 1.
  - **Nothing is circular.** The closed forms are fitted and are used only as the hypothesis of an induction whose
    base (B) is checked against the integer run, whose step (S) is checked symbolically, and whose candidate
    identification (R) is checked separately. No candidate value b, c, d feeds the step.
  - I re-ran `cert.py` from a scratch copy: CERTIFICATE OK in 32 s.
- **Exactness.** All comparisons in cert are on Fractions. gen uses Python ints. No floats appear except INF.

## 4. Sanity against exact optima (step 4)

- β_m and obj_m never exceed the exact optima: they equal B_m and C_m/D_m exactly in `scripts/out/boundary_28.txt`
  for n ≤ 28 (exact, from the prover's C program), and in my BFS for m ≤ 15.
- Profile values never exceed the exact distance on any gate state for m ≤ 15 (my BFS) and m ≤ 19 (their
  validate run).

## 5. Issues by severity

**Critical / soundness:** none found.

**Major (presentation; needed before anyone calls this a proof outside the team):**

1. The step is specified by about 150 lines of Python. Prop. G3.2 proves the abstract step valid, but no document
   ties each code branch to a displayed inequality. This audit shows a second implementation written from the text
   gives identical integers and pointwise profiles, which strongly reduces the risk but is not a proof.
   - Fix: extract the per-parity list of anchors (about 20) and, for each, the attaining itinerary or itineraries.
   - Or formalise the step (Lean), which is about 150 lines of definitions.
2. "A symbolic run with uniformly certified comparisons equals the integer run for every m in the class" is stated
   informally (derivation §5.2 part S). It is true, for the reasons in §3 above. It should be written as a lemma
   with explicit hypotheses:
   - every primitive commutes with evaluation;
   - every comparison is either an identity or strict uniformly;
   - no absolute-m dependence;
   - pinned heights and 2^μ.
3. External input: the upper bounds A_n ≤ a_n etc. for all n come from the paper's Proposition 1 (simulated here
   for n ≤ 22 only). That is legitimate to cite, but the claim should say so explicitly. It already does in
   proof.md §11 proviso 5.

**Minor (documentation inconsistencies; no effect on correctness):**

4. derivation.md §5.1 says "14 to 21 anchors per level", but out_gen_140.txt shows 24 at odd levels (3+2+1+3 + 3+4+1+5
   + 1+1). proof.md §11 says "at most 24". Fix §5.1.
5. `closed_forms.py` has `M0 = 20` (the fit start) while cert.py uses `M0 = 30` (the base). They mean different
   things; label them.
6. gen.Ctx.finish ignores the `pre` events and first tower of the non-anchor class without asserting that they are
   empty. They always are, because that chain starts with w's tower token. Ignoring them would in any case only
   weaken the bound, so it is safe. An assert would document it.
7. The "Independent audit" paragraph in derivation.md §6 and proof.md §11 proviso 4 describe automated referees;
   this report is a third automated one. None of them is a human referee, and the write-up should keep saying so.

## 6. Bottom line

The lower-bound system is valid for all n. The code implements it. The residue-class induction is correct and is
now reproduced by an independent implementation and certificate. Within the limits of automated checking, Theorem J
(Conjecture 2 for all n) stands. The remaining work is to make it human-checkable (anchor and itinerary tables, or
Lean), not to fix anything.
