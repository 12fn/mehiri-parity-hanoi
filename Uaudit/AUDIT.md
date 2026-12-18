# Referee audit of `U/proof.md` (statement (U) for all n ≥ 7; corrected Conjecture 4 of Mehiri)

Auditor: automated agent (Opus), 2026-12-18. Not a human referee. I read `U/proof.md`, `conj4/proof.md`, the parts of
`extract/extraction.md` that `U/proof.md` relies on (Sections 1–5), and all of `U/check_U.py` and
`U/check_rigidity.py`. I re-ran both checkers and wrote three independent test scripts (listed at the end). I did not
modify anything outside `Uaudit/`, used no network, and no job went above about 1 GB of RAM.

## Overall verdict

**SOUND as a computer-assisted proof, with minor gaps. Nothing is WRONG.** The paper parts specified in the request
hold up. I checked the two rigidity inductions line by line, including both deadlock arguments, and they are correct.
The branch split is exhaustive. The step from "the path lies in the X-branch" plus rigidity to (U) is valid.
`check_U.py` checks what Section 4 says it checks. The exemption is decided by provenance and by exact equality, and
tag merging only ever makes it more conservative.

Independent evidence:

- **Branch bounds.** Every composite bound was compared with the true minimum length of paths in its branch, computed by
  constrained BFS of H_n written from scratch. This was done for n = 7..13, for all 5 branches of (c)/(d) and all 7
  branches of (b). Every bound is ≤ the true value, and many are equal to it. Every non-X branch is strictly above the
  optimum.
- **Symbolic mode against integer mode.** For every residue, the symbolic forms evaluated at k = ⌊n/2⌋ give exactly the
  same set of excess values as the integer run, at all 25 levels n = 36..60 for each objective.
- **Rigidity.** An independent full-state enumeration of the legal shuffles confirms Propositions 2.3 and 2.4 for
  n ≤ 20. This includes the base cases n = 4, 5 (R_cd) and n = 6, 7 (R_b).

The remaining trust is in the extraction's step engine (class `Step`), which is copied, not re-implemented, at levels
above 13. It is the same engine that Theorem J's certificate already depends on.

## Verdicts by claim

| # | Claim | Verdict |
|---|---|---|
| 1 | Classical facts (Uni), (Alt), (Par), (H), (T), (Del) | SOUND |
| 2 | Lemma 2.1: class geodesics, lengths b_n − b_{n−3} and c_n/d_n − b_{n−2}, paths of length L are exactly the legal shuffles | SOUND |
| 3 | Lemma 2.2: deleting discs 1 and 2 | SOUND |
| 4 | Proposition 2.3 (R_cd): induction step and both deadlock cases | SOUND |
| 5 | Proposition 2.4 (R_b): induction step, cases φ_0 = 1 and φ_0 = 2 | SOUND |
| 6 | Section 3.1: the branch split is exhaustive | SOUND (nit G2) |
| 7 | Proposition 3.1 (i): the bounds are valid branch by branch | SOUND |
| 8 | Proposition 3.1 (ii): a term list may replace a table for one more level | SOUND |
| 9 | Proposition 3.2: Lemmas E4–E6 extend to two chained steps | SOUND as an argument (gap G3: tags are not mentioned) |
| 10 | Theorem 4.1 and `check_U.py`: does the code check what the text says? | SOUND |
| 11 | Theorem 5.1: from "every optimal path is in the X-branch" plus rigidity to (U), n ≥ 7 | SOUND |
| 12 | Corollary 5.2: the corrected Conjecture 4 for all n | SOUND, but the dependencies are under-reported (gap G1) |
| 13 | The trust statement (Section 6) | Accurate. The residual engine trust is stated honestly (G4). |

## Details

### 1–3. Section 2.1, Lemma 2.1, Lemma 2.2

- **(Uni).** The induction proof given is correct. With 3 pegs and pairwise-distinct positions, D moves at most
  twice. The comparison of the two-move case, d(x', T_t) + 2^j > d(x', T_v) + 2^{j−1}, follows from
  d(x', T_v) ≤ d(x', T_t) + h(j−1).
- **(T), (H) for f ≥ 3.** I re-derived these by hand. They match the 7-move transfer of the 3-tower.
- **Lemma 2.1 (i), (ii).** I re-derived the class geodesics by hand: μ is forced first because the smaller discs of
  that class already sit on the third peg. I also redid the length algebra for both parities and for (c)/(d):
  - n = 2j: 3h(j−1) + h(j−2) + 3.
  - n = 2j+1: 3h(j−1) + h(j) + 3.
  - (c): 2h(j) + h(j−1) + 2.
  - (d): 3h(j−1) + 2.

  All match the recurrences in `cand()` and the main file.
- **Lemma 2.1 (iii).** Correct. Both targets are perfect states for each class, so each class geodesic is unique.
- **Lemma 2.2.** Correct: the classes are preserved under i ↦ i − 2, X(n) and the target map to X(n−2) and its target,
  and each transfer loses its smallest disc.

### 4. Proposition 2.3 (R_cd)

I checked every step.

- **The prefix of Q before ν.** After the deletion and the induction hypothesis, the moves of Q before ν are moves of
  β_0 alone, and by (Alt) that prefix is empty or ε_0. If it is ε_0, then N_x = N2, because ν needs N1 free. (Par) then
  forces b odd, so b ≥ 3 and (H) applies.
- **Case β_0 = 1.**
  - All of R precedes ε_0, since R's last move puts disc 2 on N2.
  - After ν the next moves are forced: y_1, then ε_1, then e_0 to E (it cannot go to N1).
  - Then e_1 = (4: N2→N1) is blocked by discs 1 and 3, and y_2 = (5: O→N2) is blocked by disc 4. This is a genuine
    deadlock, because these are the only candidate next moves of the two sequences.
- **Case β_0 = 2.**
  - Disc 1's last move of R comes after ε_0, and no A-disc ≥ 3 moves in (ε_0, ν).
  - ε_1 needs disc 1 on O, so δ_0 = (1: N2→O) comes first, and then x_1 = (3: N2→N1) by (H).
  - After ε_1, x_1 is blocked by disc 2 and y_2 by disc 3. Deadlock.
- **Hypotheses.** b ≥ 2 for n ≥ 6, and the counts a = b and a = b + 1 are right.

### 5. Proposition 2.4 (R_b)

- **The suffix of S_φ after ν.** The suffix argument and the identification N_u = N2 are correct. Using (T) with
  s = N2, t = P_φ, u = N2, w = N1 gives exactly the 7 displayed moves. f ≥ 3 for n ≥ 8.
- **Order of events.** δ_{M−1} precedes x_M, which precedes ν (x_M is a move of disc φ_1 ≥ 3), so φ_0 sits on N2 from
  δ_{M−1} until after ν.
- **Case φ_0 = 1.**
  - The last arrivals of discs 2 and 4 on N2 fall in I = (x_{M−1}, δ_{M−1}), disc 4 first.
  - Disc 4 cannot come from N1 (discs 1 and 3 are there), so it comes from E. Disc 2 is then on N1 under disc 1, and
    is frozen until δ_{M−1}.
  - After δ_{M−1}, disc 1 blocks N2. So disc 2 never reaches N2: contradiction.
- **Case φ_0 = 2.**
  - Disc 3's last arrival on N2 is in I and comes from O, which puts disc 1 on N1.
  - By (T) for Q, disc 1 then makes only its final move, to N2, before ν.
  - δ_{M−1} = (2: N1→N2) needs disc 1 on O: contradiction.
- **Hypotheses.** κ ≥ 3 for odd n ≥ 9, and κ ≥ 2 for even n ≥ 8 (so discs 2 and 4 exist).

Both propositions are also confirmed by complete enumeration for n ≤ 22 (their script) and n ≤ 20 (my independent
script).

### 6. Exhaustiveness of the branch split (Section 3.1)

- **(c)/(d).** t_n has disc n at 1, so disc n moves 0→1 (B3) or 0→2→1 (B4). (I1) gives at most two moves with distinct
  positions. In B3 the gate is 𝒯_{n−1} = G_{n−1}(class n, 2), so w_{n−1} ∈ {1, 2}. Disc n−1 therefore moves, at most
  twice with distinct positions: (α) 0→2, (β) 0→1→2, (γ) 0→1, (δ) 0→2→1. That list is complete.
- **(b).** sep_n has disc n at 1. Det is 0→2→1. In Dir, z_{n−1} ∈ {1, 2}:
  - z_{n−1} = 2 is bounded by the table, whatever disc n−1 did.
  - z_{n−1} = 1 splits into "once" (then disc n−2 ∈ {1, 2} in 𝒯_{n−2}, split again into (α)–(δ)) and "twice" (0→2→1).

  That list is complete too.
- **The code covers every listed branch.**
  - `F1_terms` loops over all w in W2 (= Γ_n(0,1)) for B3, and all w in W0 for B4.
  - `check_b` covers the table pairs for every condition with z_{n−1} = 2. These are all present: parts I and S fail on
    a missing condition, and a missing SI key raises a KeyError, which counts as failure.
  - Det is checked separately.
- **G2 (nit, wording).** Section 3.1 applies (I1) "to sub-paths". The sub-path before disc n's move is a path in
  H_{n−1}, because disc n at the bottom of N1 imposes no constraint, and it is shortest because π is. Main file
  Proposition 3.1(1) / Lemma 2.3 should be cited for this. It is correct as it stands.

### 7–8. Proposition 3.1

- **(i).** The four tags are attached in `Step.run` at exactly the four displayed inequalities (B1)–(B4): lines 250,
  256, 258, 261.
  - Every reduction inside a tag happens inside one call of `finish`/`chain` for one branch and one w (or one
    (w_1, w_2) pair). It keeps the smallest constant for an identical summary, which only lowers bounds.
  - There is no cross-branch pruning: `full_F_terms` keeps every term and merges only identical (κ, a, po).
- **(ii).** Correct. In the completion rule the first-leg anchor enters only through "first leg ≥ κ + cost(a, po, w_c|lo)"
  and through (W1)/(W3)/(W4). That includes the `'same'` case, where the new anchor is (a, po·events). The heights
  match, and `Eng.cost` asserts equal disc counts on every call.
- **Applying (i) through (ii).** For a given path, the first leg is ≥ the value of the minimising term τ* of its own
  branch at the actual w. The checker tests every τ of the branch against every itinerary, so the minimising one is
  among them.

My BFS test checks this empirically and independently of the engine: the minimum composite bound of each branch never
exceeds the true minimum length of paths with that exact move pattern. Results are in `out_branch_bfs_7_9.txt` and
`out_branch_bfs_10_13.txt`. A few rows, as (bound / true):

| n | (c)/(d) γ | (c)/(d) δ | (b) n−2 γ | X-branch | "n twice" |
|---|---|---|---|---|---|
| 13 | 288 / 303 | 356 / 371 | 271 / 278 | 276 / 276 (c), 240 / 240 (b) | equal in every n tested |

### 9. Proposition 3.2 (symbolic evaluation)

The argument is right. Lemmas E4 and E6 are statements about the displayed recursion with arbitrary finitely many
anchor triples, and a term list is such a set of triples. The levels line up:

- **(c)/(d), n ≥ 32.** The tables of level n − 2 are closed forms (n − 2 ≥ 30, junction checked by part J). The step at
  level n − 1 is certified for k_{n−1} ≥ 15, and the bound at level n for k_n ≥ 15.
- **(b), n ≥ 33.** The tables of level n − 3 ≥ 30 are closed forms, and the steps at levels n − 2 and n − 1 are
  certified the same way.
- **Comparisons.** Every comparison inside `Eng.cost`, `expand`, `chain` and `finish` goes through `lt`, which raises
  `Incomparable` (and the checker then FAILS) unless the comparison is certified by Lemma E5.
- **Strictness and exemption.** Strictness uses `sign() > 0`, certified, and an undecided result counts as not
  strict. Exemption needs exact zero coefficients.
- **Lemma E2.** Re-proved in part T for up to 16 events (38 tower costs). The run uses at most 11 events. The smallest
  tower is k − 3 discs.

**G3 (gap, presentation; fixable in one sentence).** The exemption depends on the provenance tags of the level-(n−1)
(or n−2) terms. Proposition 3.2 should say that the tag of each term scheme is part of the scheme, and is therefore
uniform over the residue class. That follows from Lemma E4.2, which says the branch of every term corresponds one to
one. As written, Proposition 3.2 speaks only of values ("all composite values V are the values at k of finitely many
forms"), and the exempt or not-exempt classification is left implicit.

The empirical check is complete over the tested range: `sym_vs_int.py` shows that the set of (excess, exempt-flag)
pairs from the symbolic run, evaluated at k = ⌊n/2⌋, equals the set from the integer run at every n = 36..60 of every
residue, for both objectives (`out_sym_vs_int.txt`).

I also measured the configurations the symbolic engine meets: at most 1 explicit disc on top of a tower (`shapes.py`).
Lemma E6(1)'s appeal to Table 3 shapes therefore still covers the chained step.

### 10. Does `check_U.py` check what `proof.md` says?

Yes. I read the branch split (`F1_terms`, `check_cd`, `check_b`) and the strictness test line by line.

- **`check_cd`.**
  - `F1_terms(only_ones=True)` builds F_n[(1,1)], the condition of t_n: free digits of class n equal to 1, and
    `assert len(terms) == 1`.
  - Each value is κ + cost(a, po, T_1) − obj_n, which is bound (obj).
  - A value is exempt only if `prov == ('F1Dir', frozenset({'F2Dir'}))` and the difference is exactly zero. Anything
    else must be strictly positive. `ntight ≥ 1` is also required.
- **`check_b`.**
  - The composite terms of F_{n−1}[(1, t)] are combined with every SI_{n−1}[(1, t)] anchor by (βA), as
    1 + κ + κ_2 + cost(a, po·E_0·rev(po_2), a_2) − β_n.
  - Identical terms are merged, and a merged term is exempt only if *all* its provenances are X.
  - The table pairs for z_{n−1} = 2 are all required to be strict, and so is Det (β_{n−1} + 2·2^μ − β_n).
- **Tag merging.** In both functions, merging can only remove an exemption, never create one.
- **Mutation tests.** M11 (no exemption) and M12 (exempt F2Det instead) are rejected. This shows that the tight branch
  really is F2Dir, and only F2Dir.
- **Re-run.** I re-ran `check_U.py` (ALL OK, 114 s) and `check_rigidity.py 22 11` (ALL OK). Apart from timings,
  `check_U.py`'s output is identical to the shipped `out_check_U.txt` (`rerun_check_U.txt`, `rerun_check_rigidity.txt`).

### 11. Theorem 5.1 (the logic chain)

The proof shows that a non-X branch cannot hold any optimal π, so π lies in the X-branch. On that branch the move that
takes disc n−2 (for (b)) or n−1 (for (c)/(d)) from 0 to 2 happens at sep_{lower} with the larger discs still on N1, so π
visits X. The rest of the chain:

1. The part before X is ≥ d(0, X) = B_{n−3} ≥ b_{n−3}, by (P1) three times and the lower bound of Theorem J.
2. The part after X is ≥ L, by class projection.
3. The total |π| ≤ b_n = b_{n−3} + L, by (I2) and Lemma 2.1.
4. So the part after X has length exactly L. It is a legal shuffle, and rigidity places ν at z_b. The same argument
   works for (c)/(d).

Every element of E_b(n) is the crossing of some optimal path, which gives E_b(n) = {z_b(n)}. The argument is valid.

My constrained BFS confirms the conclusion independently for 7 ≤ n ≤ 13: every non-X branch has true minimum above the
optimum, and the X-branch attains it.

### 12. Corollary 5.2

**G1 (gap, dependency accounting; fixable).** Status row 10 and Corollary 5.2 cite only "conj4 Corollary 4.5 (which uses
Conjecture 2)". But conj4 Corollary 4.5 goes through Theorem 4.3 and Lemmas 4.1 and 4.2, which use:

- the counting formula (1.1), which needs Theorem I (Dir < Det), or for n ≥ 7 the strictness of the Det branches, which
  the U-certificate itself provides;
- Theorem H step (ii), Proposition 10.1 and Lemma 7.1 (Lemma 4.1);
- Lemma 3.1 of conj4;
- conj4 Theorem 5.1, which uses Theorems G.1, G.2 and H.

None of these is in doubt here, but the sentence "Theorem I is not needed" is true for (U) only, not for Corollary 5.2.

**Fix.** List these dependencies in row 10. Alternatively, note that for n ≥ 7 the Det-branch strictness in Theorem 4.1
replaces Theorem I in (1.1).

### 13. Trust statement (Section 6)

It is accurate. **G4 (residual trust, not a gap).** The term enumeration (`Step`) at large levels is the extraction's
code, copied. My independent checks have limits:

- The BFS test is independent of it only for n ≤ 13.
- The symbolic-against-integer test checks internal consistency of one engine, not correctness.

An independent re-implementation of `Step`, or a formalisation, is still the open item, as `proof.md` itself says. I
found no evidence of an error in the engine: at n ≤ 13, several branch bounds are exactly tight against BFS, which a
buggy engine would be unlikely to produce by accident.

## Gaps (summary)

- **G1 (fixable, bookkeeping).** Corollary 5.2 under-reports its dependencies (Theorem I, Theorems G and H,
  Proposition 10.1, Lemma 7.1, conj4 Lemma 3.1 via conj4 Corollary 4.5 and Theorem 4.3). Fix: list them, or use the
  certificate's Det-strictness in place of Theorem I for n ≥ 7.
- **G2 (nit).** Section 3.1 should state why the sub-path before the largest disc's move is a shortest path of H_{n−1}:
  the bottom disc does not constrain the smaller ones, and π is shortest.
- **G3 (fixable, presentation).** Proposition 3.2 should say that provenance tags are part of the uniform term schemes
  (Lemma E4.2), because the exemption depends on them. Confirmed empirically for n = 36..60.
- **G4 (residual trust, acknowledged in `proof.md`).** The step engine is not independently re-implemented. This trust
  is shared with Theorem J.

## Files in `Uaudit/`

| File | What it does | Output |
|---|---|---|
| `branch_bfs.py` | Constrained BFS of H_n, with its own move rule, giving the true minimum per branch, compared with the branch minima of `check_U`'s composite values (n = 7..13) | `out_branch_bfs_7_9.txt`, `out_branch_bfs_10_13.txt` (ALL OK) |
| `sym_vs_int.py` | Symbolic forms evaluated at k compared with integer runs, n = 36..60, both objectives | `out_sym_vs_int.txt` (ALL OK) |
| `shuffles.py` | Independent full-state enumeration of legal shuffles, n ≤ 20 | `out_shuffles.txt` (ALL OK) |
| `shapes.py` | Shapes met by the symbolic engine | printed only: at most 1 top disc |
| (none) | Re-runs of the shipped checkers | `rerun_check_U.txt`, `rerun_check_rigidity.txt` |

Run the scripts with `python3 -B` so that no `__pycache__` is written into `U/`.
