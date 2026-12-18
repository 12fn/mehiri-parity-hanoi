# gate3: an anchor system with three levels of look-ahead, exact for objectives (b), (c), (d)

Continuation of `../proof.md` (notation of its Sections 1–3 and 10). Written 2026-12-18.

**Status in one paragraph.** The Dir parts of the Gate Lemma (proof.md Section 9) — B_n ≥ b_n for all n, C_n ≥ c_n for n odd,
D_n ≥ d_n for n even — are obtained here from a finite anchor system in the style of Proposition 10.1, in which every
second leg is expanded by three levels of Proposition 3.2 before class projection. The result is **computer-assisted**:

- for each fixed m, `gen.py` computes rigorous lower bounds (Proposition G3.2 below is the proof that every term it
  produces is a valid bound); it gives β_m = b_m and the bound c_m / d_m for every m ≤ 140 (`out_gen_140.txt`);
- for all m ≥ 30, `cert.py` proves by induction, in exact rational arithmetic, that the anchor constants are given by
  closed forms α·2^k + β·k + γ (k = ⌊m/2⌋) on the residue classes of m mod 6, and that these closed forms give b_m, c_m, d_m
  (Theorem G3.3).

Together with Theorems G, H, I and the upper bounds of Section 4 this gives Conjecture 2 for every n. What this rests on,
and what has *not* been independently checked, is listed in Section 6. Nothing here has been reviewed by a second person
or formalised.

---

## 1. Constrained walks in the three-peg graph

H³_n is the classical three-peg graph on configurations x ∈ {0,1,2}^n (x_i = peg of the i-th smallest disc), d³ its
distance. An **event** is a pair e = (p, δ): a configuration u *satisfies* e if none of its discs, except possibly the δ
largest ones, is on peg p. (δ = 0: peg p is empty.) For a sequence ev = (e_1, …, e_r) put

  cost(x, ev, y) := min { d³(x,u_1) + d³(u_1,u_2) + … + d³(u_r, y) : u_i satisfies e_i },

the length of a shortest walk from x to y that passes, in this order, through configurations satisfying e_1, …, e_r.
cost(x, (), y) = d³(x, y). Obvious properties:

- (W1) for any u: cost(x, ev, u) + cost(u, ev', y) ≥ cost(x, ev·ev', y), and if u satisfies the event e then
  cost(x, ev, u) + cost(u, ev', y) ≥ cost(x, ev·(e)·ev', y) (concatenate the walks); if u is a fixed configuration,
  min over walks through u is exactly cost(x, ev, u) + cost(u, ev', y);
- (W2) if ev' is a subsequence of ev then cost(x, ev', y) ≤ cost(x, ev, y);
- (W3) cost(x', ev, y) ≤ d³(x', x) + cost(x, ev, y);
- (W4) an event satisfied by x may be deleted at the head of ev, one satisfied by y at the tail; equal consecutive events
  may be merged;
- (W5) if x, y have the same largest disc digit t and no event involves the largest disc (all δ ≥ 1), then
  cost(x, ev, y) = cost(x⁻, ev⁻, y⁻) where ⁻ removes the largest disc and lowers every δ by 1 (delete the moves of the
  largest disc from a walk: Lemma 2.3 for three pegs; conversely keep it fixed);
- (W6) the mirror σ (pegs 0 ↔ 2) gives cost(σx, σev, σy) = cost(x, ev, y).

- (W7) reversal: cost(x, ev, y) = cost(y, reverse(ev), x) (walks are reversible).

**Lemma G3.1 (recursion on the largest disc).** Let n ≥ 1, D the largest disc, x = x⁻·p, y = y⁻·q. Say that e = (π, δ)
*blocks* peg π if δ = 0. Consider the directed graph on the nodes (d, i, s), d ∈ {0,1,2} the peg of D, 0 ≤ i ≤ r the
number of events already realised, s ∈ {start, T_0, T_1, T_2} the last prescribed configuration of the n − 1 smaller
discs, with

- an edge (d, i, s) → (d', i', T_l) for every d' ≠ d, l the third peg, and i' ≥ i such that none of e_{i+1}, …, e_{i'} blocks d,
  of weight 1 + cost(s, (e⁻_{i+1}, …, e⁻_{i'}), T_l) (n − 1 discs; s = start means x⁻; e⁻ = (π, max(δ − 1, 0)));
- a final edge from (q, i, s) to the sink, if none of e_{i+1}, …, e_r blocks q, of weight cost(s, (e⁻_{i+1}, …, e⁻_r), y⁻).

Then cost(x, ev, y) is the length of a shortest path from (p, 0, start) to the sink.

*Proof.* Take a walk realising cost(x, ev, y), with chosen times t_1 ≤ … ≤ t_r at which the events are satisfied. D moves
some number of times; when D moves from d to d' the smaller discs form the tower on the third peg l (F2). An event that
blocks π can be satisfied only while D is not on π, and then the smaller discs satisfy e⁻; an event that does not block
(δ ≥ 1) concerns only the smaller discs. Cut the walk at the moves of D: between two cuts the smaller discs go from a
prescribed configuration (x⁻ or a tower) to a tower (or to y⁻), realising the events that fall in the interval, and D
stays on a peg not blocked by them. (An event realised exactly at a cut may be attributed to either side.) So the walk
has at least the length of a path in the graph. Conversely a path in the graph, with optimal walks of the smaller discs
for each edge, is a walk of the required kind. ∎

`h3walk.py` implements this recursion (Dijkstra on the graph, memoised) after the reductions (W4). It is compared with a
direct breadth-first search on the layered graph H³_n × {0..r} for 6000 random instances with n ≤ 6, r ≤ 4
(`python3 h3walk.py 6000`: 0 mismatches). T_j denotes the tower on peg j.

## 2. Profiles

For m ≥ 0 put φ = class of m, c = the other class (= class of m + 1 and of m − 1). Two gate sets per level:

- type I: 𝒯_m = G_m(c, 2) (as in Section 10): class c is the tower on 2, the free class is φ (discs m, m − 2, …);
- type II: 𝒯'_m = G_m(φ, 2): class φ is the tower on 2, the free class is c (discs m − 1, m − 3, …).

For z in one of them, cond(z) := the digits of the *free* discs i > m − 3 of z (two digits z_m, z_{m−2} for type I, one
digit z_{m−1} for type II; fewer when m ≤ 3), and z_low := the free-class digits of the discs ≤ m − 3. A **profile** is a
finite set 𝒜[τ] of anchors (κ, a, po) for every value τ of cond, where κ is an integer, a a three-peg configuration of
the free discs ≤ m − 3, and po a sequence of events; its value is

  Ψ(z) := min { κ + cost(a, po, z_low) : (κ, a, po) ∈ 𝒜[cond(z)] }.

Three profiles per level: F_m (claim: d_m(0^m, z) ≥ Ψ(z) on 𝒯_m), SI_m (d_m(sep_m, z) ≥ Ψ(z) on 𝒯_m), SII_m
(d_m(sep_m, z) ≥ Ψ(z) on 𝒯'_m), and two integers β_m (claim: B_m ≥ β_m) and obj_m (claim: d_m(0^m, t_m) ≥ obj_m, where t_m ∈ 𝒯_m
has its free class on 1; t_m is the target of (c) if m is odd and of (d) if m is even).

**Pruning.** An anchor (κ, a, po) may be removed from 𝒜[τ] if 𝒜[τ] contains (κ', a', po') with po' a subsequence of po and
κ' + d³(a', a) ≤ κ: then κ' + cost(a', po', z) ≤ κ' + d³(a', a) + cost(a, po', z) ≤ κ + cost(a, po, z) by (W3), (W2); Ψ is
unchanged.

**Mirror.** For w ∈ G_m(c, 0), σw ∈ 𝒯_m and d(sep_m, w) = d(sep_m, σw) ≥ min κ + cost(σa, σpo, w_low) over
𝒜[cond(σw)] of SI_m (Lemma 2.5, (W6)).

## 3. Second legs: three levels of Proposition 3.2, then class projection

Fix a level k and a level lo ≤ k (in the step for level m: k = m − 1, lo = max(m − 4, 0), so k − lo = 3 when m ≥ 4).
A *node* is sep or a gate element all of whose free digits on the discs i > lo are specified ("descriptor"); its
digits on all discs i > lo are then known. For two nodes X, Y at level k' (lo ≤ k' ≤ k) define the finite set E(X, Y, k') of
pairs (itinerary, constant) recursively:

- k' = lo: the single itinerary (X, Y) with constant 0;
- X_{k'} = Y_{k'}: E(X, Y, k' − 1) (Proposition 3.1(1));
- X_{k'} = p ≠ q = Y_{k'}, r the third position: for every element U of Γ_{k'}(p, q), with all choices of its free digits on
  the discs lo < i < k', the concatenations of E(X, U, k' − 1) and E(U, Y, k' − 1) with constant + 1; and for every U_1 ∈ Γ_{k'}(p, r),
  U_2 ∈ Γ_{k'}(r, q) likewise the concatenations of three with constant + 2.

By Proposition 3.2 and induction on k' − lo, for all states x, y of H_{k'} matching the nodes X, Y

  d_{k'}(x, y) ≥ min over (X = N_0, N_1, …, N_t = Y; C) ∈ E(X, Y, k') and over states u_i ∈ N_i of  C + Σ_i d_lo(u_{i−1}|lo, u_i|lo)

(the restriction of an element of G(c', j) to lo discs is an element of G_lo(c', j): free digits may be chosen
arbitrarily below lo, which only enlarges the set over which we minimise). By (2.1),
d_lo(u|lo, v|lo) ≥ d³(u_odd, v_odd) + d³(u_even, v_even) on the discs ≤ lo. For a class X and a node N the X-part of u|lo, u ∈ N, is

- the tower T_j if N ∈ G(X, j), the tower T_1 if N = sep — a **tower token**;
- a configuration with digits in {j, 1}, i.e. satisfying the event (2 − j, 0), if N ∈ G(X', j) with X' ≠ X — an **event token**.

So along an itinerary the class-X moves are at least the cost of a walk through the tokens of N_0, …, N_t in order, which
splits at the tower tokens: Σ cost(T_a, events between, T_b) over consecutive tower tokens (W1), plus the two ends.
`gen.py` (class `Ctx`) stores E(X, Y, k') as a table: (summary of the class-0 tokens, summary of the class-1 tokens) ↦ smallest
constant, a summary being either ('o', events) (no tower token) or ('c', events before the first tower, first tower, last
tower, events after the last tower), the costs between the first and the last tower being added to the constant.
Keeping the smallest constant among itineraries with the same pair of summaries loses nothing.

## 4. The anchor system

**Proposition G3.2.** Define F_m, SI_m, SII_m, β_m, obj_m by F_0 = SI_0 = SII_0 = {(0, ∅, ())}, β_0 = 0 and the step below.
Then for every m ≥ 0 the five claims of Section 2 hold.

*Step and proof.* Induction on m; m = 0 is trivial. Let m ≥ 1, k = m − 1, lo = max(m − 4, 0), μ = number of φ-discs below m
(so 2^μ = 2^{⌊(m−1)/2⌋}). The gates of disc m are Γ(0,1) = G_{m−1}(φ, 2) = 𝒯_{m−1}, Γ(1,2) = G_{m−1}(φ, 0) = σ𝒯_{m−1},
Γ(0,2) = {sep_{m−1}}. Every first leg below ends in a state w of 𝒯_{m−1} or σ𝒯_{m−1}; its free class is c, the specified
digits of the node of w are exactly cond(w) at level m − 1, and by induction (and the mirror)

  (first leg) ≥ κ + cost(a, po, w_c|lo) for some (κ, a, po) in the relevant 𝒜[cond(w)].

**Completion rule.** Suppose a term is C_0 + (first leg to w) + (second legs from w through nodes to an end node Z), where the
second legs are bounded as in Section 3, with total constant C. Let X_v be the class in which the final answer is left as a
function of the end state (the free class of Z; none if Z = sep). Then:

- class c (the class of the anchor): the walk a → po → w_c → tokens. If the token sequence (starting with the event token of
  w, ending with the tower token of Z when c ≠ X_v) contains a tower, the part up to the first tower T_{a1} costs ≥
  cost(a, po·pre, T_{a1}) (W1), the towers in between are in C, and if c = X_v the part after the last tower T_b is
  ≥ cost(T_b, post, z_low): new anchor (T_b, post). If it contains no tower (then c = X_v): ≥ cost(a, po·events, z_low): new
  anchor (a, po·events).
- class φ: its token sequence starts with the tower token of w; all costs between towers are in C; if φ = X_v the part
  after the last tower gives the new anchor (T_b, post).
- events (0, δ) at the tail of a new anchor are deleted: z_low has digits in {1, 2} (W4).

The term is then ≥ κ' + cost(a', po', z_low) with κ' = C_0 + κ + C + (cost up to the first tower). This is `Ctx.finish`.

Let z = z'·q be the target (q the digit of disc m), all free digits of z' on the discs > lo being specified.

*F_m* (z ∈ 𝒯_m, so z' ∈ 𝒯'_{m−1}, X_v = φ; q ∈ {1, 2}). By Proposition 3.2:
- q = 2, Dir (0 → 2 at sep_{m−1}): 1 + B_{m−1} + d(sep_{m−1}, z') ≥ 1 + β_{m−1} + κ + cost(a, po, z_low), (κ, a, po) ∈ SII_{m−1}[cond(z')].
- q = 2, Det (0 → 1 at w_1 ∈ 𝒯_{m−1}, 1 → 2 at w_2 ∈ σ𝒯_{m−1}): 2 + F_{m−1}(w_1) + d(w_1, w_2) + d(w_2, z'): completion rule with
  the itineraries E(w_1, w_2, k)·E(w_2, z', k), for every choice of the specified digits of w_1, w_2.
- q = 1, Dir (0 → 1 at w ∈ 𝒯_{m−1}): 1 + F_{m−1}(w) + d(w, z'): completion rule with E(w, z', k).
- q = 1, Det (0 → 2 at sep_{m−1}, 2 → 1 at w ∈ σ𝒯_{m−1}): 2 + B_{m−1} + d(sep_{m−1}, w) + d(w, z'): completion rule with the
  mirrored anchors of SI_{m−1} and E(w, z', k); C_0 = 2 + β_{m−1}.
The new anchors are configurations of the φ-discs ≤ lo, which are the φ-discs ≤ m − 3; the specified free digits of z are
z_m and those of z', i.e. cond(z) at level m.

*SI_m* (source sep_m, z ∈ 𝒯_m, z' ∈ 𝒯'_{m−1}).
- q = 1: d(sep_m, z) = d(sep_{m−1}, z') (Proposition 3.1(1)): the anchors of SII_{m−1}[cond(z')].
- q = 2, Dir (1 → 2 at w ∈ σ𝒯_{m−1}): 1 + d(sep_{m−1}, w) + d(w, z'): completion rule, mirrored anchors of SI_{m−1}.
- q = 2, Det (1 → 0 at w ∈ 𝒯_{m−1}, 0 → 2 at sep_{m−1}): 2 + d(sep_{m−1}, w) + d(w, sep_{m−1}) + d(sep_{m−1}, z') ≥ 2 + 2(2^μ − 1) + κ + cost(a, po, z_low),
  (κ, a, po) ∈ SII_{m−1}[cond(z')]: the μ φ-discs below m go tower 1 → tower 2 → tower 1 (class projection).

*SII_m* (source sep_m, z = z'·2 ∈ 𝒯'_m, z' ∈ 𝒯_{m−1}, X_v = c).
- Dir (1 → 2 at w ∈ σ𝒯_{m−1}): 1 + d(sep_{m−1}, w) + d(w, z'): completion rule, mirrored anchors of SI_{m−1}.
- Det (1 → 0 → 2, second move at sep_{m−1}): ≥ 2·2^μ + κ + cost(a, po, z'_low), (κ, a, po) ∈ SI_{m−1}[cond(z')].
Here the anchors are configurations of the c-discs ≤ m − 4 and the specified digits of z' are z_{m−1}, z_{m−3}, whereas a
profile of level m is conditioned on z_{m−1} only. **Extension:** an anchor (κ, a, po) obtained for z_{m−3} = t is stored as
(κ, a·t, po⁺) (disc m − 3 put on t on top of a; every δ raised by 1). For a target with z_{m−3} = t,
cost(a·t, po⁺, z_low) = cost(a, po, z_low without disc m − 3) by (W5), so the anchors derived for t give the bound;
the anchors derived for the other value of z_{m−3} are also in 𝒜[z_{m−1}], which can only lower the minimum Ψ. So Ψ is a
valid bound (this is the "regularisation within the classes of the three largest digits" of `explore/vregc.py`).

*β_m.* B_m = min(Dir, Det) with disc m going 0 → 1. Det_b(m) = B_{m−1} + 2·2^μ ≥ β_{m−1} + 2·2^μ (Theorem G.3).
Dir = 1 + min over w ∈ 𝒯_{m−1} of d(0^{m−1}, w) + d(w, sep_{m−1}). For w with given specified digits τ, two bounds hold:
(A) d(w, sep_{m−1}) = d(sep_{m−1}, w) ≥ SI_{m−1}(w), hence
 d(0, w) + d(w, sep) ≥ min over anchors (κ_1, a_1, po_1) ∈ F_{m−1}[τ], (κ_2, a_2, po_2) ∈ SI_{m−1}[τ] of κ_1 + κ_2 + cost(a_1, po_1·(0,0)·reverse(po_2), a_2)
(the walk a_1 → w_low → a_2; w_low has digits in {2, 1}); (B) the completion rule with E(w, sep_{m−1}, k) (no X_v). So
Dir ≥ 1 + min_τ max(A_τ, B_τ) and β_m := min of the two.

*obj_m* := min { κ + cost(a, po, T_1) : (κ, a, po) ∈ F_m[(1, 1)] } = Ψ(t_m).

After the step every 𝒜[τ] is pruned (Section 2). ∎

For m ≤ 4 the same text applies with lo = 0 and fewer than three levels of look-ahead (all digits are specified).

**Remark (the step as an operation on functions).** Forget anchors and regard the profiles of level m − 1 as functions
Ψ^F, Ψ^{SI}, Ψ^{SII} on the gate sets, and let LB(x, y) be the look-ahead bound of Section 3 minimised over itineraries and
waypoints (this is LB_3 of Section 9.1). The step computes, for z = z'·q:

    F_m(z'·2)  = min( 1 + β_{m−1} + Ψ^{SII}(z'),  2 + min_{w_1 ∈ 𝒯, w_2 ∈ σ𝒯} [Ψ^F(w_1) + LB(w_1, w_2) + LB(w_2, z')] )
    F_m(z'·1)  = min( 1 + min_{w ∈ 𝒯} [Ψ^F(w) + LB(w, z')],  2 + β_{m−1} + min_{w ∈ σ𝒯} [Ψ^{SI}(σw) + LB(w, z')] )
    SI_m(z'·1) = Ψ^{SII}(z'),   SI_m(z'·2) = min( 1 + min_{w ∈ σ𝒯} [Ψ^{SI}(σw) + LB(w, z')],  2·2^μ + Ψ^{SII}(z') )
    SII_m(z'·2) ≤ min( 1 + min_{w ∈ σ𝒯} [Ψ^{SI}(σw) + LB(w, z')],  2·2^μ + Ψ^{SI}(z') )
    β_m = min( 1 + min_τ max( min_{w ∈ τ} [Ψ^F(w) + Ψ^{SI}(w)], min_{w ∈ τ} [Ψ^F(w) + LB(w, sep)] ),  β_{m−1} + 2·2^μ )

(𝒯 = 𝒯_{m−1}; τ runs over the classes of 𝒯 with the same specified digits). Each right-hand side is a lower bound for the
corresponding distance by Proposition 3.2, Lemma 2.5, Theorem G.3 and class projection, *whatever* valid lower bounds
Ψ are inserted; the anchors and the completion rule are only a way to evaluate these minima without enumerating the
2^{m/2} gate states (each minimum over w is over a product of an explicit finite set of specified digits and a set
{j,1}^f of low digits, and the latter minimum is a constrained three-peg walk). `test_step.py` recomputes the right-hand
sides by brute force over all gate states (profile values of level m − 1 from `gen.py`, LB from `explore/bnd.py`) and
compares with the anchors of level m on every gate state: identical for F, SI, β and also (equality, not only ≤) for
SII, for all m ≤ 19.

`gen.py` is a line-by-line implementation of this step (function `step`), written over a "backend" that supplies the
integers 2^μ, the towers of the two classes at level lo, and `cost`.

## 5. Results

### 5.1 Each fixed m (integers)

`python3 gen.py 140` (0.5 s per level): for every m ≤ 140, **β_m = b_m and obj_m = c_m (m odd), d_m (m even)**
(`out_gen_140.txt`). After pruning there are at most 5 anchors per condition, 14 to 21 anchors per level in total; every
anchor is a tower, or a tower with one more disc on top, followed by at most four events; the pattern has period 2 in m.

Soundness test (not part of the proof): `python3 gen.py 19 validate` compares the three profiles with the exact
distances (`explore/bnd.py`) on **all** states of 𝒯_m and 𝒯'_m for m ≤ 19: no violation, equality at 14–35 states per
profile from m = 10 on, β_m = B_m (`out_validate_19.txt`). `python3 test_extra.py` re-runs the generator for m ≤ 11 with
the three-peg costs computed by breadth-first search instead of Lemma G3.1: identical output.

Component tests (not part of the proof): `test_lb3.py` — the look-ahead expansion of Section 3 as implemented in `gen.Ctx`
equals the brute-force LB_3 of `explore/bnd.py` on all pairs of boundary states of the levels 4, …, 11 (36481 pairs at
level 11); `test_step.py` — see the Remark in Section 4.

What goes wrong with simpler systems (measured): with look-ahead 0 (Section 10) exactness is lost at m = 10; with
look-ahead 3 but anchors without events (the events after the last tower dropped by the triangle inequality) it is lost
at m = 11 for (c) and m = 12 for (b). With events kept the system is exact as far as computed.

### 5.2 All m: closed forms

`fit.py` fits κ = α·2^k + β·k + γ, k = ⌊m/2⌋, on each residue class of m mod 6 to the output of `gen.py` (three points
determine the form; it then matches all levels 20 ≤ m ≤ 140). The anchor sets (conditions, shapes, events) have period 2;
the constants of SI, SII have β = 0 and period 2; those of F, β_m, obj_m have β = −2/3 and period 6. The file
`closed_forms.py` lists, per residue, 19 (m even) or 26 (m odd) constants. In particular

| m mod 6 | β_m | obj_m |
|---|---|---|
| 0 | (19/7)·2^k − (2/3)k − 19/7 | (20/7)·2^k − (2/3)k − 20/7 |
| 1 | (27/7)·2^k − (2/3)k − 20/7 | (31/7)·2^k − (2/3)k − 24/7 |
| 2 | (19/7)·2^k − (2/3)k − 58/21 | (20/7)·2^k − (2/3)k − 64/21 |
| 3 | (27/7)·2^k − (2/3)k − 64/21 | (31/7)·2^k − (2/3)k − 67/21 |
| 4 | (19/7)·2^k − (2/3)k − 53/21 | (20/7)·2^k − (2/3)k − 65/21 |
| 5 | (27/7)·2^k − (2/3)k − 65/21 | (31/7)·2^k − (2/3)k − 71/21 |

**Theorem G3.3 (computer-assisted).** For every m ≥ 30 the profiles F_m, SI_m, SII_m and the numbers β_m, obj_m defined by the
closed forms of `closed_forms.py` satisfy the five claims of Section 2, and β_m = b_m, obj_m = c_m (m odd), obj_m = d_m (m even).

*Proof (what `cert.py` checks; exact rational arithmetic, no floats).* A *form* is f(k) = α·2^k + β·k + γ with rational
coefficients. For forms, "f > g for all k ≥ K_0" is certified by: (f − g)(K_0) > 0, α_f ≥ α_g and (α_f − α_g)·2^{K_0} + (β_f − β_g) ≥ 0
(then f − g is non-decreasing from K_0 on). The class `Form` decides every comparison by this criterion (or by identity
of coefficients) and raises an error if neither f > g, f = g nor f < g is certified; no error occurs.

- **T (three-peg costs of towers).** For the 22 triples (a, pegs, b) that occur: cost_n(T_a, events "peg p_i empty", T_b) = A·2^n + C for
  all n ≥ 6 (all have A = 1; e.g. cost(T_0, (0), T_0) = 2^n, cost(T_0, (0,2), T_2) = 2^n + 1; list in `out_cert.txt`). Proof:
  induction on n; n = 6 by `h3walk`; for n ≥ 7 the graph of Lemma G3.1 has edge weights 1 + cost_{n−1}(tower, events, tower),
  which are forms in k = n by the induction hypothesis, and the shortest path is computed with certified comparisons
  (label-correcting algorithm; every branch is the same for all n ≥ 7) and equals the claimed form.
- **Costs of other shapes.** A configuration "explicit digits on top of a tower of k − e discs" is peeled disc by disc with
  Lemma G3.1 until towers with δ = 0 events remain (table T; the script asserts k − e ≥ 6). Same remark on comparisons.
- **S (induction step).** For each residue r and K_0 = 15: the step of Section 4 — the *same function* `gen.step`, run with
  the backend `SymB` in which 2^μ, the tower heights and all constants are forms in k = ⌊m/2⌋ — applied to the closed-form
  profiles of residue r − 1 (rewritten in k: ⌊(m−1)/2⌋ = k − 1 if m is even, k if m is odd) returns, after pruning, exactly
  the closed-form profiles, β and obj of residue r (same conditions, shapes, events, and identical coefficients).
  The control flow of `step` depends on m only through the parity of m and through comparisons of numbers; all comparisons
  are certified for every k ≥ 15; hence for every m ≡ r (mod 6) with ⌊m/2⌋ ≥ 15, i.e. m ≥ 31, the run is, verbatim, the proof
  of Proposition G3.2 for level m with the closed forms of level m − 1 as induction hypothesis. (The heights are
  n_c, n_φ = k − 2, k − 2 for m even and k − 2, k − 1 for m odd; 2^μ = 2^{k−1}, 2^k.) The script repeats the run with a second
  representative of each residue (identical result).
- **B (base).** At m = 30 (and 31, …, 36) the integer output of `gen.py` — valid by Proposition G3.2 — coincides with the
  closed forms.
- **R (candidates).** The forms of β and obj satisfy, as identities of forms, β_m = obj_{m−1} + 2^{⌊(m−1)/2⌋},
  obj_m = β_{m−2} + (5/2)·2^k − 1 (m = 2k + 1), obj_m = β_{m−2} + (3/2)·2^k − 1 (m = 2k), which are the recursions of
  b_m, c_m (m odd), d_m (m even) from Section 1; and they agree with b, c, d at m = 28, …, 36.

B and S give the five claims for all m ≥ 30 by induction; R gives the equalities. ∎  (`out_cert.txt`: CERTIFICATE OK, 1 minute.)

### 5.3 Consequence

**Corollary G3.4 (computer-assisted).** For every n ≥ 1: B_n = b_n; C_n = c_n; D_n = d_n; A_n = a_n. That is, Conjecture 2
of the paper holds for all n.

*Proof.* B_n ≥ β_n = b_n: `gen.py` for n ≤ 140 (or Theorem B for n ≤ 29), Theorem G3.3 for n ≥ 30; B_n ≤ b_n is Section 4.
C_n for n odd and D_n for n even: d(0^n, t_n) ≥ obj_n = c_n resp. d_n in the same way (this bounds min(Dir, Det), so
nothing more is needed about Det), and ≤ by Section 4. C_n for n even and D_n for n odd: Theorem G.1, G.2 give
C_n = B_{n−1} + 2^{(n−2)/2} = b_{n−1} + h(⌊(n−1)/2⌋) + 1 = c_n and D_n = B_{n−1} + 2^{(n−1)/2} = b_{n−1} + h(⌊(n−1)/2⌋) + 1 = d_n,
by the definitions of c_n (n even) and d_n (n odd) in Section 1. A_n = 2B_{n−1} + 1 = 2b_{n−1} + 1 = a_n by Theorem H. ∎

## 6. What is rigorous, what is computer-assisted, what is only tested

**Proved on paper (this file):** Lemma G3.1; the validity of every term of the step (Proposition G3.2), for every m, as a
statement about the abstract step.

**Computer-assisted, exact (integers / Fractions):**
- β_m = b_m, obj_m = c_m / d_m for m ≤ 140: one run of `gen.py`. Rigorous for each such m *provided `gen.py` implements the
  step of Section 4 and `h3walk.py` implements Lemma G3.1*.
- Theorem G3.3 for all m ≥ 30: `cert.py`, with the same proviso, plus the correctness of the class `Form` (the comparison
  criterion above) and of the symbolic peeling `scost`.

**Only tested (evidence for the proviso, not proof):** the generator's level-m profiles equal the brute-force evaluation of the step (Remark of Section 4) on every gate state for m ≤ 19; its look-ahead expansion equals brute-force LB_3 on all boundary pairs up to level 11; profiles ≤ exact distances on all gate states for m ≤ 19;
`h3walk` against BFS on random instances; generator with BFS costs for m ≤ 11; symbolic costs against `h3walk` at
k = 15, 16; mutation of three closed-form constants makes part S fail; agreement of the fitted forms with `gen.py` at all
levels 20 ≤ m ≤ 140.

**A bug found and fixed during this work (kept here as a warning).** `h3walk.py` first used the sentinel 10^18 for
"infinity"; the distances exceed 10^18 from m = 123 on and the generator then silently returned wrong values (deficits appeared; the cause was the
sentinel, not the mathematics) for m ≥ 123. The sentinel is now `float("inf")`; all outputs in this folder were
regenerated afterwards. The certificate never used numbers of that size (its integer runs stop at m = 36 and n = 10).

**Independent audit (a second Claude agent, same day, read-only, about 10 minutes; not a human referee).** It read
`h3walk.py`, `gen.py`, `cert.py`, `fit.py` against this file, wrote its own BFS of H_m on physical pegs (profiles ≤ exact
distances on all gate states, m ≤ 11), tested `Form.sign` on 20000 random forms and `scost` against `h3walk` on 400
random shapes with scoped events, and reported no soundness error. Its remarks, all of which stand:
(i) no closed-form anchor carries an event with δ > 0 and part S never exercises the δ > 0 branch of `scost` (it is
tested only by random instances); (ii) part S compares anchors by shape (explicit digits, tower peg) and not by tower
height; the heights are fixed by construction (k − e[φ] for F, SI; k − e[c] + 1 for SII at level m, which is what
`family()` assumes at level m + 1) — checked by hand, not by the script; (iii) part S' runs the same code and is not
independent evidence for the m-uniformity of `step`, which rests on reading the code; (iv) with `float("inf")` the
solver relies on the sink being reachable (it always is).

**Gaps / things a referee must check.**
1. No independent review. The argument "a symbolic run with certified comparisons is a proof for all m in the residue
   class" (part S) is sound in principle but relies on `gen.step` having no dependence on m other than parity, relative
   disc indices, and the backend numbers; I checked this by reading the code and by running two representatives, not
   by a formal argument about the program.
2. The write-up of Proposition G3.2 describes the step in words; the authoritative definition is the code. A fully
   human-checkable proof would list the ~20 anchors per parity and the finitely many itineraries that attain or bound
   each of them (as Section 10 does for five sequences); this list was not extracted. The number of itineraries examined
   by the program per level is in the thousands, so the proof is not hand-checkable as it stands.
3. External inputs used and not re-proved here: Proposition 3.2, (2.1), Theorem G.3 (Det_b), Theorems G.1, G.2, H, and the
   upper bounds of Section 4 (Proposition 1 of the paper), all from `../proof.md`.
4. The closed forms were *guessed* by fitting; this is harmless (part S and B prove them), but the period 6 and the
   coefficient −2/3 have no conceptual explanation here.
5. Nothing is claimed about Conjecture 4 (numbers of optimal solutions).

## 7. Files and reproduction

```
cd gate3
python3 h3walk.py 6000            # Lemma G3.1 against BFS
python3 gen.py 140                # Section 5.1  -> out_gen_140.txt  (70 s)
python3 gen.py 19 validate        # soundness against the exact metric on whole gate sets -> out_validate_19.txt (2 min)
python3 gen.py 140 dump prof.pkl && python3 fit.py prof.pkl 6 20 closed_forms.py   # guess the closed forms
python3 cert.py                   # Theorem G3.3 -> out_cert.txt  (1 min)
python3 test_extra.py 11          # extra tests
python3 test_lb3.py 11            # Section 3 against brute-force LB_3 -> out_test_lb3.txt
python3 test_step.py 19           # the step against its brute-force definition on all gate states -> out_test_step.txt
```

- `h3walk.py` — constrained three-peg walks (Lemma G3.1), with BFS self-test.
- `gen.py` — the anchor system (Proposition G3.2); `step` is shared by the integer backend `NumB` and by `cert.SymB`.
- `fit.py`, `closed_forms.py` — fitted closed forms (period 6).
- `cert.py` — the certificate (parts S, S', X, T, B, R).
- `out_*.txt` — outputs of the runs above.
