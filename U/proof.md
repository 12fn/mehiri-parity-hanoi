# Statement (U): the optimal crossing is unique, for every n ≥ 6

Source of the conjecture: E.-M. Mehiri, *The Parity-Constrained Four-Peg Tower of Hanoi Problem and Its State Graph*,
arXiv:2510.22361v2; Theor. Comput. Sci. 1088 (2026) 116283, Conjecture 4. This file continues `../conj4/proof.md`
("conj4"), `../proof.md` ("the main file") and `../extract/extraction.md` ("the extraction"); their notation and
results are used under their names. Written 2026-12-18 by an automated agent. **Not read by a human. Not formalised.**

**(U)** For every n ≥ 6: E_b(n) = {z_b(n)}; E_c(n) = {z_c(n)} if n is odd; E_d(n) = {z_d(n)} if n is even
(conj4, Corollary 4.5: in every optimal solution of (b), of (c) with n odd, of (d) with n even, the smaller discs are in
the canonical configuration when the largest disc moves).

## Status

**(U) for all n ≥ 31 has a computer-assisted proof (Theorem 5.1): a paper argument plus a finite certificate checked by
`check_U.py`.** The same argument and certificate give (U) for 7 ≤ n ≤ 30 again, independently of the exact computation of
conj4 Theorem 6.1. With conj4 Corollary 4.5 this gives the corrected Conjecture 4 for all n (Corollary 5.2). No step is
known to be missing. What has *not* happened: no human has read the proof, nothing here is kernel-checked, and the
checker's engine for the lower-bound step is a copy of the extraction's, not an independent implementation (Section 6).

| # | Claim | Range | How it is established |
|---|---|---|---|
| 1 | L(X_b, sep_n) = b_n − b_{n−3}, L(X_cd, t_n) = c_n/d_n − b_{n−2}; every path of that length from X to the target is a legal shuffle of two fixed sequences | all n ≥ 6 / n ≥ 4 | paper proof (Lemma 2.1); identity also checked n ≤ 200 (`check_U.py` part L); distances by BFS n ≤ 11 |
| 2 | Rigidity R_cd: on every shortest path X_cd → t_n disc n moves at the canonical configuration | all n ≥ 4 | paper proof by induction (Proposition 2.3); base n = 4, 5 by enumeration; enumeration of all legal shuffles agrees for n ≤ 22 (`check_rigidity.py` part B) |
| 3 | Rigidity R_b: on every shortest path X_b → sep_n disc n moves at the canonical configuration | all n ≥ 6 | paper proof by induction (Proposition 2.4); base n = 6, 7 by enumeration; enumeration agrees for n ≤ 22 |
| 4 | Branch bounds: a path in a given branch is at least as long as the composite terms of that branch | all n | paper proof (Proposition 3.1), from Proposition E of the extraction applied twice |
| 5 | One symbolic evaluation covers a residue class of n mod 6 | n ≥ 33 (b), n ≥ 32 (c), (d) | paper proof (Proposition 3.2), from Lemmas E4–E6 of the extraction |
| 6 | Certificate: every branch that does not pass through X has composite bound > optimum | (b): n = 7..32 in integers, n ≥ 33 symbolically; (c)/(d): n = 7..31 in integers, n ≥ 32 symbolically | finite computation, exact arithmetic: `check_U.py` parts UB-int, UB-sym, UCD-int, UCD-sym (integer runs go to n = 60; they overlap the symbolic range) |
| 7 | The tables used in 6 are valid lower bounds (Theorem J) | all levels | re-checked by `check_U.py` parts T, H, I, J, S, R (same certificate as the extraction; Conjecture 2 itself is also kernel-checked in `../lean2`, by a different route) |
| 8 | **(U)** | **all n ≥ 7** | 1–7 (Theorem 5.1). Computer-assisted; not human-checked |
| 9 | (U) | n = 6 | conj4 Theorem 6.1 (exact computation); also plain BFS here (`check_rigidity.py` part C, n ≤ 11) |
| 10 | Corrected Conjecture 4 (ν_d(2) = ν_d(4) = 1) | all n | 8, 9 and conj4 Corollary 4.5 (which uses Conjecture 2) |

---

## 1. Setting and inputs

Notation of the main file, Section 1, and of conj4, Section 1: discs 1 < … < n, positions 0 = N1, 2 = N2, 1 = the parity
peg; H_n, d_n; sep_m; gate sets G_m(c, j); h(k) = 2^k − 1; A_n, …, D_n the optima and a_n, …, d_n the candidates. t_n denotes
the target of (c) if n is odd and of (d) if n is even: the discs of the class of n on 1, the others on 2.

Used from the earlier files:

- **(I1)** main file, Lemma 2.1 (move rule), Lemma 2.3 (deletion), Propositions 3.1, 3.2 (the largest disc moves 0, 1 or 2
  times on a shortest path; gate recursion). Paper proofs; kernel-checked in `../lean`.
- **(I2)** upper bounds B_n ≤ b_n, C_n ≤ c_n, D_n ≤ d_n (Proposition 1 of the paper; main file Section 4; kernel-checked in `../lean`).
- **(I3)** Theorem J in the form of the extraction: for every level m ≥ 1 there is a *table* (profiles F_m, SI_m, SII_m,
  numbers β_m = b_m and obj_m = c_m or d_m) satisfying the claims (F), (SI), (SII), (β), (obj) of the extraction,
  Section 4.1. For m ≤ 30 the tables are integer tables, for m ≥ 30 closed forms in k = ⌊m/2⌋ depending on m mod 6
  (`tables.json`, a copy of the keys `levels`, `residues` of `../extract/anchors.json`). Their validity is the
  induction of the extraction, Section 9.3; `check_U.py` re-runs that certificate (parts T, H, I, J, S, R).
- **(I4)** the extraction, Sections 2–5: constrained three-peg walks (W1)–(W7), Lemmas E1, E2, the recursion E and
  Lemma E3, the completion rule, the branches (B1)–(B9), Proposition E, Lemmas E4–E6.
- **(I5)** conj4, Lemma 2.2 (tight pairs) and the facts (T), (H), (Par) in the proof of conj4 Lemma 3.1 about the classical
  optimal transfer of a three-peg tower; they are restated in Section 2.

Theorem I (Conjecture 1) is not needed: the branches in which the largest disc moves twice are bounded by the
certificate as well.

## 2. The two tight pairs and their rigidity

### 2.1 Tight pairs

For n ≥ 4 let, as states of n discs,

- X_b(n) := (sep_{n−3}; discs n − 2, n − 1, n on N1), with target sep_n;
- X_cd(n) := (sep_{n−2}; discs n − 1, n on N1), with target t_n.

Write c for the class of n.

*Classical facts.* (Uni) In the three-peg graph the shortest path from any configuration x to a tower T_t is unique, and
it is produced by the usual recursion: a largest disc that is already on t never moves; otherwise the largest disc D
moves exactly once, to t, when the smaller discs form the tower on the third peg v. (This is the classical statement
that shortest paths from a regular to a perfect state are unique; see Hinz, Klavžar, Petr, *The Tower of Hanoi – Myths
and Maths*, Chapter 2. Proof by induction on the number j of discs: if D is on t, deleting its moves shortens a path. Let D be
on p ≠ t. On a shortest path the successive positions of D are pairwise distinct (otherwise delete the moves in between),
so D moves once (p → t) or twice (p → v → t). If once, the path is a shortest path x' → T_v of the smaller discs, the move,
and the shortest path T_v → T_t, of total length d(x', T_v) + 2^{j−1}; it is unique by induction. If twice, the smaller discs
form T_t at the first move, T_p at the second, T_t at the end: the length is at least
d(x', T_t) + 2 + 2h(j − 1) = d(x', T_t) + 2^j > d(x', T_t) + h(j − 1) + 2^{j−1} ≥ d(x', T_v) + 2^{j−1}, so this does not happen.)

For the transfer of a tower of f discs e_1 < … < e_f from peg s to peg t, v the third peg:

- (Alt) e_1 moves at the steps 1, 3, 5, …; the first and the last move are moves of e_1;
- (Par) the first move is e_1: s → t if f is odd, s → v if f is even;
- (H) if f ≥ 2 the first three moves are (e_1: s → x), (e_2: s → x̄), (e_1: x → x̄) with {x, x̄} = {t, v}; if f ≥ 3 the
  fourth move is (e_3: s → x);
- (T) if f ≥ 2 the last three moves are (e_1: w → u), (e_2: w → t), (e_1: u → t) with {u, w} = {s, v}; if f ≥ 3 the last seven
  moves are (e_1: u → t), (e_2: u → w), (e_1: t → w), (e_3: u → t), (e_1: w → u), (e_2: w → t), (e_1: u → t);
- (Del) deleting the moves of e_1 leaves the transfer of the tower e_2 < … < e_f from s to t (it is a walk of these discs
  from tower to tower with 2^{f−1} − 1 moves, hence the unique shortest one).

((Alt), (T), (H), (Par) follow from the recursion by induction on f; they are the statements used in conj4, Lemma 2.1 and
proof of Lemma 3.1. `check_rigidity.py` part A verifies (Alt), (Par), (T), (H) for f ≤ 12.)

**Lemma 2.1.** (i) Let n ≥ 6, κ and f the numbers of discs ≤ n − 3 of the class c of n and of the other class φ. The
three-peg shortest paths of the two classes from X_b(n) to sep_n are

 S_c = μ · Q · ν · S,  S_φ = R · λ · P,

μ = (n − 2: N1 → N2), Q = the transfer of the c-discs ≤ n − 3 from P_c to N2, ν = (n: N1 → P_c), S = the transfer of
the κ + 1 c-discs ≤ n − 2 from N2 to P_c; R = the transfer of the φ-discs ≤ n − 3 from P_φ to N2, λ = (n − 1: N1 → P_φ), P =
their transfer from N2 to P_φ. Their total length is

 L(X_b(n), sep_n) = (1 + h(κ) + 1 + h(κ + 1)) + (h(f) + 1 + h(f)) = b_n − b_{n−3}.

(ii) Let n ≥ 4, a and b the numbers of discs ≤ n − 2 of the class A of n and of the class B of n − 1. The three-peg
shortest paths of the two classes from X_cd(n) to t_n are

 S_A = R · ν · P,  S_B = μ · Q,

R = the transfer of the A-discs ≤ n − 2 from P_A to N2, ν = (n: N1 → P_A), P = their transfer from N2 to P_A;
μ = (n − 1: N1 → N2), Q = the transfer of the B-discs ≤ n − 2 from P_B to N2. And

 L(X_cd(n), t_n) = (h(a) + 1 + h(a)) + (1 + h(b)) = c_n − b_{n−2} (n odd), = d_n − b_{n−2} (n even).

(iii) In both cases the pair is tight (d = L), and the paths of length L from X to the target are exactly the legal
shuffles of the two sequences (sequences containing both as complementary subsequences, every move legal in H_n).

*Proof.* (i), (ii): the sequences are what the recursion (Uni) gives (the largest disc of the class once, when the
smaller discs of its class are the tower on the third peg; e.g. for the class c in (i): disc n moves N1 → P_c when the
others are the tower on N2, and to form that tower disc n − 2 moves N1 → N2 while the smaller ones are still on P_c).
The lengths: for n = 2j, κ = j − 2, f = j − 1 and
b_n − b_{n−3} = c_{n−1} − b_{n−3} + 2^{j−1} = 2h(j − 1) + h(j − 2) + 2 + 2^{j−1} = 3h(j − 1) + h(j − 2) + 3; for n = 2j + 1,
κ = f = j − 1 and b_n − b_{n−3} = d_{n−1} − b_{n−3} + 2^j = 3h(j − 1) + h(j) + 3 (recurrences of the main file, Section 1). For
(c), n = 2j + 1: a = j, b = j − 1, c_n − b_{n−2} = 2h(j) + h(j − 1) + 2; for (d), n = 2j: a = b = j − 1, d_n − b_{n−2} = 3h(j − 1) + 2.
(`check_U.py` part L evaluates both sides for n ≤ 200.) (iii) By (2.1) of the main file every path has at least
d³ moves of each class, forming a three-peg walk; a path of length L has exactly d³ of each, so its class
subsequences are the unique shortest three-peg paths. Conversely a legal shuffle is a path of length L. That a legal
shuffle exists (so that d = L) is not used below; the enumeration finds 2 or 3 of them for each n ≤ 22, and for n ≥ 7
existence follows a posteriori from the proof of Theorem 5.1 (the part of an optimal path after X is one). ∎

In a legal shuffle the configuration of the discs < n at the move ν is determined by the number of moves of the other
class made before ν. It is the canonical crossing z_b(n) iff all of S_φ precedes ν (then the φ-discs are on P_φ, and
μ, Q have been made: the c-discs < n are on N2). It is z_c(n) resp. z_d(n) iff exactly μ precedes ν among the moves
of S_B (then n − 1 is on N2, the other B-discs on P_B, the A-discs < n on N2). Note that μ precedes ν in every legal
shuffle of (ii): ν needs disc n − 1 off N1.

### 2.2 Deletion

**Lemma 2.2.** Let σ be a legal shuffle as in Lemma 2.1 (i) with n ≥ 8, or (ii) with n ≥ 6. Deleting from σ the moves of
the discs 1 and 2 and renaming disc i as i − 2 gives a legal shuffle of the same kind for n − 2.

*Proof.* Legality: main file, Lemma 2.3. The renaming preserves classes and maps X(n) and the target to X(n − 2) and
its target. By (Del) the class subsequences become the sequences of Lemma 2.1 for n − 2 (each transfer loses its
smallest disc; μ, ν, λ are unchanged). ∎

### 2.3 Rigidity for (c) and (d)

**Proposition 2.3 (R_cd).** Let n ≥ 4. In every legal shuffle of S_A and S_B (Lemma 2.1 (ii)), ν precedes the first move
of Q. Hence on every shortest path from X_cd(n) to t_n disc n moves at z_c(n) (n odd), z_d(n) (n even).

*Proof.* Induction on n in steps of 2. For n = 4, 5 by enumeration of all legal shuffles (`check_rigidity.py` part B; here
b = 1). Let n ≥ 6, so b = ⌊(n − 2)/2⌋ ≥ 2, and let σ be a legal shuffle. By Lemma 2.2 and the induction hypothesis no move
of a B-disc ≥ 3 other than μ precedes ν. So the moves of Q before ν are moves of the smallest B-disc β_0 ∈ {1, 2} and form a prefix of
Q; by (Alt) and b ≥ 2 this prefix is empty or consists of the first move ε_0 = (β_0: P_B → N_x) alone. Suppose it is ε_0.
ν is legal only if no smaller disc is on N1, so N_x = N2; by (Par) b is odd, so b ≥ 3, and by (H) Q begins

 ε_0 = (β_0: P_B → N2), y_1 = (β_1: P_B → N1), ε_1 = (β_0: N2 → N1), y_2 = (β_2: P_B → N2),  β_1 = β_0 + 2, β_2 = β_0 + 4.

Between ε_0 and ν no B-disc moves, so β_0 stays on N2.

*Case β_0 = 1* (n even, A-discs 2, 4, …; a = b ≥ 3). The last move of R puts disc 2 on N2, which is impossible while
disc 1 is there; so all of R precedes ε_0, and after ν the discs 1, 2, 4, … are on N2 (1 on top), 3, 5, … on O, none on
N1. The remaining moves are P = e_0 e_1 … (e_0 a move of disc 2 from N2, e_1 = (4: N2 → ·), by (H)) and y_1, ε_1, y_2, ….
e_0 is illegal while disc 1 is on N2, and disc 1 leaves N2 only with ε_1, which comes after y_1: so the next two moves
are y_1 = (3: O → N1) and ε_1 = (1: N2 → N1). Then y_2 = (5: O → N2) is illegal as long as disc 2 is on N2, so the next move
is e_0; its target is not N1 (disc 1 is there), so e_0 = (2: N2 → E) and, by (H), e_1 = (4: N2 → N1). Now e_1 is illegal
(discs 1, 3 on N1) and y_2 is illegal (disc 4 on N2). No move can follow, but moves remain: contradiction.

*Case β_0 = 2* (n odd, A-discs 1, 3, …; a = b + 1 ≥ 4, β_1 = 4, β_2 = 6). After ε_0 disc 2 is on N2 until ε_1, which is after
ν. At ν all A-discs < n are on N2, disc 1 above disc 2: so the last move of R (disc 1 onto N2) is after ε_0. An A-disc
≥ 3 cannot be put on N2 while disc 2 is there, and every A-disc < n ends R on N2; so no A-disc ≥ 3 moves between ε_0 and ν.
After ν: discs 1, 2, 3, 5, … on N2, discs 4, 6, … on E, none on N1. Remaining: P = δ_0 x_1 … (δ_0 a move of disc 1,
x_1 = (3: N2 → ·)) and y_1 = (4: E → N1), ε_1 = (2: N2 → N1), y_2 = (6: E → N2), …. x_1 needs disc 2 off N2, so ε_1
precedes x_1. ε_1 is a move of disc 2 between N2 and N1, so it needs disc 1 on O; before x_1 the only move of disc 1 is
δ_0; hence δ_0 = (1: N2 → O) precedes ε_1 and, by (H), x_1 = (3: N2 → N1). After ε_1 (which follows y_1) the next move is
x_1 or y_2. x_1 is illegal (disc 2 on N1) and y_2 is illegal (disc 3 on N2). Contradiction.

So the prefix is empty. The last statement follows from Lemma 2.1 (iii) and the remark after it. ∎

### 2.4 Rigidity for (b)

**Proposition 2.4 (R_b).** Let n ≥ 6. In every legal shuffle of S_c and S_φ (Lemma 2.1 (i)), ν comes after the last move
of S_φ. Hence on every shortest path from X_b(n) to sep_n disc n moves at z_b(n).

*Proof.* Induction on n in steps of 2. For n = 6, 7 by enumeration (`check_rigidity.py` part B). Let n ≥ 8; then f ≥ 3,
κ ≥ 2, and κ ≥ 3 if n is odd. Let σ be a legal shuffle. By Lemma 2.2 and the induction hypothesis every move of S_φ that
comes after ν is a move of the smallest φ-disc φ_0 ∈ {1, 2}. These moves form a suffix of S_φ; by (Alt) the suffix is
empty or is the last move δ_M of P alone. Suppose it is δ_M = (φ_0: N_u → P_φ). At ν disc φ_0 is on N_u and ν needs N1 free
of smaller discs, so N_u = N2, and by (T), with φ_1 = φ_0 + 2, φ_2 = φ_0 + 4, the last seven moves of P are

 (φ_0: N2 → P_φ), (φ_1: N2 → N1), (φ_0: P_φ → N1), x_{M−1} = (φ_2: N2 → P_φ), δ_{M−1} = (φ_0: N1 → N2), x_M = (φ_1: N1 → P_φ), δ_M.

Let I be the part of σ between x_{M−1} and δ_{M−1}. During I no φ-disc moves, and φ_0, φ_1 are on N1. From δ_{M−1} until
after ν disc φ_0 is on N2. All of Q precedes ν, and every c-disc ≤ n − 3 ends Q on N2.

*Case φ_0 = 1* (n even; c-discs 2, 4, … ≤ n − 4, at least two). While disc 1 is on N2 nothing can be put on N2: the last
moves onto N2 of the discs 2 and 4 are before δ_{M−1}. x_{M−1} = (5: N2 → O) needs the discs 2, 4 off N2: these last moves
are after x_{M−1}, i.e. in I, and that of disc 4 comes first (disc 4 cannot be put on N2 over disc 2). When disc 4 makes
it, it does not come from N1 (it would lie below disc 3 there), so it comes from E; then disc 2 is neither on E nor on
N2, hence on N1, below disc 1. Disc 2 cannot move while disc 1 is on N1 (until δ_{M−1}), and cannot be put on N2 afterwards
(disc 1 is there until after ν). So disc 2 is not on N2 at ν: contradiction.

*Case φ_0 = 2* (n odd ≥ 9; c-discs 1, 3, 5, …; φ_1 = 4, φ_2 = 6). After δ_{M−1} disc 2 is on N2 until after ν, so disc 3 is
not put on N2 then: its last move in Q (onto N2) is before δ_{M−1}. x_{M−1} = (6: N2 → E) needs disc 3 off N2: that last move
is in I. During I disc 2 lies on N1, so disc 3 does not come from N1 (it would lie below disc 2); it comes from O, which
needs disc 1 neither on O nor on N2: disc 1 is on N1. By (T) for Q, after the last move of disc 3 the only remaining move
of Q is the last move of disc 1, which goes to N2. δ_{M−1} = (2: N1 → N2) needs disc 1 on O; but between the move of
disc 3 and ν disc 1 is on N1 or on N2. Contradiction.

So the suffix is empty. The last statement follows from Lemma 2.1 (iii) and the remark after it. ∎

`check_rigidity.py` part B enumerates all legal shuffles (dynamic programming over the pairs of positions in the two
sequences) for n ≤ 22: for (b), n ≥ 6, and for (c)/(d), n ≥ 4, ν occurs at the canonical position only, and the number of
legal shuffles is 2 or 3 as in conj4 Lemma 3.1; for (b) with n = 4, 5 it finds the second crossing of conj4 Remark 4.6.
Part C confirms by plain breadth-first search of H_n (n ≤ 11, no gate recursion, no class projection) that d(X, target) = L,
that for n ≥ 6 every shortest path of the objective passes through X, and that the optimal crossing is the canonical one.

## 3. Branches

### 3.1 The branches of an optimal path

Let π be a shortest path from 0^n to the target of (b), or of (c) with n odd, or of (d) with n even. By (I1), applied to
π and to its sub-paths (which are shortest paths), the largest discs move as follows.

**(c)/(d), level n.** The target is t_n ∈ 𝒯_n, with all its free digits 1. Disc n moves once (0 → 1, at w ∈ 𝒯_{n−1}) or twice
(0 → 2 at sep_{n−1}, 2 → 1). If once, the part of π before it is a shortest path 0^{n−1} → w, on which disc n − 1 moves

- (α) once, 0 → 2, at sep_{n−2}  [w_{n−1} = 2];  (β) twice, 0 → 1 → 2  [w_{n−1} = 2];
- (γ) once, 0 → 1  [w_{n−1} = 1];  (δ) twice, 0 → 2 → 1  [w_{n−1} = 1].

In case (α) π passes through X_cd(n) (when n − 1 moves, n is still on N1 and the smaller discs are in sep_{n−2}).

**(b), level n.** Disc n moves once (0 → 1 at z ∈ 𝒯_{n−1}) or twice (Det). If once: z_{n−1} = 2, or z_{n−1} = 1 and disc n − 1
moves, before the crossing, once (0 → 1 at w ∈ 𝒯_{n−2}) or twice (0 → 2 → 1). If once, disc n − 2 moves before that as in
(α)–(δ) with n − 2, w in place of n − 1, w. In case (α) π passes through X_b(n).

So an optimal path either lies in **the branch through X** (the largest disc once; for (b) also z_{n−1} = 1 and disc n − 1
once; and the next disc, n − 1 for (c)/(d), n − 2 for (b), as in (α)), in which case it passes through X, or it lies in one
of the *other branches*:

- (c)/(d): [n twice]; [n once; n − 1 as in (β), (γ), (δ)];
- (b): [n twice]; [z_{n−1} = 2]; [z_{n−1} = 1, n − 1 twice]; [z_{n−1} = 1, n − 1 once; n − 2 as in (β), (γ), (δ)].

### 3.2 Composite bounds

The step of the extraction (Section 4.4 there) builds, from a table of level L − 1, a finite list of *terms* (κ', a', po')
for each profile and condition of level L; each term belongs to a branch: for F_L these are (B1) "disc L once, 0 → 2"
(tag F2Dir), (B2) "twice, 0 → 1 → 2" (F2Det), (B3) "once, 0 → 1" (F1Dir), (B4) "twice, 0 → 2 → 1" (F1Det). Write
𝒯erm_L[cond] for the list of all F-terms of level L with that condition, each with its tag.

**Proposition 3.1 (branch-wise validity).** (i) Let z ∈ 𝒯_L and let ρ be a path 0^L → z on which disc L moves as in branch
(Bi), i ≤ 4. Then |ρ| ≥ κ' + cost(a', po', z_low) for some term (κ', a', po') of 𝒯erm_L[cond z] with the tag of (Bi), built
from the valid table of level L − 1.
(ii) In the completion rule for (B3) at level L + 1 (first leg 0^L → w, w ∈ 𝒯_L, then E(w, z', L)) the anchor of F_L may be
replaced by any triple (κ, a, po) such that the first leg is ≥ κ + cost(a, po, w_low): the resulting term is a valid bound
for the paths with that first leg. In particular it may be replaced by the terms of 𝒯erm_L[cond w] of one tag, for paths
whose first leg lies in that branch.

*Proof.* (i) This is what the displayed inequalities (B1)–(B4) of the extraction say before a dominating anchor is
chosen: e.g. for (B2), |ρ| ≥ 2 + d(0, w_1) + d(w_1, w_2) + d(w_2, z') with the actual gate states, d(0, w_1) ≥ κ + cost(a, po, ·)
for an anchor of the valid table F_{L−1}[cond w_1], the remaining legs are bounded by Lemma E3 through the itinerary of the
actual states, and the completion rule gives a term of the list; the Reduction keeps, for each summary, an itinerary with
the smallest constant, which only lowers the bound. (ii) The completion rule (extraction, Section 4.3) uses the anchor of
the first leg only through the inequality "first leg ≥ κ + cost(a, po, w_c|lo)" and (W1)–(W4). The configurations of the
terms of level L are configurations of the free discs ≤ L − 3 = lo(L + 1), as required. ∎

**Composite values.** For (c)/(d) at level n: for every term τ of 𝒯erm_{n−1}[cond w] (all conditions, all tags) and every
reduced itinerary of E(w, z', n − 1) with z = t_n, the (B3) term (κ'', a'', po'') of level n built on τ, and

 V = κ'' + cost(a'', po'', T_1)   (bound (obj) of the extraction);

also the (B4) terms of level n (disc n twice), built on β_{n−1} and σSI_{n−1}, with the same V.
For (b) at level n, with m = n − 1: for every τ in 𝒯erm_{m−1}, the (B3) terms (κ'', a'', po'') of level m with target
condition (1, t) built on τ, the (B4) terms of level m, and for each of them and each anchor (κ_2, a_2, po_2) of SI_m[(1, t)]

 V = 1 + κ'' + κ_2 + cost(a'', po'' · E_0 · reverse(po_2), a_2)   (bound (βA) of the extraction);

for z_m = 2 the same expression with the anchors of the table F_m[(2, t)]; and for Det the number β_m + 2·2^μ
(Theorem G.3).

By Proposition 3.1 and the validity of (SI), (β): **an optimal path lying in a branch has length ≥ the smallest V of that
branch.**

**Proposition 3.2 (symbolic evaluation).** Fix r mod 6. For n ≡ r with n ≥ 33 for (b), n ≥ 32 for (c)/(d), all composite
values V are the values at k = ⌊n/2⌋ of finitely many forms α·2^k + β·k + γ, the same list for all such n, provided every
comparison made in the evaluation is certified for k ≥ 15 in the sense of Lemma E5.

*Proof.* The levels whose tables are used are ≥ n − 3 ≥ 30 for (b) and ≥ n − 2 ≥ 30 for (c)/(d), where the tables are the
closed forms; the steps are evaluated at the levels n − 2, n − 1 (and the bound at n), all with ⌊level/2⌋ ≥ 15. By
Lemma E4 the term schemes of a level depend only on its parity, given previous anchors with fixed conditions, shapes
and events; by Lemma E6 their constants are forms in k and the reduced list is the same for all levels of the class if
the comparisons are certified. This applies to the step of level n − 2 (resp. n − 1) run on the table, and then again to
the step of the next level run on the resulting term list in place of a table: Lemmas E4, E6 use nothing about the
previous anchors except that they are finitely many triples (form, shape, events), which the terms are. Forms of level
L − 1 are rewritten in the variable of level L by k_{L−1} = k_L − 1 (L even), k_{L−1} = k_L (L odd). The three-peg costs are
evaluated by Lemma E1 down to towers and by Lemma E2 for towers; Lemma E2 is used for at most 11 events between two
towers of at least k − 3 ≥ 12 discs, and is re-proved for up to 16 events (part T; the formula 2^n + r − 1 holds for
r < 2^n). ∎

## 4. The certificate

**Theorem 4.1 (computer-assisted; `check_U.py`).** For every n ≥ 7:

- (c) if n is odd, (d) if n is even: every composite value V of level n is > obj_n = c_n resp. d_n, except the values built
  on terms of tag F2Dir (branch (α)) with disc n moving once; the smallest of those equals obj_n.
- (b): every composite value V of level n is > β_n = b_n, except values built on (B3) terms of level n − 1 with target
  condition (1, ·) that are built on terms of level n − 2 of tag F2Dir (branch (α)); the smallest of those equals β_n.

*What the program does.* Part 2 of `check_U.py` enumerates all composite values as defined in Section 3.2, with exact
arithmetic, in two modes: integers, level by level, for n = 7, …, 60 (tables of levels ≤ 30 from `tables.json`, tables of
levels > 30 by evaluating the closed forms), and forms for one representative of each residue of n mod 6
(Proposition 3.2), where "V > optimum" means that V − optimum satisfies the criterion of Lemma E5 with K = 15 and an
undecided comparison counts as failure. Every value is classified as *strict* (V > optimum) or *exempt* (its provenance
is the branch through X and V = optimum); anything else makes the check fail. The numbers are the same from n = 23, 24
on (for (c)/(d) from n = 19) and in the symbolic mode:

| objective | terms of the previous level(s) used | values, strict | values, exempt |
|---|---|---|---|
| (c), n odd | 2870 terms of level n − 1 | 52547 | 1 |
| (d), n even | 2049 terms of level n − 1 | 35790 | 1 |
| (b), n odd | 10644 composite terms of level n − 1 | 10643 (+ 5 table pairs for z_{n−1} = 2, + Det) | 1 |
| (b), n even | 15606 composite terms of level n − 1 | 26283 (+ 17 table pairs, + Det) | 1 |

In each case exactly one value is not strict; it equals the optimum, and its provenance is: level n − 2 (resp. n − 1) tag
F2Dir, condition of w (2, 1), itinerary "the second window disc 2 → 1, then the third 1 → 2" — the canonical solution.
For 7 ≤ n ≤ 12 the smallest strict excess is between 1 and 16 and grows like 2^{n/2}; the true length of a shortest path
avoiding the state X exceeds the optimum by 3 to 38 there (`explore/avoid.py`, exploration only).

The program also re-checks (I3): parts T (Lemma E2), H, I (integer tables, levels 1–30: 79873 terms), J (junction at
level 30), S (closed forms, six residues: 20607 terms), R (β_m = b_m, obj_m = c_m/d_m).

*Mutation test* (`mutate.py`). Fifteen corruptions are each rejected: ten of the tables (M1–M10: single anchors or β/obj
changed by 1 or by a multiple of 2^k, in the integer tables and in the closed forms; M7–M10 are run against the new parts
alone), two of the rule (M11: no exemption, which shows that the canonical branch really is tight; M12: exempting the branch
"window disc twice" instead of "once"), two of the rigidity enumerator (M13, M14), and M15 below. One control is *accepted*
by the new parts, and should be: lowering a single anchor by 1 (K1) gives a weaker but still valid table, and the other
branches have slack of order 2^{n/2}; that tampering is caught by the table parts instead (M15). The new parts with
`--skip-tables` therefore do not validate the tables; only the full run does.

## 5. The theorem

**Theorem 5.1.** (U) holds for every n ≥ 7: E_b(n) = {z_b(n)}, and E_c(n) = {z_c(n)} (n odd), E_d(n) = {z_d(n)} (n even).
In particular (U) holds for every n ≥ 31. (Computer-assisted: Theorem 4.1 and (I3).)

*Proof.* Let n ≥ 7 and let π be an optimal path of (b); |π| = B_n ≤ b_n = β_n by (I2). By Section 3.1 π lies in one of the
other branches or passes through X_b(n). In the first case |π| ≥ V for a composite value V of that branch (Proposition 3.1
and the paragraph after it), and V > β_n by Theorem 4.1 (the exempt values belong to branch (α) only): a contradiction.
So π passes through X_b(n). The part before X_b(n) has length ≥ d(0^n, X_b(n)) = d_{n−3}(0^{n−3}, sep_{n−3}) = B_{n−3} = b_{n−3}
(Proposition 3.1(1) of the main file and Theorem J), and the part after it has length ≥ L(X_b(n), sep_n) = b_n − b_{n−3}
(Lemma 2.1). As |π| ≤ b_n, the part after X_b(n) has length exactly L, so it is a legal shuffle of S_c and S_φ
(Lemma 2.1 (iii)), and by Proposition 2.4 disc n moves at z_b(n). Hence E_b(n) = {z_b(n)}.

For (c) with n odd, (d) with n even: the same with obj_n, X_cd(n), d(0^n, X_cd(n)) = B_{n−2} = b_{n−2},
L(X_cd(n), t_n) = c_n − b_{n−2} resp. d_n − b_{n−2}, and Proposition 2.3. ∎

For n = 6 (U) is conj4 Theorem 6.1 (and `check_rigidity.py` part C).

**Corollary 5.2.** The corrected Conjecture 4 holds for all n: with ν_b(0..4) = 1, 1, 1, 1, 3,

 ν_a(n) = ν_b(n − 1)²;  ν_b(n) = 2ν_b(n − 3) (n even), 3ν_b(n − 3) (n odd), n ≥ 5;
 ν_c(n) = ν_b(n − 1) (n even), 2ν_b(n − 2) (n odd ≥ 3);  ν_d(n) = ν_b(n − 1) (n odd), 3ν_b(n − 2) (n even ≥ 6), ν_d(2) = ν_d(4) = 1.

*Proof.* conj4 Corollary 4.5 (which uses Conjecture 2 = Theorem J) and (U) for all n ≥ 6. ∎

The proof also shows, for n ≥ 7: every optimal solution of (b) passes through (sep_{n−3}; 0, 0, 0) and every optimal solution
of (c) (n odd) or (d) (n even) through (sep_{n−2}; 0, 0); after that state it is one of the 2 or 3 legal shuffles of two
fixed sequences. This is the description of conj4 Remark 4.7.

## 6. What is trusted, and what is not done

1. **No human has checked any of this**, and none of it is formalised. Conjecture 2 is kernel-checked in `../lean2`, but
   (U) is not, and the kernel-checked development does not contain the branch-wise bounds of Proposition 3.1.
2. **The engine is copied.** Part 1 of `check_U.py` (classes `Form`, `Eng`, `Step`, table helpers; about 330 lines) is a
   copy of the corresponding lines of `../extract/check_extraction.py`; `check_U.py` imports nothing, but it is not an
   independent implementation of the step. An error in the enumeration of the terms (class `Step`) that the
   extraction's own audits missed would be inherited. The new part (composite values, classification, the two modes) is
   about 200 lines. Independent evidence that the composite bounds are sound: for 7 ≤ n ≤ 12 they are below the true
   lengths found by breadth-first search (`explore/avoid.py`), and for n ≤ 30 the conclusion agrees with the exact
   computation of conj4.
3. **Completeness of the case list is a machine enumeration**, as in the extraction: the composite values are all values
   of finitely many itineraries (the recursion E), enumerated by the program; nobody can check 10^4–10^5 values by hand.
   A single value can be re-derived by hand from its provenance.
4. **Proposition 3.1 and 3.2 are paper arguments** resting on the extraction's Sections 4 and 5; they add two things to
   it: terms are used branch by branch, and a term list is used in place of a table for one more level. Both are
   immediate from the form of the completion rule and of Lemmas E4, E6, but they have not been refereed.
5. **Propositions 2.3 and 2.4 are paper proofs** (two pages). The statements are confirmed by complete enumeration for
   n ≤ 22 and by BFS for n ≤ 11; the induction steps themselves are not machine-checked.
6. The upper bounds (I2) and the gate recursion (I1) are used as in the earlier files (both are in `../lean`).
7. The classical facts of Section 2.1 are quoted from the literature (and checked for towers of ≤ 12 discs).

Not attempted: a Lean formalisation of (U); an independent re-implementation of `Step`; the observed formula
e_j = 2^{j+2} − 2 for the excess of the non-canonical crossings (conj4, Section 6), which is not needed for (U).

Why the routes of conj4 Section 7 failed and this one does not: there the low digits of the crossing were attacked
with lower bounds for the first leg, which are not strict in class projection. Here no bound on the low digits is needed:
the certificate only has to exclude the *other branches*, which differ from the canonical one in the moves of the two
or three largest discs and lose a constant times 2^{n/2}; inside the canonical branch the path is forced through the single
state X, after which the optimum equals the class-projection length, so equality forces a legal shuffle of two fixed
sequences, and legality of shuffles is rigid (conj4 Lemma 3.1 is the same phenomenon).

## 7. Reproduction

```
cd mehiri-parity-hanoi/U
python3 check_U.py            > out_check_U.txt          # Theorem 4.1 and the tables; about 2 minutes, one core, peak RSS 65 MB
python3 check_rigidity.py 22 11 > out_check_rigidity.txt # Section 2: facts, enumeration n <= 22, BFS n <= 11; about 10 seconds, 160 MB
python3 mutate.py             > out_mutate.txt           # mutation test, 15 mutations and 2 controls; about 20 minutes, 60 MB
python3 check_U.py --skip-tables --quick                 # only the new parts, integer mode n = 31, 32 only; about 45 seconds
python3 check_rigidity.py 24 12                          # optional: enumeration to n = 24, BFS to n = 12; about 30 seconds, 410 MB
```

Expected last lines: `CHECK U: ALL OK`, `CHECK RIGIDITY: ALL OK`, `MUTATION TEST: ALL MUTATIONS REJECTED (15 mutations, 2 controls)`.

## 8. Files

- `proof.md` (this file), `STATUS.md`.
- `tables.json`: the tables of Theorem J (copy of the keys M0, K0, N0, levels, residues of `../extract/anchors.json`).
- `check_U.py`: checker for Theorem 4.1 and for the tables. Standard library, exact arithmetic, no imports from other
  directories.
- `check_rigidity.py`: checker for Section 2. Standard library.
- `mutate.py`: mutation test (imports only `check_U.py` and `check_rigidity.py`).
- `out_check_U.txt`, `out_check_rigidity.txt`, `out_mutate.txt`: outputs of the three commands above.
- `explore/`: exploration scripts (`legs.py`, `comp_cd.py`, `comp_b.py`, `rigid.py`, `tw.py`, `intrange.py`, `avoid.py`).
  Some import the old scripts of `../explore`, `../extract`. Not needed for any statement.
