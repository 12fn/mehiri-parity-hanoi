# Mehiri's Conjecture 4 (numbers of optimal solutions): what is proved

Source of the conjecture: E.-M. Mehiri, *The Parity-Constrained Four-Peg Tower of Hanoi Problem and Its State Graph*,
arXiv:2510.22361v2; Theor. Comput. Sci. 1088 (2026) 116283, Conjecture 4, equations (60)–(63). "The paper" below.
This file continues `../proof.md` ("the main file"); its notation, Propositions 3.1–3.4, Theorems G, H, I, J, Lemma 7.1
and Proposition 10.1 are used and quoted by these names. Written 2026-12-18.

**Status in one paragraph.** Conjecture 4 consists of the four relations (60)–(63). **Proved for all n** (Theorem 5.1):
(60) ν_a(n) = ν_b(n−1)², the even half of (62), ν_c(n) = ν_b(n−1), and the odd half of (63), ν_d(n) = ν_b(n−1). For the rest
((61) for ν_b; (62) with n odd; (63) with n even) the conjectured values are proved to be **lower bounds for all n** (Corollary 4.4,
using Conjecture 2, i.e. Theorem J of the main file, which is computer-assisted), and the conjecture is **reduced to one
statement** (U): *for n ≥ 6 the largest disc crosses at one single configuration of the smaller discs in every optimal
solution* (Theorem 4.3, Corollary 4.5). (U) is **verified by exact computation for 6 ≤ n ≤ 30** (Theorem 6.1), which gives
the corrected Conjecture 4 for all n ≤ 30. (U) for all n is **open**; Section 7 says what was tried. The formula for ν_d
as printed in the paper is false at n = 2 and n = 4; the reason is identified (Remark 4.6).

| Statement | Range | Nature |
|---|---|---|
| (60) ν_a(n) = ν_b(n−1)² | all n ≥ 1 | proof (uses Theorem H of the main file, whose proof includes a finite list of exact inequalities checked by script) |
| (62), n even: ν_c(n) = ν_b(n−1) | all even n ≥ 2 | proof (uses Theorem G.1) |
| (63), n odd: ν_d(n) = ν_b(n−1) | all odd n ≥ 1 | proof (uses Theorem G.2) |
| Lemma 3.1: the two tower transfers after the crossing can be interleaved in exactly 2 resp. 3 ways | all sizes | proof; checked by enumeration for towers of ≤ 11 discs |
| Lemmas 4.1, 4.2: lengths and numbers of geodesics of the two legs at the canonical crossings | all n | proof; one finite list of exact inequalities by script (`firstleg.py`) |
| ν_b(n) ≥ ν_c(n−1) (n even), ν_d(n−1) (n odd); ν_c(n) ≥ 2ν_b(n−2) (n odd ≥ 5); ν_d(n) ≥ 3ν_b(n−2) (n even ≥ 6); hence ν_x(n) ≥ conjectured value | all n | proof **given Conjecture 2** (n ≤ 30: exact computation, Theorem B and Section 6; all n: Theorem J, computer-assisted with the provisos of the main file) |
| each of these is an equality ⇔ the canonical crossing is the only optimal one (U) | all n | proof, same proviso |
| (U) holds; hence (61), (62), (63) hold, with ν_d(2) = ν_d(4) = 1 | 6 ≤ n ≤ 30 (all n ≤ 30) | exact computation (`scripts/cross.c`, `scripts/cross2.c`) |
| direct count of shortest paths agrees | n ≤ 25 | exact computation (Theorem D of the main file; independent of (U)) |
| (U) for all n ≥ 31, i.e. (61), (62) n odd, (63) n even for n ≥ 31 | — | **open** |

---

## 1. Setting

Notation of the main file, Section 1: discs 1 < … < n, pegs N1, N2 (positions 0, 2), parity pegs O, E (position 1 of an
odd, resp. even, disc); states are words in {0,1,2}^n; d_n is the distance in the state graph H_n and N_n(x, y) the number
of shortest paths. The objectives start at 0^n; ν_a(n), ν_b(n), ν_c(n), ν_d(n) are the numbers of shortest paths from 0^n
to the four targets (ν_x(0) = 1). h(k) = 2^k − 1. A_n, B_n, C_n, D_n are the optima and a_n, b_n, c_n, d_n the candidate
values of the paper.

What is used from the main file:

- **Proposition 3.3 (counting)** and **Theorem I** (Dir < Det for the four objectives, all n). Together: for each objective,
  with t' the target restricted to the discs < n and Γ the gate of the unique move of disc n,

  **(1.1)** ν_x(n) = Σ_{z ∈ E_x(n)} N_{n−1}(0^{n−1}, z) · N_{n−1}(z, t'),  E_x(n) := { z ∈ Γ : d(0^{n−1}, z) + d(z, t') + 1 = X_n }.

  The elements of E_x(n) are the **optimal crossings**. For (a) Γ = {sep_{n−1}}; for (b), for (c) with n odd and for (d)
  with n even, disc n moves N1 → parity peg and Γ = G_{n−1}(c, 2), c the class of n: the smaller discs of the class of n
  are on N2, each other disc is on N2 or on its parity peg; for (c) with n even and (d) with n odd, disc n moves N1 → N2
  and Γ = {sep_{n−1}}.
- **(2.1) class projection:** d_n(x, y) ≥ L(x, y) := d³(x_odd, y_odd) + d³(x_even, y_even), and in every path from x to y
  the discs of class c make at least d³(x_c, y_c) moves, their moves forming a walk from x_c to y_c in the classical
  three-peg graph (Lemma 2.3).
- **Conjecture 2** (A_n, B_n, C_n, D_n = a_n, b_n, c_n, d_n): Theorem B for n ≤ 29 (exact computation; n = 30 is added in
  Section 6), Theorem J for all n
  (computer-assisted; provisos in the main file, Section 11). Every statement below that depends on it says so.
- Lemma 7.1 (b_{2k} ≤ 3·2^k − 3, b_{2k+1} ≤ 2^{k+2} − 3 and b_{2k+1} ≤ (27/7)·2^k), Proposition 10.1 with the system (10.3),
  and step (ii) of the proof of Theorem H (U_m ≥ (99/100)(7/3)·2^{m/2} for even m ≥ 20).

## 2. Tight pairs

**Lemma 2.1 (classical three-peg facts).** Let T_s, T_t be the towers of f ≥ 1 discs on two different pegs s, t and v the
third peg. The shortest path from T_s to T_t in the three-peg graph is unique and has 2^f − 1 moves; it is
[f − 1 smaller discs from s to v] [largest disc s → t] [f − 1 smaller discs from v to t]. In it the smallest disc moves at
the steps 1, 3, 5, …, always in the same cyclic direction (first move to t if f is odd, to v if f is even), and when
another disc moves between two pegs the smallest disc is on the third peg.

*Proof.* The largest disc must move; at its first move the smaller discs form a tower on a peg ≠ s, at its last move a
tower on a peg ≠ t. If it moves once (s → t) the smaller discs go T_s → T_v → T_t; if it moves more than once they change
tower at least three times. Induction on f gives the length, the uniqueness and the form. The remaining statements are
the usual properties of this path (the smallest disc moves at every other step because two consecutive moves of other
discs are impossible on a shortest path, and a move of another disc cannot start from or end on the peg of the smallest
disc). ∎

**Lemma 2.2 (tight pairs).** Let x, y be states with d(x, y) = L(x, y). Then the shortest paths from x to y are exactly
the legal shuffles of a shortest three-peg path from x_odd to y_odd (moves of the odd discs) with a shortest three-peg
path from x_even to y_even. In particular, if only one class has to move and its two configurations are towers, or more
generally if both three-peg shortest paths are unique, N(x, y) is the number of legal shuffles of two fixed sequences.

*Proof.* By (2.1) each class makes at least d³ moves in any path; in a path of length L it makes exactly d³ moves, which
form a walk of length d³(x_c, y_c) between x_c and y_c, i.e. a shortest three-peg path. Conversely a legal shuffle is a
path of length L. ∎

Here "legal" means legal in H_n: a move of disc i between two physical pegs is legal iff no smaller disc (of either
class) is on one of these two pegs (main file, Lemma 2.1).

## 3. The interleaving lemma

For a ≥ 1, b ≥ 0 let

- P(a) = p_1 … p_L, L = 2^a − 1: the shortest path of the tower of the a smallest odd discs 1, 3, …, 2a − 1 from N2 to O
  (through N1);
- Q(b) = q_1 … q_{L'}, L' = 2^b − 1: the shortest path of the tower of the b smallest even discs 2, 4, …, 2b from E to N2
  (through N1).

Start with the odd discs on N2 and the even discs on E (larger discs, if present, lie below and never matter). A **legal
shuffle** of P(a) and Q(b) is a sequence containing both as complementary subsequences in which every move is legal.

**Lemma 3.1.**

1. If b = a − 1 ≥ 1, there are exactly two legal shuffles: P Q (first all of P, then all of Q) and
   p_1 … p_{L−1} q_1 p_L q_2 … q_{L'} (the last move of P and the first move of Q exchanged).
2. If b = a ≥ 2, there are exactly three: P Q;  p_1 … p_{L−3} q_1 p_{L−2} p_{L−1} p_L q_2 … q_{L'};  and
   p_1 … p_{L−3} q_1 p_{L−2} p_{L−1} q_2 p_L q_3 … q_{L'}.
3. If a = b = 1 there is exactly one (P Q), and if b = 0 exactly one.

*Proof.* **Notation.** Write P = δ_0 x_1 δ_1 x_2 … x_M δ_M with M = 2^{a−1} − 1, where the δ_j are the moves of disc 1 and
the x_j the moves of the odd discs ≥ 3 (Lemma 2.1), and Q = ε_0 y_1 ε_1 … y_{M'} ε_{M'}, M' = 2^{b−1} − 1 (b ≥ 1), with ε_j the
moves of disc 2 and y_j the moves of the even discs ≥ 4. Let N_v be the peg from which disc 1 makes its last move δ_M
(to O), N_w the other one of N1, N2; let N_x be the target of ε_0 and N_x̄ the other one. By Lemma 2.1:

- (T) a ≥ 2: the last three moves of P are δ_{M−1} = (1: N_w → N_v), x_M = (3: N_w → O), δ_M = (1: N_v → O). a ≥ 3: they
  are preceded by δ_{M−3} = (1: N_v → O), x_{M−2} = (3: N_v → N_w), δ_{M−2} = (1: O → N_w), x_{M−1} = (5: N_v → O). (The last
  seven moves carry the tower {1,3,5} from N_v to O.) So disc 1 is on N_w from δ_{M−2} to δ_{M−1}, on N_v from δ_{M−1} to δ_M.
- (H) b ≥ 2: Q begins with ε_0 = (2: E → N_x), y_1 = (4: E → N_x̄), ε_1 = (2: N_x → N_x̄); b ≥ 3: it continues with
  y_2 = (6: E → N_x), ε_2 = (2: N_x̄ → E).
- (Par) v = 2 iff a is odd; x = 2 iff b is odd. Hence x = w if a − b is odd and x = v if a − b is even.

Necessary conditions for legality:

- (C1) a move of disc 2 between E and N_u requires disc 1 ∉ N_u; between N1 and N2 it requires disc 1 on O.
- (C2) a move x_j between two pegs requires that disc 2 is on none of these pegs.
- (C3) a move of disc 4 to or from N_u requires discs 1, 3 ∉ N_u.
- (C4) *While disc 2 stays on one of N1, N2, at most one of the moves x_j can be made.* Indeed, let x_j be between the pegs
  α, β; disc 1 is on the third odd peg γ (Lemma 2.1), then δ_j takes it to α or β, and x_{j+1} is between the two pegs not
  carrying disc 1, one of which is γ. So x_j and x_{j+1} together involve N1 and N2, and by (C2) not both can be made while
  disc 2 is on a fixed N_u.

**Deletion.** Delete from a legal shuffle the moves of discs 1 and 2. The result is a legal shuffle of x_1 … x_M and
y_1 … y_{M'} (legality of a move depends only on smaller discs, and fewer discs give fewer conditions), and after renaming
disc i as i − 2 these two sequences are P(a − 1) and Q(b − 1): they are walks of the right lengths 2^{a−1} − 1, 2^{b−1} − 1
between the right towers.

**Small cases.** (a, b) = (1, 1): q_1 = (2: E → N2) needs disc 1 ∉ N2, so it comes after p_1. (2, 1): P = (1: N2 → N1),
(3: N2 → O), (1: N1 → O) and q_1 = (2: E → N2); q_1 needs disc 1 ∉ N2, so it is after p_1; if it were before p_2, disc 2 would
lie on disc 3 for ever and p_2 could not be made; so q_1 is after p_2, before or after p_3, and both are legal. (2, 2): P as
before, Q = (2: E → N1), (4: E → N2), (2: N1 → N2). q_1 needs disc 1 ∉ N1: before p_1 or after p_3. q_2 needs discs 1, 3 ∉ N2:
after p_2. q_3 needs disc 1 on O: after p_3. This leaves q_1 P q_2 q_3, q_1 p_1 p_2 q_2 p_3 q_3 and P Q, all three legal.

**Induction step for (1): a ≥ 3, b = a − 1** (so x = w, and b ≥ 2). By deletion and the induction hypothesis (or the case
(2, 1)) the x's and y's appear in one of the orders

 (I) x_1 … x_M y_1 … y_{M'},  (II) x_1 … x_{M−1} y_1 x_M y_2 … y_{M'}.

*(II) is impossible.* y_1 = (4: E → N_v) is made between x_{M−1} and x_M, with disc 2 on N_x = N_w (after ε_0, before ε_1) and,
by (C3), disc 1 ∉ N_v; by (T) this is the interval between x_{M−1} and δ_{M−1}, where disc 1 is on N_w. ε_0 = (2: E → N_w)
needs disc 1 ∉ N_w (C1), so ε_0 is before δ_{M−2}, hence before x_{M−1}. ε_1 = (2: N_w → N_v) needs disc 1 on O, and disc 1 is
on N_w or N_v from δ_{M−2} to δ_M; ε_1 is after y_1, so ε_1 is after δ_M. Thus disc 2 stays on N_w during x_{M−1} and x_M,
contradicting (C4).

*(I).* All x_j made after ε_0 are made before y_1, hence before ε_1, while disc 2 is on N_w: by (C4) ε_0 is after x_{M−1}.
If ε_0 were before x_M = (3: N_w → O), this move would be made with disc 2 on N_w, against (C2). So ε_0 is after x_M.
y_1 = (4: E → N_v) needs disc 1 ∉ N_v, so y_1 is after δ_M. Hence the shuffle is P Q or … x_M ε_0 δ_M y_1 …, the two
sequences of the statement. Both are legal: in P Q the two classes never meet on N1, N2; in the second one ε_0 is made
with disc 1 on N_v.

**Induction step for (2): a = b ≥ 3** (so x = v). By deletion and the induction hypothesis (or the case (2, 2)) the
order of the x's and y's is (I) or

 (III) x_1 … x_{M−3} y_1 x_{M−2} x_{M−1} x_M y_2 … ,  (IV) x_1 … x_{M−3} y_1 x_{M−2} x_{M−1} y_2 x_M y_3 … .

*(III) and (IV) are impossible.* When y_1 is made, disc 2 is on N_x = N_v. The later move x_{M−2} = (3: N_v → N_w) needs disc 2
on E (C2). By (H) disc 2 returns to E only with ε_2, after y_2; but y_2 comes after x_{M−1} in (III) and (IV).

*(I).* As above, (C4) shows that ε_0 is after x_{M−1}. ε_0 = (2: E → N_v) needs disc 1 ∉ N_v, so by (T) it is between x_{M−1} and
δ_{M−1}, or after δ_M. In the second case the shuffle is P Q. In the first case y_1 is after x_M (order (I)), and
ε_1 = (2: N_v → N_w) needs disc 1 on O, so ε_1 is after δ_M; hence the shuffle is
… x_{M−1} ε_0 δ_{M−1} x_M y_1 δ_M ε_1 … or … x_{M−1} ε_0 δ_{M−1} x_M δ_M y_1 ε_1 …, the two other sequences of the statement.
Both are legal: ε_0 is made with disc 1 on N_w; x_M = (3: N_w → O) with discs 1, 2 on N_v; y_1 = (4: E → N_w) with
disc 3 on O and discs 1, 2 on N_v or O; all other moves as in P Q. ∎

`scripts/interleave.py` enumerates all legal shuffles by dynamic programming and confirms the lemma (number and exact
form) for every a ≤ 11, as well as the facts (T), (H), (Par) for a, b ≤ 14. It also prints the table for other (a, b): for
a, b ≥ 2 the number is 2 if a − b is odd and 3 if a − b is even (not needed, not proved here).

## 4. The canonical crossings and the reduction

Let n ≥ 2. **Canonical crossings** (states of the discs 1, …, n − 1):

- z_b(n): the discs of the class of n on N2, the others on their parity peg. (This is the target of (c) for n − 1 discs if
  n is even, of (d) for n − 1 discs if n is odd.)
- z_c(n), n = 2k + 1 odd: the odd discs on N2, disc n − 1 on N2, the even discs < n − 1 on E.
- z_d(n), n = 2k even: the even discs on N2, disc n − 1 on N2, the odd discs < n − 1 on O.

Each lies in the gate Γ = G_{n−1}(class of n, 2) of the corresponding objective. They are the crossings used by
Algorithms 2–4 of the paper.

**Lemma 4.1 (first legs).**

1. N(0^{n−1}, z_b(n)) = ν_c(n − 1) if n is even, ν_d(n − 1) if n is odd; the distance is C_{n−1}, resp. D_{n−1}. (Definition.)
2. For n = 2k + 1 ≥ 3: d(0^{n−1}, z_c(n)) = B_{n−2} + 2^k and N(0^{n−1}, z_c(n)) = ν_b(n − 2).
3. For n = 2k ≥ 2: d(0^{n−1}, z_d(n)) = B_{n−2} + 2^{k−1} and N(0^{n−1}, z_d(n)) = ν_b(n − 2).

In 2 and 3, on every shortest path disc n − 1 moves exactly once, from N1 to N2, at sep_{n−2}.

*Proof of 2.* Apply Propositions 3.2 and 3.3 to disc n − 1 (even), which goes from position 0 to position 2. Let z' be
z_c(n) without disc n − 1: the k odd discs on N2, the k − 1 even discs on E.
*Dir* (one move, at sep_{n−2}): B_{n−2} + 1 + d(sep_{n−2}, z'), and d(sep_{n−2}, z') = h(k): the odd tower goes from O to N2 while the
even discs stay on E; this is a tight pair in which one class moves between towers, so by Lemma 2.2 the shortest path is
unique. So Dir = B_{n−2} + 2^k, attained by ν_b(n − 2) · 1 paths.
*Det* (two moves N1 → E → N2, at u_1 ∈ G_{n−2}(even, 2) and u_2 ∈ G_{n−2}(even, 0)):
Det = 2 + d(0^{n−2}, u_1) + d(u_1, u_2) + d(u_2, z'). The k − 1 even discs below n − 1 are the tower on N2 in u_1, on N1 in u_2, on
E in z': at least 2h(k − 1) moves after u_1. The odd discs go from u_{1,odd} ∈ {1,2}^k to the tower T_2: at least
d³(u_{1,odd}, T_2) moves. G_{n−2}(even, 2) is the set 𝒯_{n−2} of Proposition 10.1 (level m = n − 2 = 2k − 1, free class odd, k free
discs), so, by that proposition, the triangle inequality and the three-peg values of Section 10.1 (X = 2^{k−1}),

 d(0^{n−2}, u_1) + d³(u_{1,odd}, T_2) ≥ min( U_{n−2} + 2X − 1, W_{n−2} + X − 1, Y_{n−2} + X − 1, Z_{n−2} + X ) = U_{n−1} − 1,

the last equality being the definition (10.3) of U_{n−1} (there x = 2^{⌊(n−1)/2⌋−1} = X). Hence

 Det ≥ U_{2k} + 2^k − 1,  Dir = B_{2k−1} + 2^k ≤ b_{2k−1} + 2^k  (upper bound B ≤ b: main file, Section 4),

and Det > Dir as soon as U_{2k} ≥ b_{2k−1} + 2. This holds for every k ≥ 2: for 2 ≤ k ≤ 200 by exact evaluation of (10.3)
(U_{2k} − b_{2k−1} = 2, 4, 7, 14, 27, 53, … for k = 2, 3, …), and for k ≥ 10 because U_{2k} ≥ (99/100)(7/3)·2^k (Theorem H,
step (ii)) and b_{2k−1} ≤ (27/14)·2^k (Lemma 7.1) give U_{2k} − b_{2k−1} ≥ (267/700)·2^k ≥ 2. For k = 1 the pair is (00, 22),
objective (a) for two discs, where Dir = 3 < Det = 4. (`scripts/firstleg.py`.) By Proposition 3.3 only the Dir paths count.

*Proof of 3.* For n = 2 the statement is d(0, 2) = 1. Let n = 2k ≥ 4; disc n − 1 is odd and goes 0 → 2; z' = the k − 1 even discs
on N2, the k − 1 odd discs on O. Dir = B_{n−2} + 1 + h(k − 1) (the even tower goes E → N2; unique as before), attained by
ν_b(n − 2) paths. In a path counted by Det disc n − 1 moves N1 → O → N2, at u_1 ∈ G_{n−2}(odd, 2) and u_2 ∈ G_{n−2}(odd, 0): the
k − 1 smaller odd discs are the tower on N1 at the start, on N2 in u_1, on N1 in u_2, on O at the end: at least 3h(k − 1) moves;
the k − 1 even discs go from N1 to N2: at least h(k − 1). So Det ≥ 4h(k − 1) + 2 = 2^{k+1} − 2 > 2^{k+1} − 3 ≥ b_{2k−2} + 2^{k−1} ≥ Dir, by
Lemma 7.1 (b_{2j} ≤ 3·2^j − 3 with j = k − 1). ∎

**Lemma 4.2 (second legs).** Let t' be the target restricted to the discs < n.

1. (b): d(z_b(n), sep_{n−1}) = h(κ), κ = ⌊(n − 1)/2⌋, and N(z_b(n), sep_{n−1}) = 1.
2. (c), n = 2k + 1 ≥ 3: d(z_c(n), t') = h(k) + h(k − 1), and N(z_c(n), t') = 2 if k ≥ 2, = 1 if k = 1.
3. (d), n = 2k ≥ 2: d(z_d(n), t') = 2h(k − 1), and N(z_d(n), t') = 3 if k ≥ 3, = 1 if k ≤ 2.

*Proof.* In each case the path described is legal and has length L(z, t'), so the pair is tight and Lemma 2.2 applies.
(1) Only the κ discs of the class of n move (tower N2 → parity peg, the other class sits on its parity peg and does not
interfere): one path. (2) The odd discs < n (k discs) go N2 → O, the even discs < n − 1 (k − 1 discs) go E → N2, disc n − 1 stays
at the bottom of N2: the shortest paths are the legal shuffles of P(k) and Q(k − 1); Lemma 3.1(1), (3). (3) The even discs
(k − 1) go N2 → E and the odd discs < n − 1 (k − 1 discs) go O → N2. Reversing time, the shortest paths correspond to the legal
shuffles of P(k − 1) and Q(k − 1); Lemma 3.1(2), (3) (for k = 1 nothing moves). ∎

**Theorem 4.3 (reduction).** Let n ≥ 2 and assume Conjecture 2 for the levels n, n − 1, n − 2 (exact computation if
n ≤ 30; Theorem J in general). Then the canonical crossing is an optimal crossing, and

1. ν_b(n) ≥ ν_c(n − 1) (n even), ν_b(n) ≥ ν_d(n − 1) (n odd), with equality iff E_b(n) = {z_b(n)};
2. for n = 2k + 1 ≥ 5: ν_c(n) ≥ 2ν_b(n − 2), with equality iff E_c(n) = {z_c(n)}; for n = 3: ν_c(3) ≥ ν_b(1);
3. for n = 2k ≥ 6: ν_d(n) ≥ 3ν_b(n − 2), with equality iff E_d(n) = {z_d(n)}; for n = 2, 4: ν_d(n) ≥ ν_b(n − 2), with equality
   iff E_d(n) = {z_d(n)}.

*Proof.* By Lemmas 4.1 and 4.2 the path through the canonical crossing has length
C_{n−1} + 1 + h(⌊(n−1)/2⌋) (resp. D_{n−1} + …) for (b), B_{n−2} + 2^k + 1 + h(k) + h(k − 1) for (c), B_{n−2} + 2^{k−1} + 1 + 2h(k − 1) for (d).
With B, C, D replaced by b, c, d these are the defining recurrences of b_n, c_n (n odd), d_n (n even) (main file,
Section 1). So under Conjecture 2 the canonical crossing belongs to E_x(n), and its term in (1.1) is the product of the
numbers in Lemmas 4.1 and 4.2. All terms of (1.1) are ≥ 1. ∎

**Corollary 4.4 (lower bounds for all n; given Theorem J).** Let ν*_a, ν*_b, ν*_c, ν*_d be the sequences defined by the
recurrences of Conjecture 4 with ν*_b(0..4) = 1, 1, 1, 1, 3, *and with ν*_d(2) = ν*_d(4) = 1, ν*_c(1) = 1* (the corrected
conjecture). Then ν_x(n) ≥ ν*_x(n) for every n ≥ 0 and x ∈ {a, b, c, d}.

*Proof.* For n ≤ 5 there is equality (direct count; Theorem D). For n ≥ 6: if n is even, ν_b(n) ≥ ν_c(n − 1) ≥ 2ν_b(n − 3)
(n − 1 ≥ 5); if n is odd, ν_b(n) ≥ ν_d(n − 1) ≥ 3ν_b(n − 3) (n − 1 ≥ 6). By induction ν_b ≥ ν*_b. Then Theorem 4.3(2), (3) and
Theorem 5.1 below give the three other sequences. ∎

**Corollary 4.5 (what Conjecture 4 is equivalent to; given Theorem J).** The following are equivalent:

- the corrected Conjecture 4 holds for all n (i.e. ν_x = ν*_x);
- **(U)** for every n ≥ 6: E_b(n) = {z_b(n)}; E_c(n) = {z_c(n)} if n is odd; E_d(n) = {z_d(n)} if n is even.

In words (U) says: *in every optimal solution of (b), of (c) with n odd, and of (d) with n even, n ≥ 6, the smaller discs
are in the canonical configuration at the moment the largest disc moves.* More precisely, for each N: (U) for all
6 ≤ n ≤ N ⇔ ν_x(n) = ν*_x(n) for all n ≤ N.

*Proof.* If (U) holds up to N, Theorem 4.3 gives ν_b(n) = ν_c(n − 1) or ν_d(n − 1), ν_c(n) = 2ν_b(n − 2), ν_d(n) = 3ν_b(n − 2) for
6 ≤ n ≤ N, which with Theorem 5.1 and the values for n ≤ 5 are the recurrences of ν*. Conversely, if ν = ν* up to N and
6 ≤ n ≤ N, then ν_c(n) = 2ν_b(n − 2) (n odd) and ν_d(n) = 3ν_b(n − 2) (n even) are equalities in Theorem 4.3, and
ν_b(n) = 2ν_b(n − 3) = ν_c(n − 1) (n even), ν_b(n) = 3ν_b(n − 3) = ν_d(n − 1) (n odd) as well. ∎

**Remark 4.6 (the small cases and the misprint in (63)).** By exact computation (Section 6) the optimal crossings for
n ≤ 5 are canonical and unique except in three cases: (c), n = 3: {22, 12} (digits of discs n − 1, …, 1), each contributing 1;
(b), n = 4: {121 = z_b, 122}, contributing 2 + 1; (b), n = 5: {1212 = z_b, 1222}, contributing 1 + 2. For (d) with n = 2 and
n = 4 the crossing is unique and canonical, but the two towers that move after it have k − 1 ≤ 1 discs each and can be
interleaved in only one way (Lemma 3.1(3)) instead of three: ν_d(n) = ν_b(n − 2) = 1. This is why (63) with the factor 3
fails at n = 2, 4 (the paper's Table 2 has the correct value 1). Relation (61) holds at n = 5 and the value ν_b(4) = 3
arises only because a second crossing exists there.

**Remark 4.7 (description of the optimal solutions).** Under (U) (in particular for n ≤ 30) every optimal solution is
obtained from the recursive algorithms of the paper by the following choices only (Lemma 3.1 read forwards for (c),
backwards for (d)): in (c) with n odd, after the crossing, the last move of the odd tower N2 → O (a move of disc 1) and
the first move of the even tower E → N2 (a move of disc 2) may be exchanged; in (d) with n even, after the crossing, the
last move of the even tower N2 → E (disc 2) may be postponed until after the first three moves of the odd tower O → N2
(discs 1, 3, 1), and if it is, the first of these three moves may in addition be made before the last move of disc 4;
plus the exceptional crossings of Remark 4.6 at the levels n ≤ 5 of the recursion. The recursion
b_n → c_{n−1} or d_{n−1} → b_{n−3} passes through exactly one such choice (2 or 3 ways) every three levels, so ν_b is multiplied by
2·3 every six levels.

## 5. The three relations that hold for all n

**Theorem 5.1.** For every n ≥ 1:

1. ν_a(n) = ν_b(n − 1)²;
2. if n is even, ν_c(n) = ν_b(n − 1);
3. if n is odd, ν_d(n) = ν_b(n − 1).

These are (60), the even case of (62) and the odd case of (63). The proof does not use Conjecture 2.

*Proof.* (1) By Theorem H, Dir < Det for objective (a), and Γ_n(0, 2) = {sep_{n−1}}. By Proposition 3.3,
ν_a(n) = N(0^{n−1}, sep_{n−1}) · N(sep_{n−1}, 2^{n−1}). The first factor is ν_b(n − 1). The mirror σ (Lemma 2.5 of the main file) is an
automorphism fixing sep and exchanging 2^{n−1} and 0^{n−1}, and paths are reversible, so the second factor is ν_b(n − 1) too.
(2) Let n be even. By Theorem G.1, Dir < Det and disc n moves N1 → N2 at sep_{n−1}; so ν_c(n) = ν_b(n − 1) · N(sep_{n−1}, t'), t' = (odd
discs on O, even discs on N2). The pair (sep_{n−1}, t') is tight and only the even tower moves (E → N2, legal because the odd
discs are on O): by Lemma 2.2 there is one shortest path. (3) The same with Theorem G.2 and the odd tower O → N2. ∎

(The paper states these three relations as the heuristically "expected" ones; the content of the proof is that the
largest disc cannot take the detour, which is Theorems G and H.)

## 6. Exact computation: (U) for n ≤ 30

**Theorem 6.1 (computer-assisted, exact).** (i) B_30 = b_30 = 88929 and D_30 = d_30 = 93610; with Theorems G, H this gives
Conjecture 2 for n = 30 (A_30 = 2B_29 + 1 = a_30, C_30 = B_29 + 2^14 = c_30), in addition to Theorem B (n ≤ 29).
(ii) For every 6 ≤ n ≤ 30: E_b(n) = {z_b(n)}; E_c(n) = {z_c(n)} if n is odd; E_d(n) = {z_d(n)} if n is even. For n ≥ 10 every
other state z of the gate satisfies d(0, z) + d(z, t') + 1 ≥ optimum + 2 (for 6 ≤ n ≤ 9 the smallest excess is 1 for (b) and 2
for (c), (d)). (iii) Consequently, by Corollary 4.5 (with the exact values of the optima for n ≤ 30 in place of
Theorem J): **for every n ≤ 30 the numbers of optimal solutions are those of the corrected Conjecture 4**:

 ν_a(n) = ν_b(n − 1)²;  ν_b(n) = 2ν_b(n − 3) (n even), 3ν_b(n − 3) (n odd), n ≥ 5;  ν_c(n) = ν_b(n − 1) (n even), 2ν_b(n − 2) (n odd ≥ 3);
 ν_d(n) = 3ν_b(n − 2) (n even ≥ 6), ν_b(n − 1) (n odd), ν_d(2) = ν_d(4) = 1;  ν_b(0..4) = 1, 1, 1, 1, 3.

(For example ν_a, ν_b, ν_c, ν_d at n = 30: 15116544, 2592, 3888, 11664. Table for all n ≤ 30: `scripts/out/check2_28.txt`.)

*Proof.* `scripts/cross.c` is `../scripts/boundary.c` (exact gate recursion on the boundary family, Propositions 3.1–3.4)
with one addition: for each objective whose gate is not {sep} it lists every gate state z with
d(0, z) + d(z, t') + 1 ≤ optimum + SLACK, and prints the minimum excess over the gate states grouped by the highest free disc
in which they differ from the canonical crossing. Run with M = 28 (levels 1..28 of the metric) it treats the objectives
for n ≤ 29. `scripts/cross2.c` is the same program with one more step (argument EXTRA = 1): from the level-28 metric it
computes, by Proposition 3.2, the three rows d_29(0^29, z), d_29(z, sep_29), d_29(z, t') for all z in the gate
G_29(even, 2) (32-bit integers), hence Dir, the excess of every gate state and the optimal crossings for objectives (b)
and (d) at n = 30; Dir < Det holds by Theorem I, so Dir is the optimum. `scripts/check_cross.py` checks the optima
against the candidates, uniqueness, that the unique crossing is the canonical one, the leg lengths of Lemmas 4.1, 4.2,
and evaluates the recurrences. Outputs: `scripts/out/cross_28.txt`, `scripts/out/check_28.txt` (n ≤ 29);
`scripts/out/cross2_28.txt`, `scripts/out/check2_28.txt` (n ≤ 30; its lines for n ≤ 29 are identical to `cross_28.txt`,
a second run). The extra step of `cross2` was compared with the full computation of the next level for M = 12, 13
(identical lines for n = 14, 15). ∎

Independent confirmations: (i) direct counts of shortest paths (Proposition 3.3, all crossings summed, 64-bit with
overflow checks) for n ≤ 25: Theorem D of the main file; they equal the values above. (ii) `./cross 21 21 2` prints, for
n ≤ 22, the numbers N(0, z), N(z, t') at each optimal crossing: for 6 ≤ n ≤ 22 they are (ν_c or ν_d(n − 1), 1) for (b),
(ν_b(n − 2), 2) for (c), (ν_b(n − 2), 3) for (d), as in Lemmas 4.1, 4.2 (`scripts/out/cross_21.txt`, check (N)).
(iii) `scripts/firstleg.py 16` compares Lemma 4.1 with the exact Dir and Det for n ≤ 17.
(iv) `scripts/bfs_cross.py 11` finds the optimal crossings by plain breadth-first search of all 3^n states (no gate
recursion) for n ≤ 11: the same sets as `cross.c`, including the exceptional ones of Remark 4.6
(`scripts/out/bfs_cross_11.txt`). (v) The exploration scripts of Section 7 recompute the excess of every gate state for
n ≤ 17 from the independent Python implementation `../explore/bnd.py` of the boundary metric: same minima.

**Observed structure of the excess (not proved).** Number the free discs of the gate j = 0, 1, … from the smallest, and
let e_j be the minimum of the excess over the gate states whose highest free disc differing from the canonical crossing
is the j-th one. For every 8 ≤ n ≤ 30: e_j = 2^{j+2} − 2 for all free discs except the four largest (objective (b)) or the
three largest ((c), (d)); for those largest free discs e_j is smaller than 2^{j+2} − 2 but still of the order of 2^{n/2}
(e.g. n = 29, (b): 2, 6, 14, …, 2046, 3070, 6143, 4095, 17554; (c): 2, 6, …, 4094, 6143, 12288, 7021). The second-best
crossing differs from the canonical one in the smallest free disc only and costs exactly 2 more (one move in each leg).

## 7. What is open, and what was tried for (U)

**Open:** (U) for n ≥ 31; equivalently (61) for all n, (62) for odd n and (63) for even n. By Theorem 4.3 a
counterexample to Conjecture 4 could only have *more* optimal solutions than conjectured, through an additional
optimal crossing.

(U) is a strict form of the Gate Lemma of the main file (Section 9): d(0^{n−1}, z) + d(z, t') + 1 > optimum for every gate
state z other than the canonical one, whereas Conjecture 2 is the same statement with ≥. The following was tested
(scripts `scripts/explore_*.py`; numerical, n ≤ 17):

1. *The lower-bound system of Theorem J (gate3) is not strict.* Replacing d(0, z) by the gate3 profile F(z) and keeping
   the exact second leg: for (c), (d) the minimum over non-canonical z of F(z) + d(z, t') + 1 − optimum is 2 for 6 ≤ n ≤ 17 (as
   for the exact distances), but for (b) it is 0 for n ≡ 0, 1 (mod 4), n ≥ 8: at the state that differs from z_b in the
   smallest free disc the profile is d(0, z_b) − 1, while the true distance is d(0, z_b) + 1. Replacing also the second leg by the gate3 look-ahead bound LB_3 gives
   0 for (b), (c) and (d) from n = 8 on (minimisers: canonical top digits, all low free discs on N2). So the existing
   certificate cannot be turned into a proof of (U) by inspecting its equality cases; the loss is in the low discs, where
   gate3 uses class projection and the two classes interact (a disc may not enter N1 or N2 over a smaller disc of the
   other class).
2. *No "nearest point" shortcut.* d(0^m, z) ≥ d(0^m, t_m) holds for the gate states whose three largest free discs are
   canonical (with strict inequality for m ≥ 10, m ≤ 17 tested), but fails by a margin growing like 2^{m/2} for states with
   one of the two largest free discs on N2; those states are excluded only by the second leg.
3. *Deleting the two smallest discs* (the induction that proves Lemma 3.1) does not apply directly: the restriction of
   an optimal solution to the discs ≥ 3 need not be optimal a priori, and the main file (Section 9.2, item 1) shows
   that moves of small and large discs can be traded against each other in near-optimal solutions.

4. *A structural fact about the first leg (proved here, not yet exploited).* Let z ∈ G_m(c, 2), let e_1 < … < e_κ be the
   discs of class c among 1..m, φ the other class, and take any path from 0^m to z. Let τ_i be the time of the last move
   of e_i (it ends on N2). Then (i) τ_κ < τ_{κ−1} < … < τ_1, because e_i can only land on N2 when the smaller discs of its
   class are not there; (ii) at time τ_i no φ-disc smaller than e_i is on N2; (iii) after τ_i no φ-disc larger than e_i
   enters or leaves N2, because e_i is a smaller disc of the other class lying on N2 (main file, Lemma 2.1). Hence a free
   disc D = e_i + 1 which is on N2 in z made its last move in the interval (τ_{i+1}, τ_i), and after τ_1 only φ-discs move,
   those larger than e_1 and not on N2 being confined to N1 and their parity peg. So the low free digits of z are decided
   in the last phases of the first leg, and the observed excess 2^{j+2} − 2 is exactly the cost of carrying the tower of the
   j + 1 smallest free discs from the parity peg to N2 before the crossing and back after it (2 h(j + 1) moves). A proof
   for the low digits along this line needs a bound for d(y, z) − d(y, z_canonical) over all states y that can occur at
   time τ_{i+1}; this was not done, and the three or four largest free discs would still need a separate argument.

A proof of (U) along the lines of Theorem J would need an anchor system that is exact *and strict* in the low digits,
i.e. that records the order in which the two classes use N1 and N2 below the three-level look-ahead. This was not
attempted.

## 8. Reproduction

```
cd conj4/scripts
gcc -O3 -march=native -fopenmp -o cross cross.c && gcc -O3 -march=native -fopenmp -o cross2 cross2.c
OMP_NUM_THREADS=6 ./cross2 28 0 2 1 > out/cross2_28.txt 2> out/cross2_28.log  # Theorem 6.1, n <= 30 (25-35 min on 6 threads, about 25 GB RAM)
python3 check_cross.py out/cross2_28.txt ../../scripts/out/boundary_28.txt > out/check2_28.txt
OMP_NUM_THREADS=6 ./cross 28 0 2 > out/cross_28.txt 2> out/cross_28.log      # the same for n <= 29 without the extra step (optional)
python3 check_cross.py out/cross_28.txt ../../scripts/out/boundary_28.txt > out/check_28.txt
OMP_NUM_THREADS=6 ./cross 21 21 2 > out/cross_21.txt 2> out/cross_21.log     # n <= 22 with counts at every crossing (5 s)
python3 check_cross.py out/cross_21.txt > out/check_21.txt
python3 interleave.py 11 > out/interleave_11.txt                             # Lemma 3.1 by enumeration (2 min)
python3 firstleg.py 16 > out/firstleg.txt                                    # Lemma 4.1 (certificate + exact Dir, Det for n <= 17)
python3 bfs_cross.py 11 out/cross_21.txt > out/bfs_cross_11.txt              # optimal crossings by plain BFS, n <= 11 (3 min)
python3 explore_ftight3.py 16 ; python3 explore_near.py 17 3                 # Section 7 (exploration only)
```

Files: `scripts/cross.c`, `scripts/cross2.c` (exact computation), `scripts/check_cross.py`, `scripts/interleave.py`, `scripts/firstleg.py`,
`scripts/bfs_cross.py` (proof-relevant checks); `scripts/explore_ftight.py`, `explore_ftight2.py`, `explore_ftight3.py`, `explore_near.py`
(exploration for Section 7; they import `../gate3/gen.py` and `../explore/bnd.py`); `scripts/out/` (outputs).

What is trusted in Theorem 6.1: `cross.c`, `cross2.c` (the computation of the metric is that of `boundary.c`, unchanged, which the main file
cross-checks against brute-force BFS for n ≤ 20 and against a naive implementation on all boundary pairs for m ≤ 7), the
compiler and the hardware. All arithmetic is exact (integers; distances in 16 bits with an explicit overflow abort, sums
in 32 bits; counts in 64 bits checked through 128-bit products).
