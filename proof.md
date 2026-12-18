# The parity-constrained four-peg Tower of Hanoi: what is proved about Mehiri's conjectures

Source of the conjectures: E.-M. Mehiri, *The Parity-Constrained Four-Peg Tower of Hanoi Problem and Its State
Graph*, arXiv:2510.22361v2 (19 June 2026); Theor. Comput. Sci. 1088 (2026), 116283. "The paper" below.

**Read this first.** Conjecture 1 is proved for all n by a short argument (Section 10). For Conjecture 2 (optimality for
all n) there is now a **computer-assisted proof** (Section 11 and `gate3/`): a paper argument that a certain recursive
"step" produces valid lower bounds, plus two programs, one evaluating the step exactly for n ≤ 140 and one certifying
closed forms for all n ≥ 30 in exact rational arithmetic. In that proof the definition of the step is a 150-line Python
function; it has been audited by two independent automated referees who found no error, but it has **not** been checked
by a human, is not hand-checkable in its present form, and is not formalised. Read Section 11 for the exact provisos.
Sections 1–11 do not depend on it. What is proved:

| Result | Statement | Nature |
|---|---|---|
| Theorem A | Structure of geodesics with respect to the largest disc; exact "gate recursion"; closure of a boundary family of size O(2^{n/2}) | proof, all n |
| Theorem B | Conjecture 2 holds for every n ≤ 29 | computer-assisted, exact |
| Theorem C | Conjecture 1 holds for every n ≤ 29 (superseded by Theorem I) | computer-assisted, exact |
| Theorem D | The numbers of optimal solutions agree with Conjecture 4 for every n ≤ 25, except ν_d(2) = ν_d(4) = 1 where the conjectured formula gives 3 (so Conjecture 4 as literally stated "for all n ≥ 1" is false at n = 2, 4) | computer-assisted, exact |
| Theorem G | For all n: C_n = B_{n−1} + 2^{(n−2)/2} (n even) and D_n = B_{n−1} + 2^{(n−1)/2} (n odd), and Conjecture 1 holds for these two cases; exact formula Det_b(n) = B_{n−1} + 2^{⌊(n−1)/2⌋+1}; Conjecture 2 at n−1 implies Conjecture 1 for (b) at n | proof, all n |
| Theorem H | For all n: Det_a(n) > 2b_{n−1} + 1, hence A_n = 2B_{n−1} + 1; Conjecture 2 for (a) at n ⇔ Conjecture 2 for (b) at n − 1 | proof, all n; a finite list of exact inequalities checked by script |
| Theorem I | **Conjecture 1 holds for every n ≥ 1 and all four objectives** (the largest disc moves exactly once in every optimal solution) | proof, all n; same certificate |
| Proposition 10.1 | Explicit lower bound B_n ≥ β_n (five-sequence system (10.3)); β_n ≥ 2.64·2^{n/2} for even n ≥ 20 and ≥ 3.795·2^{(n−1)/2} for odd n ≥ 21, i.e. more than 97 % of b_n | proof, all n |
| Theorem J (Section 11, `gate3/`) | **Conjecture 2 for all n**: A_n, B_n, C_n, D_n = a_n, b_n, c_n, d_n | computer-assisted (see provisos in Section 11); independent of Theorem B |
| Theorem E | Conjecture 3: min{b_n, c_n, d_n} ≥ h⁴_n for all n ≥ 7 | proof, all n |
| Proposition F | 2^{⌈n/2⌉} + 2^{⌊n/2⌋} − 2 ≤ A_n, B_n, C_n, D_n ≤ a_n, b_n, c_n, d_n; hence the true optima are Θ(2^{n/2}) | proof, all n |

Section 9 states exactly what is missing for Conjecture 2, and lists the lemmas that were tested numerically and failed.
After Theorems G, H, I the only statements left are the three *Dir* inequalities of the Gate Lemma: (b) for all n,
(c) for n odd, (d) for n even. Section 9 was written while these were open; Section 11 treats them.

Everything computer-assisted is reproducible with the scripts in `scripts/` (commands in Section 12).

---

## 1. Model and notation

Discs 1 < 2 < … < n. Pegs N1, N2 (any disc), E (even discs only), O (odd discs only). The *class* of disc i is its
parity. Each disc can be on exactly three pegs, so a state is a word x = (x_1, …, x_n) ∈ {0,1,2}^n with

- x_i = 0: disc i on N1;  x_i = 2: disc i on N2;  x_i = 1: disc i on its own parity peg P(i) (O if i is odd, E if i is even).

Every word is a state (on each peg the discs are stacked in increasing order; there are 3^n states). A move takes the top
disc of a peg to another peg allowed for it, onto no smaller disc. H_n is the state graph, d_n its distance. We write
x = p·x' when x_n = p and x' = (x_1,…,x_{n−1}); x' is the *restriction* of x.

Special states of m discs: 0^m (all on N1), 2^m (all on N2), sep_m = 1^m (all on parity pegs). The four objectives
start at 0^n and end at

- (a) 2^n;  (b) sep_n;  (c) odd discs at 1, even discs at 2;  (d) odd discs at 2, even discs at 1.

A_n, B_n, C_n, D_n are the true optima; a_n, b_n, c_n, d_n the candidate values of the paper (Proposition 1 there):
a_0=b_0=c_0=d_0=0, a_1=b_1=c_1=d_1=1, and with h(k) = 2^k − 1,

- a_n = 2b_{n−1} + 1;
- n even: b_n = c_{n−1} + h(⌊(n−1)/2⌋) + 1, c_n = b_{n−1} + h(⌊(n−1)/2⌋) + 1, d_n = b_{n−2} + 3h(⌊(n−2)/2⌋) + 2;
- n odd: b_n = d_{n−1} + h(⌊(n−1)/2⌋) + 1, c_n = b_{n−2} + 2h(⌊(n−1)/2⌋) + h(⌊(n−2)/2⌋) + 2, d_n = b_{n−1} + h(⌊(n−1)/2⌋) + 1.

For m ≥ 0, a class c and j ∈ {0, 2} define the **gate set**

  G_m(c, j) = { x ∈ {0,1,2}^m : x_i = j for all i of class c, and x_i ∈ {j, 1} for all i of the other class }.

It has 2^{f} elements, f = number of discs ≤ m not of class c. The **boundary family** is

  ∂_m = {sep_m} ∪ G_m(odd,0) ∪ G_m(odd,2) ∪ G_m(even,0) ∪ G_m(even,2),  |∂_m| ≤ 1 + 2·2^{⌈m/2⌉} + 2·2^{⌊m/2⌋}.

## 2. Basic lemmas

**Lemma 2.1 (move rule).** In state x, disc i can move from position a to position b ≠ a if and only if for every j < i:
x_j ∉ {a, b} if j has the class of i, and x_j ∉ {a, b} ∩ {0, 2} if j has the other class.

*Proof.* Disc i can leave its peg iff no smaller disc is on that peg, and can enter the target peg iff no smaller disc is
on it. A disc j of the same class is on the physical peg of position a iff x_j = a. A disc j of the other class shares
only the pegs N1, N2 with disc i, so it is on the physical peg of position a iff a ∈ {0,2} and x_j = a. ∎

**Corollary 2.2 (gates).** Let disc i have class c, and let i move between positions a and b in a state whose restriction
to the discs 1..i−1 is z. Then

- if {a, b} = {0, 2}: z = sep_{i−1};
- if {a, b} = {a', 1} with a' ∈ {0, 2}: z ∈ G_{i−1}(c, 2 − a');

and conversely these conditions make the move legal. We write Γ_i(a,b) for this set of z ({sep_{i−1}} or a gate set). ∎

**Lemma 2.3 (deletion).** Let S be a set of discs. From a path in H_n delete all moves of discs outside S and restrict
every state to S. The result is a legal path of the same puzzle on the disc set S (every disc keeps its class).

*Proof.* By Lemma 2.1 the legality of a move of disc i is a condition on smaller discs, one condition per smaller disc; it
remains true when some of the smaller discs are ignored. ∎

Two special cases are used.

- S = {1,…,m}: the result is a path in H_m.
- S = a class: by Lemma 2.1 the rule becomes the rule of the classical three-peg Tower of Hanoi on the pegs N1, P, N2.
  Hence, writing x_c for the restriction of x to class c and d³ for the classical three-peg distance,

  **(2.1)** d_n(x, y) ≥ L(x, y) := d³(x_odd, y_odd) + d³(x_even, y_even),

  and in any path from x to y the discs of class c make at least d³(x_c, y_c) moves.

**Lemma 2.4 (the largest disc is invisible).** The legality of a move of a disc i < n does not depend on x_n. Hence for
each p the states p·x' induce a copy of H_{n−1}, and deleting from a path any set of moves of disc n such that the
remaining moves of disc n are still consistent (each starts where the previous one ended) leaves a legal path.

*Proof.* Lemma 2.1 involves only discs smaller than the moving disc. For the second statement, a remaining move of disc n
happens at the same configuration of the smaller discs as before, so Corollary 2.2 still holds for it. ∎

**Lemma 2.5 (mirror).** σ: exchange the positions 0 and 2 of every disc. σ is an automorphism of H_n, fixes sep_n and
exchanges 0^n and 2^n. Paths are reversible. Hence d(sep_m, 2^m) = d(sep_m, 0^m) = d(0^m, sep_m) = B_m. ∎

## 3. Theorem A: geodesics, the gate recursion and the boundary family

**Proposition 3.1.** Let x = p·x', y = q·y' be states of H_n and let π be a shortest path from x to y.

1. If p = q, disc n does not move in π, and d_n(x, y) = d_{n−1}(x', y').
2. If p ≠ q, disc n moves in π either exactly once (p → q) or exactly twice (p → r → q, r the third position).

*Proof.* Let p = p_0, p_1, …, p_k = q be the successive positions of disc n along π (consecutive ones differ). If
p_i = p_j for some i < j, delete the moves number i+1, …, j of disc n. The remaining moves of disc n are consistent, so by
Lemma 2.4 we get a legal path from x to y which is shorter by j − i ≥ 1, a contradiction. So the p_i are pairwise
distinct, which gives k = 0 if p = q and k ∈ {1, 2} otherwise. If k = 0, π is a path in a copy of H_{n−1} and conversely
(Lemma 2.4). ∎

**Proposition 3.2 (gate recursion).** For p ≠ q and r the third position,

  d_n(p·x', q·y') = min( Dir, Det ),

  Dir = 1 + min { d_{n−1}(x', z) + d_{n−1}(z, y') : z ∈ Γ_n(p, q) },

  Det = 2 + min { d_{n−1}(x', z_1) + d_{n−1}(z_1, z_2) + d_{n−1}(z_2, y') : z_1 ∈ Γ_n(p, r), z_2 ∈ Γ_n(r, q) }.

Moreover Dir (resp. Det) is the length of a shortest path from x to y among those in which disc n moves exactly once
(resp. exactly twice).

*Proof.* Take a path in which disc n moves exactly once. At that move the smaller discs are in some z ∈ Γ_n(p,q)
(Corollary 2.2); before and after, the path consists of moves of smaller discs, i.e. of a path x' → z and a path z → y' in
H_{n−1} (Lemma 2.4). Conversely any such pair of paths and the move of disc n at z form a legal path. Hence the shortest
such path has length Dir. The same argument with two moves gives Det. By Proposition 3.1 a shortest path is of one of the
two kinds. ∎

**Proposition 3.3 (counting).** Let N_n(x, y) be the number of shortest paths. If p = q, N_n(p·x', p·y') = N_{n−1}(x', y').
If p ≠ q,

  N_n(x, y) = [Dir ≤ Det] Σ_z N(x', z) N(z, y') + [Det ≤ Dir] Σ_{z_1, z_2} N(x', z_1) N(z_1, z_2) N(z_2, y'),

the sums being over the minimisers in the definitions of Dir and Det.

*Proof.* By Proposition 3.1 and the proof of 3.2, a shortest path is determined by, and determines, the number of moves of
disc n (1 or 2), the configuration(s) of the smaller discs at these moves, and the sub-paths between them, each of which
must be shortest. ∎

**Proposition 3.4 (boundary closure).** For m ≥ 1:

1. if x ∈ ∂_m then x' ∈ ∂_{m−1};
2. every Γ_m(a, b) is contained in ∂_{m−1};
3. 0^m, 2^m, sep_m and the targets of (c) and (d) belong to ∂_m.

Consequently the restriction of d_m (and of N_m) to ∂_m × ∂_m is computed from the restriction of d_{m−1} (and N_{m−1})
to ∂_{m−1} × ∂_{m−1} by Propositions 3.1–3.3, with no reference to any other state.

*Proof.* (1) The restriction of an element of G_m(c,j) is in G_{m−1}(c,j), and sep_m restricts to sep_{m−1}.
(2) Corollary 2.2. (3) 0^m ∈ G_m(c,0), 2^m ∈ G_m(c,2); the target of (c) is the element of G_m(even, 2) with all odd
discs at 1, the target of (d) is the element of G_m(odd, 2) with all even discs at 1. For the last statement apply 3.1–3.3
to x, y ∈ ∂_m: all arguments of d_{m−1} that occur are restrictions of x, y or elements of gates. ∎

This gives an exact algorithm with O(4^{m/2}) memory and O(8^{m/2}) time per level instead of the 3^n of a search of H_n.

**Corollary 3.5 (Conjecture 1 is a strict inequality).** For each objective, with x = 0^n and y the target:
*disc n moves exactly once in every optimal solution* ⇔ Dir < Det. In that case its unique move is from N1 to its final
peg, as stated in Conjecture 1. ∎

**Corollary 3.6.** A_n = min( 2B_{n−1} + 1, Det_a(n) ). In particular A_n ≤ 2B_{n−1} + 1, with equality iff no solution
moving disc n through its parity peg is shorter.

*Proof.* Γ_n(0,2) = {sep_{n−1}}, so Dir = 1 + d(0^{n−1}, sep_{n−1}) + d(sep_{n−1}, 2^{n−1}) = 2B_{n−1} + 1 by Lemma 2.5. ∎

## 4. Upper bounds

A_n ≤ a_n, B_n ≤ b_n, C_n ≤ c_n, D_n ≤ d_n for all n: this is Proposition 1 of the paper (Algorithms 1–4 are legal and
have these lengths). The legality is immediate from Corollary 2.2: every move of a largest remaining disc is made at a
state of the corresponding gate, and every "H3" block moves one class while the pegs it uses carry no smaller disc of the
other class. As an independent check, `scripts/upper_bound_sim.py` executes the four algorithms move by move, checks every
move and the final state, and compares the lengths, for all n ≤ 22.

## 5. Theorems B, C, D (computer-assisted, exact)

**Theorem B.** For every 1 ≤ n ≤ 29: A_n = a_n, B_n = b_n, C_n = c_n, D_n = d_n.

**Theorem C.** For every 1 ≤ n ≤ 29 and each of the four objectives, Dir < Det. Hence (Corollary 3.5) disc n moves
exactly once in every optimal solution: Conjecture 1 holds for n ≤ 29.

**Theorem D.** For every 1 ≤ n ≤ 25 the numbers ν_a(n), ν_b(n), ν_c(n), ν_d(n) of optimal solutions equal the values
given by the recurrences of Conjecture 4, with exactly these exceptions: ν_d(2) = 1 and ν_d(4) = 1, where the recurrence
ν_d(n) = 3ν_b(n−2) gives 3 (and ν_c(1) = 1, where the recurrence 2ν_b(n−2) is not defined). The paper's own Table 2
lists ν_d(2) = ν_d(4) = 1, so the table is right and the formula needs "n ≥ 6" (n even) for ν_d.

*Proof of B, C, D.* `scripts/boundary.c` implements Propositions 3.1–3.4 literally: for m = 1, 2, …, 28 it computes the
matrix of d_m on ∂_m × ∂_m from the matrix for m−1, and for m ≤ 24 also the matrix of N_m (64-bit integers, every product
and sum checked for overflow through 128-bit arithmetic; the program aborts on overflow). For each n ≤ 29 it prints Dir
and Det of Proposition 3.2 for the four objective pairs (0^n, target), computed from the level n−1 matrix, and for
n ≤ 25 the count of Proposition 3.3. `scripts/check_boundary.py` compares min(Dir, Det) with a_n, b_n, c_n, d_n, checks
Dir < Det, and compares the counts with Conjecture 4. Output: `scripts/out/boundary_28.txt`. ∎

The exact statement of what is trusted: the C program (about 100 lines), the compiler, and the hardware. Independent
checks of the program:

1. `scripts/xcheck_boundary.py`: a separate naive implementation of Propositions 3.2–3.3 in Python, compared with
   brute-force breadth-first search (distances and numbers of shortest paths) on **all** pairs of boundary states for
   m ≤ 7 (8 on request): no mismatch.
2. `scripts/bfs/pc4.c`: breadth-first search of all 3^n states from 0^n. Stored outputs for n ≤ 20
   (`scripts/bfs/pc4_small.txt`, `scripts/bfs/pc4_n16_20.txt`) agree with `boundary` for n ≤ 20.
3. `scripts/bfs/conj1.c` (stored output for n ≤ 16): no state on any geodesic has disc n on the third peg; agrees with
   Theorem C for n ≤ 16.
4. `scripts/bfs/count_bfs.py`: shortest-path counts by plain BFS for n ≤ 9 (larger on request); agree with `boundary`.

Some values of (Dir, Det), to show the margins:

| n | (a) | (b) | (c) | (d) |
|---|---|---|---|---|
| 12 | 235, 291 | 167, 181 | 149, 199 | 176, 244 |
| 16 | 973, 1193 | 687, 742 | 614, 815 | 723, 997 |
| 26 | 31577, 38599 | 22224, 23980 | 19884, 26320 | 23394, 32171 |
| 28 | 63173, 77217 | 44459, 47970 | 39778, 52651 | 46799, 64353 |

## 6. Proposition F: unconditional bounds for all n

**Proposition F.** For all n ≥ 0 and X ∈ {A, B, C, D}:  2^{⌈n/2⌉} + 2^{⌊n/2⌋} − 2 ≤ X_n ≤ x_n. Hence X_n = Θ(2^{n/2}).

*Proof.* In each objective each class is a tower on N1 at the start and a tower on another peg at the end. By (2.1) the
⌈n/2⌉ odd discs make at least h(⌈n/2⌉) moves and the ⌊n/2⌋ even discs at least h(⌊n/2⌋). The upper bound is Section 4;
x_n = O(2^{n/2}) by the paper's closed forms (or by Lemma 7.1 and Step 0 of Section 8). ∎

(The paper proves Θ(2^{n/2}) for the candidate sequences only.)

## 7. Theorem G: what class projection proves for all n

**Lemma 7.1.** For all k ≥ 0: b_{2k} ≤ (19/7)·2^k and b_{2k+1} ≤ (27/7)·2^k. Consequently b_{2k} ≤ 3·2^k − 3 and
b_{2k+1} ≤ 2^{k+2} − 3 for all k ≥ 0.

*Proof.* By (8.1) below, b_{2k} = b_{2k−3} + 7·2^{k−2} − 1 (k ≥ 2) and b_{2k+1} = b_{2k−2} + 5·2^{k−1} − 1 (k ≥ 1). By
induction b_{2k} ≤ (27/7 + 7)·2^{k−2} = (19/7)·2^k and b_{2k+1} ≤ (19/7 + 5)·2^{k−1} = (27/7)·2^k; the base cases are
b_0 = 0, b_1 = 1, b_2 = 2. Then (19/7)·2^k ≤ 3·2^k − 3 for k ≥ 4 and (27/7)·2^k ≤ 2^{k+2} − 3 for k ≥ 5; the remaining
cases are b_0, b_2, b_4, b_6 = 0, 2, 7, 17 ≤ 0, 3, 9, 21 and b_1, b_3, b_5, b_7, b_9 = 1, 4, 11, 26, 56 ≤ 1, 5, 13, 29, 61. ∎

**Lemma 7.2.** δ_n := b_{n−1} + 2^{⌊(n−1)/2⌋+1} − b_n ≥ 1 for all n ≥ 1.

*Proof.* δ_1, δ_2, δ_3 = 1, 1, 2. For n ≥ 4, (8.1) applied to b_n and b_{n−1} gives δ_{2k} = δ_{2k−3} and
δ_{2k+1} = δ_{2k−2} + 3·2^{k−2}. ∎

**Theorem G.** For every n ≥ 1, with Dir and Det as in Proposition 3.2 for the objective named in the index:

1. **(c), n even.** Dir_c(n) = B_{n−1} + 2^{(n−2)/2} < Det_c(n). Hence C_n = B_{n−1} + 2^{(n−2)/2}, and disc n moves exactly
   once in every optimal solution of (c).
2. **(d), n odd.** Dir_d(n) = B_{n−1} + 2^{(n−1)/2} < Det_d(n). Hence D_n = B_{n−1} + 2^{(n−1)/2}, and disc n moves exactly
   once in every optimal solution of (d).
3. **(b).** Det_b(n) = B_{n−1} + 2^{⌊(n−1)/2⌋+1}, so B_n = min( Dir_b(n), B_{n−1} + 2^{⌊(n−1)/2⌋+1} ). If B_{n−1} = b_{n−1},
   then Det_b(n) > b_n ≥ B_n, so disc n moves exactly once in every optimal solution of (b) on n discs.
4. **(a).** Dir_a(n) = 2B_{n−1} + 1 (Corollary 3.6).

So the recurrences of the paper for c_n (n even) and d_n (n odd) are theorems about the true optima, and Conjecture 2
for these two cases follows from Conjecture 2 for (b) at n − 1.

*Proof.* (1) Let n = 2k + 2. Below disc n there are k even discs and k + 1 odd discs. The direct move of disc n is
N1 → N2, at sep_{n−1}; so Dir = d(0^{n−1}, sep_{n−1}) + 1 + d(sep_{n−1}, t') where t' has the odd discs at 1 and the even
discs at 2. Here d(sep_{n−1}, t') = h(k): at least h(k) by (2.1), and the classical transfer of the even tower from E to
N2 through N1 is legal because all odd discs are on O (Lemma 2.1). So Dir = B_{n−1} + 2^k.
In a path counted by Det, disc n moves N1 → E → N2. By Corollary 2.2, at the first of these moves the k smaller even
discs are all on N2, and at the second they are all on N1; they start on N1 and end on N2. By (2.1) they make at least
3h(k) moves. The k + 1 odd discs go from N1 to O: at least h(k+1) moves. So
Det ≥ 3h(k) + h(k+1) + 2 = 5·2^k − 2 ≥ b_{2k+1} + 2^k + 1 ≥ Dir + 1, by Lemma 7.1 and B_{n−1} ≤ b_{n−1}.

(2) Let n = 2k + 1. Below disc n there are k odd and k even discs. As in (1), Dir = B_{n−1} + 1 + h(k) = B_{n−1} + 2^k.
In a path counted by Det, disc n moves N1 → O → N2; the k smaller odd discs are all on N2 at the first move, all on N1 at
the second, and end on N2: at least 3h(k) moves. The even discs go from N1 to E: at least h(k) moves. So
Det ≥ 4h(k) + 2 = 2^{k+2} − 2 ≥ b_{2k} + 2^k + 1 ≥ Dir + 1 by Lemma 7.1.

(3) Let c be the class of n and k_c = ⌊(n−1)/2⌋ the number of smaller discs of class c. A path counted by Det_b moves disc
n by N1 → N2 → P, at sep_{n−1} and then at some z ∈ G_{n−1}(c, 0). So
Det_b = 2 + B_{n−1} + min_z [ d(sep_{n−1}, z) + d(z, sep_{n−1}) ] = 2 + B_{n−1} + 2h(k_c): for every such z the class-c
discs go from P to N1, at least h(k_c) moves by (2.1), and the bound is attained by the z with the other class on its
parity peg. If B_{n−1} = b_{n−1}, Lemma 7.2 gives Det_b(n) = b_n + δ_n > b_n ≥ B_n. ∎

`scripts/theoremG_check.py` checks Lemmas 7.1 and 7.2 for indices ≤ 5000 and compares the formulas of Theorem G with
the exact values of Dir and Det computed by `boundary` for n ≤ 29.

Remark. The same argument does not settle the other cases. For (a) the class-projection bound on Det_a is about
4·2^{n/2−1/2}, below 2b_{n−1} + 1. For (b), (c) with n odd, and (d) with n even, disc n crosses a gate with many elements
and Dir itself is the unknown quantity (Section 9).

## 8. Theorem E: Conjecture 3

h⁴_n is defined as in the paper, equation (2): h⁴_0 = 0, h⁴_n = min{ 2h⁴_k + 2^{n−k} − 1 : 0 ≤ k ≤ n−1 }.
(By Bousch's theorem this is the optimum of the four-peg problem; the proof below uses only the recurrence.)

**Theorem E.** min{b_n, c_n, d_n} ≥ h⁴_n for all n ≥ 7. (It fails for 2 ≤ n ≤ 6, and there is equality at n = 7: d_7 = h⁴_7 = 25.)

*Proof.* Step 0, simplified recurrences. Putting h(k) = 2^k − 1 in the definitions (Section 1): for k ≥ 1

  c_{2k} = b_{2k−1} + 2^{k−1},  c_{2k+1} = b_{2k−1} + 5·2^{k−1} − 1,  d_{2k} = b_{2k−2} + 3·2^{k−1} − 1,  d_{2k+1} = b_{2k} + 2^k,

and b_{2k} = c_{2k−1} + 2^{k−1}, b_{2k+1} = d_{2k} + 2^k. Substituting the first line into the second:

  **(8.1)** b_j = b_{j−3} + g_j for all j ≥ 3, where g_{2k} = 7·2^{k−2} − 1 (k ≥ 2) and g_{2k+1} = 5·2^{k−1} − 1 (k ≥ 1).

Step 1: e_j := b_j − 2b_{j−4} ≥ 15 for all j ≥ 7. From (8.1), for j ≥ 7, e_j = e_{j−3} + (g_j − 2g_{j−4}), and
g_{2k} − 2g_{2k−4} = 7·2^{k−3} + 1 > 0, g_{2k+1} − 2g_{2k−3} = 5·2^{k−2} + 1 > 0. So e_j > e_{j−3} for j ≥ 10 (so that
e_{j−3} is among e_7, e_8, …), and e_7 = 18, e_8 = 24, e_9 = 34.

Step 2: x_n ≥ 2x_{n−4} + 15 for x ∈ {b, c, d} and all n ≥ 9. For b this is Step 1. By Step 0, for k ≥ 3,

- c_{2k} − 2c_{2k−4} = e_{2k−1} + 2^{k−2};
- c_{2k+1} − 2c_{2k−3} = e_{2k−1} + 5·2^{k−2} + 1;
- d_{2k} − 2d_{2k−4} = e_{2k−2} + 3·2^{k−2} + 1;
- d_{2k+1} − 2d_{2k−3} = e_{2k} + 2^{k−1};

each is ≥ 15 as soon as the index of e is ≥ 7, which holds for n ≥ 9 (for n = 2k ≥ 10: 2k−2 ≥ 8; for n = 2k+1 ≥ 9: 2k−1 ≥ 7).

Step 3: h⁴_n ≤ 2h⁴_{n−4} + 15 for n ≥ 4 (take k = n − 4 in the definition).

Step 4, induction. For n = 7, 8, 9, 10: (b_n, c_n, d_n) = (26, 30, 25), (38, 34, 40), (56, 65, 54), (81, 72, 85) and
h⁴_n = 25, 33, 41, 49. For n ≥ 11 let x ∈ {b, c, d} attain the minimum at n. Then
x_n ≥ 2x_{n−4} + 15 ≥ 2 min{b,c,d}_{n−4} + 15 ≥ 2h⁴_{n−4} + 15 ≥ h⁴_n, using Step 2, the induction hypothesis at
n − 4 ≥ 7, and Step 3. ∎

`scripts/conj3_check.py` re-checks the identities of Step 0, the base values of Steps 1 and 4, each inequality of Steps
1–3 and the final statement, for all n ≤ 5000.

Note. Theorem E is a statement about the candidate sequences. Together with Theorem B it gives
min{B_n, C_n, D_n} ≥ h⁴_n for 7 ≤ n ≤ 29; for larger n the comparison of the true optima with h⁴_n depends on Conjecture 2.

## 9. Conjecture 2 for all n: the gap, stated exactly

By Proposition 3.2, Theorem G and induction, Conjecture 2 for all n is **equivalent** to the following family of
inequalities, in which every distance is between states of fewer discs.

**Gate Lemma (open).** For every n ≥ 2, with m = n − 1, c the class of n and P the parity position:

- (b), every n: d_m(0^m, z) + d_m(z, sep_m) ≥ b_n − 1 for every z ∈ G_m(c, 2). (Det_b needs nothing more, by Theorem G.3.)
- (c) with n odd, (d) with n even: d_m(0^m, z) + d_m(z, t') ≥ c_n − 1 (resp. d_n − 1) for every z ∈ G_m(c, 2), where t' is
  the target restricted to m discs, and Det ≥ c_n (resp. d_n).
- (a): Det_a(n) ≥ 2b_{n−1} + 1. **Now proved for all n: Theorem H (Section 10).**
- The two inequalities Det ≥ c_n, Det ≥ d_n above are **now proved for all n: Theorem I (Section 10)**. What remains
  open is exactly the three families of inequalities over z ∈ G_m(c, 2).
- (c) with n even and (d) with n odd need nothing: Theorem G.1, G.2.

The difficulty is that a gate has 2^{⌈m/2⌉} or 2^{⌊m/2⌋} elements z, and d_m(0^m, z) + d_m(z, t) is a flat function
of z near its minimum (for n = 8, objective (b): the 16 values range from 37 = b_8 − 1 to 61 and eight of them are ≤ 42). The canonical
z (the one used by the paper's algorithm) is a minimiser for every n ≤ 29 by Theorem B, but a proof for all n needs a
lower bound for d_m(pure state, z) for all the "mixed" z, and the recursion for that quantity involves distances between
two mixed states. I did not find a family of inequalities closed under Proposition 3.2 and strong enough.

### 9.1 A rigorous relaxation that is numerically exact (not a proof)

Let s be *pure* (each class a tower on one position). Define V_m(s, y) for y ∈ ∂_m by the recursion of Proposition
3.2 in which the first leg d(s', z) is replaced by V_{m−1}(s', z), a leg starting at sep by V_{m−1}(sep, ·), and every
other leg d(z, y') by LB_r(z, y'), where LB_0 = L of (2.1) and LB_r is obtained by applying the recursion of Proposition
3.2 to LB_{r−1} (r levels of exact look-ahead, then class projection). By induction V_m(s, y) ≤ d_m(s, y): a valid lower
bound. Computed values (`explore/vlook.py`; b_n − V, c_n − V, d_n − V for the three objectives):

- r = 0 (class projection only): deficit 0 for n ≤ 8, then n = 9: (0,1,0), n = 10: (1,0,0), n = 11: (0,2,1),
  n = 12: (2,0,1), n = 13: (1,5,2), n = 14: (5,1,2). So class projection after the first crossing does **not** prove the conjecture.
- r = 3: deficit 0 for (b), (c), (d) for every n ≤ 16.

So "exact recursion before the first move of the largest disc, three levels of exact recursion plus class projection
after it" loses nothing for n ≤ 16. Turning this into a proof needs a closed form (or an inductively closed lower bound)
for V_m(s, z) over all gate elements z; this is the precise open step. (For objective (a) the same scheme needs the
symmetric treatment of Corollary 3.6 and a bound on Det_a.)

For objective (a) only the exclusion of the detour is missing (Theorem G.4), and there the class-projection relaxation
already has room: the r = 0 lower bound for Det_a(n) exceeds 2b_{n−1} + 1 by 1, 2, 3, 3, 5, 7, 7, 13, 13, 25, 23, 49, 43, 97, 83
for n = 2, …, 16 (`explore/deta.py`). So "A_n = 2B_{n−1} + 1 for all n" is probably provable by solving the r = 0
recursion in closed form; this was not done.

### 9.2 Lemmas tested against exhaustive computation that FAILED

Each was a candidate step of a proof. All are false; the scripts are in `explore/`.

1. *Per-disc counting.* "Σ_i (minimum number of moves of disc i over all solutions) = optimum." False: for n = 10 the sum
   is 62 for (b) while B_10 = 81 (`minmv.c`). There is a trade-off between discs.
2. *Per-class counting.* "min #odd moves + min #even moves over optimal solutions = optimum" is false (n = 4, (b): 3 + 3 < 7)
   (`t1.py`).
3. *Set relaxation.* Replacing gates by set-to-set distances collapses (scout's `setdp.py`: 69 against 15779 at n = 24).
4. *Class projection after the crossing* (r = 0 above): fails from n = 9 on.
5. *Pure crossings.* "Between pure states there is a shortest path on which every disc moves only when all smaller discs
   are pure." False already for n = 6 (from 0^6 to the target of (d) such paths need 8 more moves) (`rdist2 n 0 0`).
6. *Nearly pure crossings, general statement.* "Between states that are pure below their largest disc, there is a shortest
   path on which a disc moves only when the smaller discs are pure below their largest one." True for n ≤ 10 and n = 12,
   **false for n = 11 and n = 13** (0^n → (disc n on O, the rest on N1): excess 2 and 8) (`rdist2 n 1 1`). The restriction of
   this statement to pure endpoints holds for n ≤ 13 (`rdist2 n 1 0`), and is what Conjecture 2 needs, but the natural
   inductive strengthening is false.
7. *Anchors for mixed targets.* "From a pure state to a boundary state there is a shortest path whose crossings are nearly
   pure." False from n = 8 (`rdist3`, `rdist4`). The variant for two boundary states, "an optimal crossing can be chosen nearly
   pure or equal to the restriction of one of the two states", is false from m = 8 (`anch.py`).
8. *Digit-wise crossings.* "The optimal crossing z between x', y' can be chosen digit by digit from (x'_i, y'_i)." False
   (`t5.py`).
9. *Normalisation.* "For z in a gate G and a pure target t there is a nearly pure w ∈ G on a shortest path from z to t",
   and the same on the source side. Both false (`t7.py`, `geoanch.py`).

10. *Anchor triangle.* "For every gate element z: max over nearly pure z* of [d(s', z*) − d(z, z*)] + 1 + LB_3(z, t') ≥ optimum",
    i.e. bounding the first leg by the triangle inequality through a pure or nearly pure state and the second leg by
    look-ahead plus class projection. False from n = 5 (pure z*) and n = 6 (nearly pure z*), with a deficit that grows
    with n (`slack.py`).

### 9.3 Why the look-ahead relaxation is not a finite scalar induction, and what its structure is (18 Dec, afternoon)

All statements here are numerical observations (scripts in `explore/`), not theorems.

1. *The relaxation stays exact.* `explore/vlook2.py`: with second legs LB_3 (and LB_4) the relaxation of 9.1 gives
   b_n, c_n, d_n exactly for every n ≤ 22 (outputs `explore/vlook2_20_4.txt`, `explore/vlook2_24_3.txt`); with LB_0, LB_1, LB_2 the deficits for
   (b, c, d) are the same, e.g. (11, 47, 23) at n = 19.
2. *The facts it needs are not finitely many scalars.* `explore/need.py n 3` propagates downwards which inequalities
   "V_m(pure source, y) ≥ N" beyond class projection are required to certify the three targets at level n. At level
   m < n the required set is a whole gate set (2^{⌈m/2⌉} or 2^{⌊m/2⌋} facts, e.g. 257 at level 15 for n = 16), and the number
   of *tight* ones (required value = value of the relaxation) is 3, 5, 5, 5, 9, 9, 9, 9, 17 at levels 6, 7, …, 14, 15:
   it roughly doubles every four levels. So "a bounded number of sub-distances per level with closed forms
   α·2^{⌊m/2⌋} + β" does not exist in this literal form; this is why route 1 as first planned fails.
3. *The tight facts have product structure.* At level 15 (n = 16) the tight crossings for objectives (b) and (d) are the
   gate states (largest disc first) 22·1212·B·B'·2 and 12·1212·B·B'·2 with blocks B, B' ∈ {2222, 1212} and last digit 1 or 2,
   and the value of the relaxation is additive over the blocks (weights 24, 6, 1 with one sign for the prefix 22 and the
   opposite sign for the prefix 12). These are alternative optimal crossings; they explain the growth of the number of
   optimal solutions in Conjecture 4.
4. *The first-leg profile is not generated by class projection from anchors, but it is so conditionally on the three
   largest discs.* Replacing, after every level, the profile on each gate set by its largest L-Lipschitz minorant
   (`explore/vreg.py`) brings the deficits of look-ahead 0 back. Doing the same separately on each class of gate states
   with the same three largest digits (`explore/vregc.py M 3 99 3`) keeps b_n, c_n, d_n exact for n ≤ 18, and each
   profile then has at most 10 irreducible anchors, with counts depending only on the parity of n for n ≥ 14. Conditioning on
   one or two largest digits is not enough.

Item 4 says that an extension of the anchor system of Section 10 (anchors conditioned on the three largest digits of the
target, second legs expanded by three levels of Proposition 3.2 before class projection) should be finite and exact. A
proof of Conjecture 2 along this line would consist of (i) the derivation of that system, as in Proposition 10.1, and
(ii) exact closed forms for its constants (period 6 in n with a linear term, as for b_n) verified term by term.
Section 11 reports the outcome: this was carried through, with one change (anchors must also carry "events").

## 10. Theorems H and I: objective (a) reduces to (b), and Conjecture 1 holds for all n

This section proves, for every n, the last item of the Gate Lemma (objective (a)) and every "Det" inequality. It uses
Proposition 3.2 with Corollary 2.2, the class projection (2.1), the mirror Lemma 2.5, the triangle inequality of the
three-peg distance d³, and at the end the upper bounds of Section 4 with Lemma 7.1; the lower bounds for
the first legs d(0^m, z) are organised as a finite system of five integer sequences.

### 10.1 Notation and three-peg facts

For f ≥ 1, j, q ∈ {0,1,2}, let **Tj@q** be the configuration of f discs of one class with the f − 1 smaller discs on
position j and the largest on position q, and T_j the tower of all f discs on j. Put X = 2^{f−1}. In the classical
three-peg puzzle:

- (F1) if two configurations agree on the largest disc, their distance is the distance of the configurations of the
  f − 1 smaller discs (the analogue of Proposition 3.1(1));
- (F2) if they differ on the largest disc, this disc moves at least once, and immediately before its last move the smaller
  discs form a tower on the peg that is neither the origin nor the destination of that move;
- (F3) the distance between two different towers of f − 1 discs is X − 1.

From these: d³(T2@1, T_2) ≥ 2X − 1, d³(T1@2, T_2) = d³(T0@2, T_2) = X − 1, d³(T0@1, T_2) ≥ X, and
d³(T2@1, T_1) = d³(T0@1, T_1) = X − 1, d³(T1@2, T_1) ≥ 2X − 1, d³(T0@2, T_1) ≥ X. (For T2@1 → T_2: the smaller discs
start and end as the tower on 2 and are a tower elsewhere in between, by F2; so 2(X − 1) + 1. For T0@1 → T_2: by F2
the smaller discs are a tower outside 2 before the last move of the largest disc, and must reach 2 afterwards. The other
cases are the same two arguments.) Also

- (F4) if w ∈ {0,1}^f then d³(w, T_2) ≥ X (the largest disc must move; apply F2 and F3).

`scripts/anchor_d3_check.py` confirms all these values by BFS for f ≤ 8 (a sanity check; the proofs are the lines above).

### 10.2 The anchor bound

For m ≥ 1 let φ be the class of m, c the other class, f = ⌈m/2⌉ the number of discs of class φ and g = ⌊m/2⌋ the number
of discs of class c among 1..m. Put 𝒯_m := G_m(c, 2). This is the gate set through which disc m + 1 must pass to move
from N1 to its parity position. For z ∈ 𝒯_m the class-c discs are a tower on 2 and z_φ ∈ {1,2}^f.

Define integer sequences by U_1 = W_1 = Y_1 = Z_1 = 1, β_0 = 0, β_1 = 1 and, for m ≥ 2, with
x = 2^{⌊m/2⌋−1} and y = 2^{⌊(m−1)/2⌋}:

**(10.3)**

    U_m = 1 + min( U_{m−1} + 2x − 1,  W_{m−1} + x − 1,  Y_{m−1} + x − 1,  Z_{m−1} + x )
    Y_m = y + 1 + min( U_{m−1} + 2x − 1,  W_{m−1} + x,  Y_{m−1} + x,  Z_{m−1} + x )
    W_m = β_{m−1} + 2x
    Z_m = β_{m−1} + y + 2x
    β_m = min( y + min( U_{m−1} + x − 1,  W_{m−1} + 2x − 1,  Y_{m−1} + x,  Z_{m−1} + x − 1 ),  β_{m−1} + 2y )

**Proposition 10.1 (anchor bound).** For every m ≥ 1, B_m ≥ β_m, and for every z ∈ 𝒯_m

  d_m(0^m, z) ≥ Ψ_m(z_φ) := min( U_m + d³(T2@1, z_φ), W_m + d³(T1@2, z_φ), Y_m + d³(T0@2, z_φ), Z_m + d³(T0@1, z_φ) ),

where the four configurations have f = ⌈m/2⌉ discs.

*Proof.* Induction on m. For m = 1: 𝒯_1 = {(1), (2)}, both at distance 1 from 0^1, and the four anchors are (1), (2),
(2), (1); B_1 = 1.

Let m ≥ 2 and assume the statement for m − 1. The class of m − 1 is c, so 𝒯_{m−1} = G_{m−1}(φ, 2), its free class is c
with ν := g ≥ 1 discs, and x = 2^{ν−1}; the number of φ-discs below m is μ := f − 1 and y = 2^μ. By Corollary 2.2 the
gates of disc m are Γ(0,1) = G_{m−1}(φ,2) = 𝒯_{m−1}, Γ(2,1) = G_{m−1}(φ,0), Γ(0,2) = {sep_{m−1}}. Write κ_b for the
constant (U, W, Y or Z at level m − 1) of an anchor b ∈ {T2@1, T1@2, T0@2, T0@1} (ν discs), so that
d(0^{m−1}, w) ≥ min_b κ_b + d³(b, w_c) for w ∈ 𝒯_{m−1}.

Let z = z'·q ∈ 𝒯_m, q ∈ {1, 2} the position of disc m; then z'_c = T_2 (ν discs) and z'_φ ∈ {1,2}^μ. By Proposition 3.2,
d(0^m, z) = min(Dir, Det), and we bound the four possibilities with (2.1) and the triangle inequality for d³.

*q = 2, Dir* (disc m: 0 → 2 at sep_{m−1}). Dir = 1 + B_{m−1} + d(sep_{m−1}, z') ≥ 1 + β_{m−1} + (2^ν − 1) +
d³(T_1, z'_φ) = W_m + d³(T1@2, z_φ), by F1.

*q = 2, Det* (0 → 1 → 2, at w_1 ∈ 𝒯_{m−1}, then w_2 ∈ G_{m−1}(φ,0)).
Det = 2 + d(0, w_1) + d(w_1, w_2) + d(w_2, z') for some such w_1, w_2. The φ-discs below m are the tower on 2 in w_1, on 0
in w_2: by (2.1), d(w_1,w_2) ≥ (y − 1) + d³(w_{1,c}, w_{2,c}) and d(w_2, z') ≥ d³(T_0, z'_φ) + d³(w_{2,c}, T_2). So, for
some anchor b, Det ≥ 2 + κ_b + [d³(b, w_{1,c}) + d³(w_{1,c}, w_{2,c}) + d³(w_{2,c}, T_2)] + y − 1 + d³(T_0, z'_φ). The
bracket is ≥ d³(b, T_2) and, since w_{2,c} ∈ {0,1}^ν, also ≥ x by F4. With 10.1, max(d³(b,T_2), x) ≥ 2x − 1, x, x, x for
b = T2@1, T1@2, T0@2, T0@1. Hence Det ≥ Y_m + d³(T0@2, z_φ) (F1).

*q = 1, Dir* (0 → 1 at w ∈ 𝒯_{m−1}). Dir = 1 + d(0,w) + d(w,z') ≥ 1 + κ_b + d³(b, w_c) + d³(w_c, T_2) + d³(T_2, z'_φ)
≥ 1 + κ_b + d³(b, T_2) + d³(T2@1, z_φ) ≥ U_m + d³(T2@1, z_φ).

*q = 1, Det* (0 → 2 at sep_{m−1}, then 2 → 1 at w ∈ G_{m−1}(φ,0)). Det = 2 + B_{m−1} + d(sep_{m−1}, w) + d(w, z') ≥
2 + β_{m−1} + (y − 1) + d³(T_1, w_c) + d³(w_c, T_2) + d³(T_0, z'_φ) ≥ β_{m−1} + y + 2^ν + d³(T0@1, z_φ) = Z_m + d³(T0@1, z_φ).

In all cases d(0^m, z) ≥ Ψ_m(z_φ).

*B_m.* B_m = d(0^m, sep_m) = min(Dir, Det) with disc m going 0 → 1. Dir = 1 + d(0,w) + d(w, sep_{m−1}) for some
w ∈ 𝒯_{m−1}, and d(w, sep_{m−1}) ≥ (y − 1) + d³(w_c, T_1); so Dir ≥ y + κ_b + d³(b, T_1), and d³(b, T_1) ≥ x − 1, 2x − 1, x,
x − 1 for the four anchors. Det = 2 + B_{m−1} + d(sep_{m−1}, w) + d(w, sep_{m−1}) with w ∈ G_{m−1}(φ, 0), and each of the two
distances is ≥ y − 1; so Det ≥ β_{m−1} + 2y. Hence B_m ≥ β_m. ∎

Numerically β_m = b_m for m ≤ 9 and m = 11, and β_m < b_m for m = 10 (80 < 81) and for 12 ≤ m ≤ 400: the anchor bound is the look-ahead-free
relaxation of Section 9.1 in closed form, and it does not prove the Gate Lemma for (b). Numerically
β_{2k}/2^k → 8/3 and β_{2k+1}/2^k → 23/6 (checked to m = 300; rigorously β_m ≥ 0.99 times these for m ≥ 20, by step (ii) of
Theorem H), against 19/7 and 27/7 for the candidates b_{2k}, b_{2k+1}.
`explore/anchsys_validate.py` compares Proposition 10.1 with the exact distances on all of 𝒯_m for m ≤ 15 (no violation;
equality somewhere for m ≤ 10).

### 10.3 The bound for Det_a

**Proposition 10.2.** For n ≥ 2 and m = n − 1, with X = 2^{⌈m/2⌉−1}:

**(10.4)** Det_a(n) ≥ 1 + 2^{⌊m/2⌋} + min( U+Z, U+Y+1, 2U+X−1, U+W+X, 2W+1, W+Y+X, W+Z+X, 2Y+X, Y+Z+X, 2Z+X−1 ),

all sequences taken at level m.

*Proof.* Disc n has class c (the class other than that of m), so Γ_n(0,1) = G_m(c,2) = 𝒯_m and Γ_n(1,2) = G_m(c,0) = σ𝒯_m.
By Proposition 3.2, Det_a(n) = 2 + d(0^m, z_1) + d(z_1, z_2) + d(z_2, 2^m) for some z_1 ∈ 𝒯_m, z_2 ∈ σ𝒯_m. By Lemma 2.5,
d(z_2, 2^m) = d(0^m, σz_2), and σz_2 ∈ 𝒯_m. By (2.1), d(z_1, z_2) ≥ (2^{⌊m/2⌋} − 1) + d³(z_{1,φ}, z_{2,φ}), the first term
for the class-c tower going from 2 to 0. With Proposition 10.1 for z_1 and σz_2 (anchors a, a') and the triangle
inequality, Det_a(n) ≥ 1 + 2^{⌊m/2⌋} + κ_a + κ_{a'} + d³(a, σa'). The ten values are lower bounds for d³(a, σa') over
the unordered pairs {a, a'}: σ(T2@1) = T0@1, σ(T1@2) = T1@0, σ(T0@2) = T2@0, σ(T0@1) = T2@1, and
d³(T2@1, T2@1) = 0; d³(T2@1, T2@0) ≥ 1; d³(T2@1, T0@1) = X − 1; d³(T1@2, T1@0) ≥ 1; d³(T0@1, T2@1) = X − 1; in the five
remaining pairs the largest disc moves (≥ 1) and the smaller discs change tower (≥ X − 1), so d³ ≥ X. ∎

### 10.4 Theorem H

**Theorem H.** For every n ≥ 2, Det_a(n) > 2b_{n−1} + 1 ≥ 2B_{n−1} + 1. Consequently, for every n ≥ 1:

1. A_n = 2B_{n−1} + 1;
2. disc n moves exactly once (from N1 to N2) in every optimal solution of objective (a): Conjecture 1 holds for (a);
3. Conjecture 2 for (a) at n is equivalent to Conjecture 2 for (b) at n − 1.

*Proof.* The second inequality is Section 4. For the first, let θ stand for any of U, W, Y, Z, β and define
θ̃_m = α̃_θ(parity of m) · 2^{⌊m/2⌋} with α̃ = (99/100)·α* and

| | U | W | Y | Z | β |
|---|---|---|---|---|---|
| α*, m even | 7/3 | 35/12 | 17/6 | 41/12 | 8/3 |
| α*, m odd | 10/3 | 11/3 | 13/3 | 14/3 | 23/6 |

(i) *Base.* θ̃_20 ≤ θ_20 for the five sequences (exact evaluation of (10.3)).
(ii) *Sub-solution.* For every m ≥ 21, θ̃_m is at most each of the terms on the right of (10.3) with θ̃_{m−1} in place of
θ_{m−1}. Writing K = 2^{⌊m/2⌋} (so x = K/2; y = K/2 and θ̃_{m−1} = α̃(odd)·K/2 if m is even; y = K and
θ̃_{m−1} = α̃(even)·K if m is odd), each of these 2 × 15 inequalities has the form A·K + C ≥ 0 with rational A ≥ 0 and
C ∈ {−1, 0, 1}, and A·2^{k_0} + C ≥ 0 at the first relevant k_0 (11 for m even, 10 for m odd).
Since the right-hand sides of (10.3) are non-decreasing in θ_{m−1}, (i) and (ii) give θ̃_m ≤ θ_m for all m ≥ 20.
(iii) *Final inequality.* For m ≥ 20, substituting θ̃_m in (10.4) and b_m ≤ (19/7)·2^k (m = 2k), (27/7)·2^k (m = 2k + 1)
(Lemma 7.1), the difference (10.4) − (2b_m + 2) is again ≥ A·K + C (now C ∈ {−2, −1, 0}) for each of the ten terms, with A ≥ 0.68 (m even),
A ≥ 0.54 (m odd), and is ≥ 0 for k ≥ 10.
(iv) For 2 ≤ n ≤ 21 the inequality (10.4) > 2b_{n−1} + 1 is checked by exact evaluation; the margins are
1, 2, 3, 3, 5, 7, 7, 13, 13, 25, 23, 49, 43, 97, 83, 191, 163, 381, 321, 759.

(i)–(iv) are verified in exact rational arithmetic by `scripts/anchor_a.py` (parts 1 and 2). Items 1–3 follow from
Corollaries 3.5 and 3.6 (for n = 1 they are trivial). ∎

The script also evaluates (10.3) and (10.4) directly for all n ≤ 300 and checks (10.4) ≤ exact Det_a(n) for n ≤ 29.

### 10.5 Theorem I: Conjecture 1 for all n

**Theorem I.** For every n ≥ 1 and each of the four objectives, Dir < Det. Hence in every optimal solution the largest
disc moves exactly once (Conjecture 1 holds for all n), without any assumption on Conjecture 2.

*Proof.* For n = 1 every objective has Dir = 1 < Det = 2. Let n ≥ 2. (a) is Theorem H; (c) with n even and (d) with n odd are Theorem G.1, G.2. In the three remaining cases it
suffices to show Det > candidate value, because the candidate is an upper bound for the optimum min(Dir, Det).

- (b): Det_b(n) = B_{n−1} + 2^{⌊(n−1)/2⌋+1} (Theorem G.3) ≥ β_{n−1} + 2^{⌊(n−1)/2⌋+1}.
- (c), n = 2k + 1: Det is the length of a shortest path with disc n going 0 → 2 → 1, so
  Det_c(n) = 2 + B_{n−1} + d(sep_{n−1}, w) + d(w, t') with w ∈ G_{n−1}(odd, 0) and t' = (odd discs on 1, even discs on 2).
  By (2.1) the k odd discs below n make ≥ 2(2^k − 1) moves (tower 1 → 0 → 1) and the k even discs ≥ 2^k − 1 (tower 1 → 2).
  So Det_c(n) ≥ β_{n−1} + 3·2^k − 1.
- (d), n = 2k: likewise with w ∈ G_{n−1}(even, 0), t' = (odd on 2, even on 1): the k − 1 even discs below n make
  ≥ 2(2^{k−1} − 1) moves and the k odd discs ≥ 2^k − 1. So Det_d(n) ≥ β_{n−1} + 2^{k+1} − 1.

Now compare with b_n, c_n = b_{n−2} + 5·2^{k−1} − 1 (n = 2k + 1) and d_n = b_{n−2} + 3·2^{k−1} − 1 (n = 2k) (these two
identities follow from the definitions in Section 1 and are checked for n < 300). For n − 1 ≥ 20, using β_{n−1} ≥ β̃_{n−1}
(Theorem H, step (ii)) and Lemma 7.1, the differences are at least 0.18·2^k, 0.78·2^k (b, n even/odd), 1.21·2^k (c),
1.04·2^k (d). For 2 ≤ n ≤ 300 the three strict inequalities are checked by exact evaluation of (10.3). Both are done by
`scripts/anchor_a.py` (part 4), which also checks that the three lower bounds are ≤ the exact detours for n ≤ 29. ∎

**What Theorems G, H, I leave open.** Conjecture 2 is now equivalent to the *Dir* parts of the Gate Lemma only:
B_n = b_n for all n (equivalently: d(0^m, z) + d(z, sep_m) ≥ b_{m+1} − 1 for all z ∈ 𝒯_m), together with the analogous
statement for (c) with n odd and (d) with n even. The anchor bound gives B_n ≥ β_n, which is more than 97 % of b_n
(numerically 98.2 % for n even and 99.4 % for n odd in the limit), but not b_n.

## 11. Theorem J: Conjecture 2 for all n (computer-assisted; read the provisos)

The full text is `gate3/derivation.md`; this section states what it contains and what it rests on.

**Method.** The anchor system of Section 10 is extended in the two ways suggested by Section 9.3: every leg between two
gate states is expanded by three levels of Proposition 3.2 before class projection is applied, and the anchored lower
bounds for d(0^m, z) and d(sep_m, z) are conditioned on the free digits of z among the three largest discs. One more
ingredient turned out to be necessary: an anchor is a triple (constant, three-peg configuration, sequence of *events*
"peg p carries none of the discs below a given one"), and its value at z is the constant plus the length of a shortest
three-peg walk from the configuration to z_low passing through the events in order. Dropping the events (triangle
inequality) loses exactness at m = 11.

**Paper part (derivation.md Sections 1–4).** Lemma G3.1: recursion on the largest disc for such constrained walks.
Proposition G3.2: for every m, every term of the step is a valid lower bound; hence B_m ≥ β_m and C_m (m odd), D_m (m even)
≥ obj_m, where β_m, obj_m are the integers produced by the step.

**Computer part.** (1) `gate3/gen.py` evaluates the step in exact integers: β_m = b_m and obj_m = c_m / d_m for every
m ≤ 140 (0.5 s per level; at most 24 anchors per level). (2) `gate3/cert.py` runs the same step function on a symbolic
backend in which every number is α·2^k + β·k + γ (k = ⌊m/2⌋) and every comparison is certified for all k ≥ 15; for each
residue of m mod 6 it maps the closed forms of level m − 1 exactly onto those of level m, the base levels 30–36 agree
with (1), the 22 three-peg tower costs it uses are proved by induction on the tower height, and the closed forms of β and
obj satisfy the recursions of b, c, d. Output: CERTIFICATE OK.

**Theorem J.** For every n ≥ 0: B_n = b_n; C_n = c_n; D_n = d_n; A_n = a_n.

*Proof, given the above.* B_n ≥ b_n for n ≤ 140 by (1) and for n ≥ 30 by (2); likewise C_n ≥ c_n (n odd), D_n ≥ d_n (n even).
C_n (n even) and D_n (n odd) follow from Theorem G.1, G.2, and A_n from Theorem H. The upper bounds are Section 4. ∎

**Provisos (strict).**

1. *The step is defined by code.* Proposition G3.2 proves the validity of the step as described in words; the object the
   programs evaluate is `gen.step` (about 150 lines) with `h3walk.py`. That the two coincide was checked by reading and by
   brute-force evaluation of the written step on every gate state for m ≤ 19 (author) and, with independent code, m ≤ 16
   (referee). The thousands of itineraries per level were not extracted into a human-readable list.
2. *"One symbolic run covers a residue class"* relies on `gen.step` depending on m only through its parity, relative disc
   indices and the backend numbers. This is a code-reading argument; supporting evidence: identical execution traces for
   m = 30 + r, 36 + r, 48 + r, 1002 + r for every residue r (referee).
3. *Weak points of the certificate found by the referee and checked separately:* the symbolic value of 2^μ in the backend
   and the anchor heights are not themselves pinned by the main comparison (they were verified by hand and against the
   integer backend for m = 6..40 and 5..39); the base and recursion parts carry real weight.
4. *Review status.* Two automated adversarial audits (one commissioned by the author of `gate3/`, one by me, the latter
   with its own BFS, its own brute-force step, its own symbolic backend and about 55 mutation tests; its files are in
   `review3/`) found no error. No human has checked it and nothing is formalised. The period 6 and the linear term have
   no conceptual explanation.
5. Inputs from this file: Proposition 3.2, (2.1), Lemma 2.5, Theorems G, H, and Section 4 (which relies on Proposition 1
   of the paper for the legality and length of its algorithms for all n).

**Consistency.** Theorem B (n ≤ 29, plain gate recursion on the whole boundary, C program) and Theorem J (anchors,
Python) are independent computations and agree. After Theorem J was obtained, `./boundary 28 24` was run again: output
byte-identical to `out/boundary_28.txt` (`out/check_rerun.txt`).

## 12. Reproduction

```
cd scripts
gcc -O3 -march=native -fopenmp -o boundary boundary.c
./boundary 28 24 > out/boundary_28.txt        # 32 threads: about 20 min, about 25 GB RAM
python3 check_boundary.py out/boundary_28.txt # Theorems B, C, D
python3 xcheck_boundary.py 7                  # recursion against brute force, all boundary pairs
python3 upper_bound_sim.py 22                 # Section 4
python3 conj3_check.py 5000                   # Theorem E
python3 theoremG_check.py out/boundary_28.txt # Theorem G (finite checks, comparison with exact values)
python3 anchor_a.py                           # Theorems H and I (exact rational certificate)
python3 anchor_d3_check.py                    # three-peg facts of Section 10.1 by BFS (sanity check)
(cd ../gate3 && python3 gen.py 140 && python3 cert.py)   # Theorem J (about 3 min)
python3 bfs/count_bfs.py 9                    # counts by plain BFS
gcc -O2 -o bfs/pc4 bfs/pc4.c && bfs/pc4 14    # plain BFS optimum for one n
```

`./boundary 22 22` takes 4 seconds and already gives Theorems B, C, D for n ≤ 23.
