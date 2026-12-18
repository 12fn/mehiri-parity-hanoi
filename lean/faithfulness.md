# Faithfulness of the Lean definitions to the paper

Paper: N. Mehiri, "The Parity-Constrained Four-Peg Tower of Hanoi Problem and Its State Graph",
arXiv:2510.22361v2 (TCS 1088 (2026) 116283). Quotes below are from the arXiv text
(Section 2, Proposition 1, Section 4, Conjectures 1-3).

Only the objects in `Mehiri/Defs.lean`, `Mehiri/Puzzle.lean` (the move rule) and the sequences
`h3, a, b, c, d, h4` in `Mehiri/Seqs.lean` enter the statements of Conjectures 1, 2, 3. Everything else
(`anc`, `beta`, `detAlb`, `Tgate`, `Psi`, `AnchorP`, class projections) is auxiliary proof machinery.
Because every auxiliary statement is *proved* in Lean, a mistake in transcribing proof.md's anchor system
could make a proof fail, but cannot make a false theorem about the paper's objects go through.

## Pegs, discs, states

> "Consider four pegs partitioned as follows: P = {N1, N2} ∪ {O, E}, where N1 and N2 are neutral pegs that
> may hold discs of any label, O is the odd peg that may only hold discs with odd labels, and E is the even
> peg that may only hold discs with even labels. The discs are labeled from top to bottom as [n] = {1, 2, ..., n},
> with disc 1 being the smallest."

`inductive Peg | N1 | E | O | N2` and

```lean
def allowed : ℕ → Peg → Prop
  | _, .N1 => True | _, .N2 => True | L, .O => L % 2 = 1 | L, .E => L % 2 = 0
def parPeg (L : ℕ) : Peg := if L % 2 = 1 then .O else .E      -- p(d)
```

A state is a `List Peg` of length n, **largest disc first**: in `p :: t` the head is the peg of disc
`t.length + 1`. A list is a function from discs to pegs, and the stacking order on each peg is
determined by the labels, so this is the paper's "ordered 4-partition of [n]: S = (N1, E, O, N2)". Condition
(i) of a state (increasing on each peg) holds automatically; condition (ii) (parity) is `Valid allowed`.
Every state reachable from the start is `Valid` (`Step.valid`), so nothing is lost by allowing lists that
are not valid in the type.

## Moves

> "a move p → q ... is legal if and only if: 1. (classical rule): disc d is the topmost disc on p, and q is
> either empty or its top disc is larger than d; 2. (parity rule): both p and q permit the parity of d"

```lean
def HeadLegal (p q : P) (t : List P) : Prop :=
  p ≠ q ∧ al (t.length + 1) p ∧ al (t.length + 1) q ∧ p ∉ t ∧ q ∉ t
inductive Step : List P → List P → Prop
  | head {p q t} : HeadLegal al p q t → Step (p :: t) (q :: t)
  | tail (p) {t t'} : Step t t' → Step (p :: t) (p :: t')
```

`Step.head` moves the largest disc d = `t.length + 1` from p to q. "d is topmost on p" and "q is empty or its top
disc is larger than d" both say that no smaller disc, that is no entry of `t`, is on p or q: `p ∉ t ∧ q ∉ t`.
The parity rule is `al d p ∧ al d q`. `Step.tail` moves a smaller disc. Whether a smaller disc may move does
not depend on the larger discs below it, so legality is the same predicate on the sub-state `t`. A move with
`p = q` is not a move (it changes nothing). The puzzle is generic in `al`. The parity puzzle is `al := allowed`,
and the classical three-peg puzzle on `Fin 3` is `al := fun _ _ => True` (`al3`).

A solution is a `Path allowed x y` (the list of visited states, consecutive ones related by `Step`) and its
length is its number of moves. `Path.topMoves π` is the list of `(from, to)` of the moves in which the head
of the state changes, i.e. the moves of disc n.

## Objectives and true optima

> "Starting from the initial state S0 = ([n], ∅, ∅, ∅) ... (a) ... ([n], ∅, ∅, ∅) → (∅, ∅, ∅, [n]).
> (b) Parity separation ... → (∅, [n]0, [n]1, ∅). (c) Odd to O, even to N2 ... → (∅, ∅, [n]1, [n]0).
> (d) Odd to N2, even to E ... → (∅, [n]0, ∅, [n]1)."

```lean
def mk (f : ℕ → Peg) : ℕ → List Peg | 0 => [] | n + 1 => f (n + 1) :: mk f n
def start n := mk (fun _ => .N1) n
def tgtA n  := mk (fun _ => .N2) n
def sep n   := mk parPeg n                                        -- (b)
def tgtC n  := mk (fun L => if L % 2 = 1 then .O else .N2) n      -- (c)
def tgtD n  := mk (fun L => if L % 2 = 1 then .N2 else .E) n      -- (d)
noncomputable def A n := dist allowed (start n) (tgtA n)    -- likewise B, C, D
```

`dist al x y := sInf {k | Reach al x y k}` with `Reach al x y k := ∃ π : Path al x y, π.length = k`. The
`sInf ∅ = 0` convention never matters, because reachability is proved (`reach_A` ... `reach_D`, Upper.lean).
So `A n` is the paper's "optimum number of moves", the shortest-path distance in the state graph.

## Candidate values (Proposition 1, equations (3)-(6)) and h3, h4

> "a_n = 2b_{n−1} + 1 (3); b_n = c_{n−1} + h3^{⌊(n−1)/2⌋} + 1 (n even), d_{n−1} + h3^{⌊(n−1)/2⌋} + 1 (n odd) (4);
> c_n = b_{n−1} + h3^{⌊(n−1)/2⌋} + 1 (n even), b_{n−2} + 2h3^{⌊(n−1)/2⌋} + h3^{⌊(n−2)/2⌋} + 2 (n odd) (5);
> d_n = b_{n−2} + 3h3^{⌊(n−2)/2⌋} + 2 (n even), b_{n−1} + h3^{⌊(n−1)/2⌋} + 1 (n odd) (6),
> with initial conditions a0 = b0 = c0 = d0 = 0, and a1 = b1 = c1 = d1 = 1."

`Seqs.lean` defines `b c d` by mutual structural recursion exactly so (for `n = m + 2`,
`⌊(n−1)/2⌋ = (m+1)/2`, `⌊(n−2)/2⌋ = m/2`), `a 0 = 0`, `a (n+1) = 2 b n + 1`, `h3 k = 2^k − 1`, and
`h4 0 = 0`, `h4 n = min_{0≤k≤n−1} (2 h4 k + h3 (n−k))` (paper eq. (2)). Checked by `decide` against the
paper's Table 1: the first 15 values of a, b, c, d and the h4 row (`Seqs.lean`, `ThmE.h4_table`).

## The conjectures

> "Conjecture 1 (Largest-disc one-move property). In any optimal solution of objectives (a)–(d), disc n
> moves exactly once. More precisely: for objective (a), the unique move of disc n is from N1 to N2; for
> objective (b), ... from N1 to p(n); for objective (c), ... from N1 to N2 if n is even, and from N1 to O
> if n is odd; for objective (d), ... from N1 to N2 if n is odd, and from N1 to E if n is even."

```lean
def Conjecture1 : Prop := ∀ n, 1 ≤ n →
  (∀ π : Path allowed (start n) (tgtA n), π.length = A n → π.topMoves = [(.N1, .N2)]) ∧
  (∀ π : Path allowed (start n) (sep n),  π.length = B n → π.topMoves = [(.N1, parPeg n)]) ∧
  (∀ π : Path allowed (start n) (tgtC n), π.length = C n →
      π.topMoves = [(.N1, if n % 2 = 0 then .N2 else .O)]) ∧
  (∀ π : Path allowed (start n) (tgtD n), π.length = D n →
      π.topMoves = [(.N1, if n % 2 = 1 then .N2 else .E)])
```

"Optimal solution" means a path of length equal to the optimum. "Disc n moves exactly once, from N1 to X"
means the list of disc-n moves is exactly `[(N1, X)]`. The paper says n ≥ 0 nowhere for Conjecture 1. We
take n ≥ 1, since for n = 0 there is no disc n.

> "Conjecture 2 (Main optimality conjecture). For every n ≥ 0 ... An = an, Bn = bn, Cn = cn, and Dn = dn."

`def Conjecture2 : Prop := ∀ n, A n = a n ∧ B n = b n ∧ C n = c n ∧ D n = d n` (stated, not proved).

> "Conjecture 3. ... min{bn, cn, dn} ≥ hn4 for all n ≥ 7."

`def Conjecture3 : Prop := ∀ n, 7 ≤ n → h4 n ≤ min (b n) (min (c n) (d n))`.

## Known modelling choices (none affects the statements)

- `Path` is a `Type` (so that `topMoves` can be computed from it); `Reach` is its `Prop` truncation.
- States are not restricted to `Valid` lists in the type. Every path from `start n` stays valid, so the set of
  paths quantified over in Conjecture 1 is exactly the set of legal move sequences of the paper.
- No flat model (e.g. `Fin n → Peg` with an explicit "topmost disc" rule) has been formalised and proved equivalent.
  The equivalence above is argued in words, not in Lean.
