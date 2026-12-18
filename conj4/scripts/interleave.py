#!/usr/bin/env python3
"""Lemma 3.1 of conj4/proof.md (check, not the proof): legal interleavings of two classical tower transfers.

P(a): the a smallest odd discs 1,3,..,2a-1 go from N2 to O through N1 (the unique shortest three-peg path, 2^a - 1 moves);
Q(b): the b smallest even discs 2,4,..,2b go from E to N2 through N1 (2^b - 1 moves).
Start: odd discs on N2, even discs on E.  A move of disc i from peg s to peg t is legal iff no smaller disc is on s or t
(physical pegs N1, N2, O, E).  An interleaving is a shuffle of P and Q in which every move is legal.

Prints, for all a <= A, b <= B, the number of legal interleavings and (run-length coded) the interleavings themselves, and
checks the statement of Lemma 3.1:
   b = a-1 >= 1 :  exactly  P^L Q^L'                       and  P^(L-1) Q P Q^(L'-1)
   b = a   >= 2 :  exactly  P^L Q^L' ,  P^(L-3) Q P^3 Q^(L'-1)  and  P^(L-3) Q P^2 Q P Q^(L'-2)
   a = b = 1    :  exactly  P Q
usage: python3 interleave.py [A [B]]      (default 9 9; the lemma is checked for a <= A)"""
import sys, functools
sys.setrecursionlimit(10 ** 6)
def hanoi(discs, s, t, v):
    if not discs: return []
    return hanoi(discs[:-1], s, v, t) + [(discs[-1], s, t)] + hanoi(discs[:-1], v, t, s)
def interleavings(a, b, limit=50):
    odd = list(range(1, 2 * a, 2)); ev = list(range(2, 2 * b + 1, 2))
    P = hanoi(odd, 'N2', 'O', 'N1'); Q = hanoi(ev, 'E', 'N2', 'N1')
    # positions after i moves of P / j moves of Q, as tuples
    posP = [dict((d, 'N2') for d in odd)]
    for d, s, t in P: nx = dict(posP[-1]); nx[d] = t; posP.append(nx)
    posQ = [dict((d, 'E') for d in ev)]
    for d, s, t in Q: nx = dict(posQ[-1]); nx[d] = t; posQ.append(nx)
    def legal(i, j, mv):
        d, s, t = mv
        return all(not (e < d and p in (s, t)) for e, p in posP[i].items()) and all(not (e < d and p in (s, t)) for e, p in posQ[j].items())
    LP, LQ = len(P), len(Q)
    cnt = [[0] * (LQ + 2) for _ in range(LP + 2)]
    cnt[LP][LQ] = 1
    for i in range(LP, -1, -1):
        for j in range(LQ, -1, -1):
            if i == LP and j == LQ: continue
            t = 0
            if i < LP and cnt[i + 1][j] and legal(i, j, P[i]): t += cnt[i + 1][j]
            if j < LQ and cnt[i][j + 1] and legal(i, j, Q[j]): t += cnt[i][j + 1]
            cnt[i][j] = t
    words = []
    def walk(i, j, w):
        if i == LP and j == LQ: words.append(w); return
        if i < LP and cnt[i + 1][j] and legal(i, j, P[i]): walk(i + 1, j, w + 'P')
        if j < LQ and cnt[i][j + 1] and legal(i, j, Q[j]): walk(i, j + 1, w + 'Q')
    if cnt[0][0] <= limit: walk(0, 0, '')
    return cnt[0][0], words, LP, LQ
def rle(w):
    out = []
    for ch in w:
        if out and out[-1][0] == ch: out[-1][1] += 1
        else: out.append([ch, 1])
    return ' '.join(f"{c}{n}" for c, n in out)
def check_structure(A):
    """the peg facts used in the proof of Lemma 3.1 (tail of P, head of Q, parity rule), for a, b <= A"""
    oth = {'N1': 'N2', 'N2': 'N1'}
    for a in range(1, A + 1):
        P = hanoi(list(range(1, 2 * a, 2)), 'N2', 'O', 'N1'); v = P[-1][1]; w = oth[v]
        assert P[-1] == (1, v, 'O') and (v == 'N2') == (a % 2 == 1)
        assert all(P[i][0] == 1 for i in range(0, len(P), 2)) and all(P[i][0] >= 3 for i in range(1, len(P), 2))
        if a >= 2: assert P[-3:] == [(1, w, v), (3, w, 'O'), (1, v, 'O')]
        if a >= 3: assert P[-7:-3] == [(1, v, 'O'), (3, v, w), (1, 'O', w), (5, v, 'O')]
        for i in range(1, len(P), 2):           # a non-smallest disc moves between two pegs; disc 1 is on the third one
            pos1 = [t for d, s, t in P[:i] if d == 1][-1]; assert pos1 not in P[i][1:]
        Q = hanoi(list(range(2, 2 * a + 1, 2)), 'E', 'N2', 'N1'); x = Q[0][2]; xb = oth[x]
        assert Q[0] == (2, 'E', x) and (x == 'N2') == (a % 2 == 1)
        if a >= 2: assert Q[:3] == [(2, 'E', x), (4, 'E', xb), (2, x, xb)]
        if a >= 3: assert Q[3:6] == [(6, 'E', x), (2, xb, 'E'), (4, xb, x)]
    print("structure of the tail of P(a) and the head of Q(b) as stated in the proof of Lemma 3.1: checked for a, b <= %d" % A)
if __name__ == "__main__":
    check_structure(14)
    A = int(sys.argv[1]) if len(sys.argv) > 1 else 9; B = int(sys.argv[2]) if len(sys.argv) > 2 else A
    ok = True
    for a in range(1, A + 1):
        for b in range(0, B + 1):
            if a + b > 22: continue
            n, words, L, L2 = interleavings(a, b)
            exp = None
            if b == a - 1 and b >= 1: exp = {'P' * L + 'Q' * L2, 'P' * (L - 1) + 'Q' + 'P' + 'Q' * (L2 - 1)}
            if b == a and a >= 2: exp = {'P' * L + 'Q' * L2, 'P' * (L - 3) + 'Q' + 'PPP' + 'Q' * (L2 - 1), 'P' * (L - 3) + 'Q' + 'PP' + 'Q' + 'P' + 'Q' * (L2 - 2)}
            if a == 1 and b == 1: exp = {'PQ'}
            if a == 1 and b == 0: exp = {'P'}
            tag = ''
            if exp is not None:
                good = (set(words) == exp and n == len(exp)); ok = ok and good; tag = '  [Lemma 3.1: %s]' % ('OK' if good else 'FAIL')
            if a <= 6 and b <= 6 or exp is not None:
                print(f"a={a} b={b}: {n} interleavings: " + ' | '.join(rle(w) for w in words) + tag, flush=True)
    print("Lemma 3.1 confirmed for all a <= %d: %s" % (A, ok))
