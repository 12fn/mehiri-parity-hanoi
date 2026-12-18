#!/usr/bin/env python3
"""Certificate for Theorem H (proof.md, Section 10):  Det_a(n) > 2 b_{n-1} + 1 for every n >= 2,
hence A_n = 2 B_{n-1} + 1 and Conjecture 1 holds for objective (a), for every n.

Everything is exact (Python integers and Fractions).  Four parts (run in the order 3, 1, 2, 4; part 4 = Theorem I, see main()):
  1. the five-sequence system (10.3) evaluated exactly, and inequality (10.4) > 2 b_{n-1} + 1 checked directly for 2 <= n <= M0+1;
  2. the symbolic part: the linear functions theta~ = alpha~ * 2^k (k = floor(m/2)) form a sub-solution of (10.3)
     for every m > M0, and satisfy the final inequality for every m >= M0  (each check has the form A*2^k + C >= 0
     for all k >= k0, verified as A >= 0 and A*2^k0 + C >= 0);
  3. the bounds b_{2k} <= (19/7) 2^k, b_{2k+1} <= (27/7) 2^k.
Optional: compare with the exact detour values of out/boundary_28.txt."""
import sys, os, re
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from candidates import abcd

def system(M):
    U = {1: 1}; W = {1: 1}; Y = {1: 1}; Z = {1: 1}; be = {0: 0, 1: 1}
    for m in range(2, M + 1):
        x = 2 ** (m // 2 - 1); y = 2 ** ((m - 1) // 2)
        u, w, yy, z, b = U[m - 1], W[m - 1], Y[m - 1], Z[m - 1], be[m - 1]
        U[m] = 1 + min(u + 2 * x - 1, w + x - 1, yy + x - 1, z + x)
        Y[m] = y + 1 + min(u + 2 * x - 1, w + x, yy + x, z + x)
        W[m] = b + 2 * x
        Z[m] = b + y + 2 * x
        be[m] = min(y + min(u + x - 1, w + 2 * x - 1, yy + x, z + x - 1), b + 2 * y)
    return U, W, Y, Z, be

def pairs(u, w, y, z, X):
    """the ten values kappa_a + kappa_a' + d3(a, mirror a')  (Table 10.4); X = 2^(f-1), f = number of free discs"""
    return [u + z, u + y + 1, 2 * u + X - 1, u + w + X, 2 * w + 1, w + y + X, w + z + X, 2 * y + X, y + z + X, 2 * z + X - 1]

def deta_lb(S, n):
    U, W, Y, Z, be = S; m = n - 1
    return 1 + 2 ** (m // 2) + min(pairs(U[m], W[m], Y[m], Z[m], 2 ** ((m + 1) // 2 - 1)))

M0 = 20                      # base level of the induction
EPS = Fr(1, 100)
# limiting coefficients of the system (value / 2^floor(m/2)); index 0: m even, 1: m odd
STAR = {'U': (Fr(7, 3), Fr(10, 3)), 'W': (Fr(35, 12), Fr(11, 3)), 'Y': (Fr(17, 6), Fr(13, 3)),
        'Z': (Fr(41, 12), Fr(14, 3)), 'b': (Fr(8, 3), Fr(23, 6))}
AL = {k: tuple(v * (1 - EPS) for v in vv) for k, vv in STAR.items()}
BUB = (Fr(19, 7), Fr(27, 7))  # b_m <= BUB[m%2] * 2^floor(m/2)

def main():
    ok = True
    # ---------- part 3: upper bounds for b
    for m in range(0, 400):
        assert abcd(m)[1] <= BUB[m % 2] * 2 ** (m // 2)
    # induction step of the bounds, symbolically: b_{2k} = b_{2k-3} + 7*2^(k-2) - 1, b_{2k+1} = b_{2k-2} + 5*2^(k-1) - 1
    assert BUB[1] / 4 + Fr(7, 4) <= BUB[0] and BUB[0] / 2 + Fr(5, 2) <= BUB[1]
    for m in range(3, 400):
        k = m // 2; g = 7 * 2 ** (k - 2) - 1 if m % 2 == 0 else 5 * 2 ** (k - 1) - 1
        assert Fr(abcd(m)[1]) == abcd(m - 3)[1] + Fr(g)
    print("part 3: b_{2k} <= (19/7) 2^k and b_{2k+1} <= (27/7) 2^k: recurrence (8.1) checked for m < 400, induction step checked symbolically")
    # ---------- part 1: direct check for small n
    S = system(M0 + 2); U, W, Y, Z, be = S
    for n in range(2, M0 + 2):
        lb = deta_lb(S, n); t = 2 * abcd(n - 1)[1] + 1
        assert lb > t, n
    print(f"part 1: Det_a(n) >= (10.4) > 2 b_(n-1) + 1 checked directly for 2 <= n <= {M0 + 1}; margins:",
          [deta_lb(S, n) - 2 * abcd(n - 1)[1] - 1 for n in range(2, M0 + 2)])
    # ---------- part 2: symbolic sub-solution for m > M0, in the variable K = 2^k, k = floor(m/2)
    for par in (0, 1):               # parity of m
        k0 = (M0 + 1 + (1 if (M0 + 1) % 2 != par else 0)) // 2   # smallest k with m > M0 of this parity
        # previous level m-1 has the other parity; its value is AL[.][1-par] * 2^floor((m-1)/2) = AL * K * sc
        sc = Fr(1, 2) if par == 0 else Fr(1)
        x = Fr(1, 2); y = Fr(1, 2) if par == 0 else Fr(1)        # x = 2^(nu-1) = K/2 ; y = 2^(mu') = K/2 (m even), K (m odd)
        p = {s: AL[s][1 - par] * sc for s in AL}
        u, w, yy, z, b = p['U'], p['W'], p['Y'], p['Z'], p['b']
        terms = {  # (coefficient of K, constant)
            'U': [(u + 2 * x, 0), (w + x, 0), (yy + x, 0), (z + x, 1)],
            'Y': [(y + u + 2 * x, 0), (y + w + x, 1), (y + yy + x, 1), (y + z + x, 1)],
            'W': [(b + 2 * x, 0)],
            'Z': [(b + y + 2 * x, 0)],
            'b': [(y + u + x, -1), (y + w + 2 * x, -1), (y + yy + x, 0), (y + z + x, -1), (b + 2 * y, 0)],
        }
        K0 = 2 ** k0
        for s, tl in terms.items():
            for (A, C) in tl:
                dA = A - AL[s][par]
                good = dA >= 0 and dA * K0 + C >= 0
                ok &= good
                if not good: print("FAIL sub-solution", par, s, A, C)
        # final inequality for m >= M0 of this parity: 1 + K + min pairs >= 2*BUB*K + 2   (strict > 2b+1)
        k1 = (M0 + (1 if M0 % 2 != par else 0)) // 2
        X = Fr(1, 2) if par == 0 else Fr(1)                       # X = 2^(ceil(m/2)-1)
        a = {s: AL[s][par] for s in AL}
        pl = [(a['U'] + a['Z'], 0), (a['U'] + a['Y'], 1), (2 * a['U'] + X, -1), (a['U'] + a['W'] + X, 0), (2 * a['W'], 1),
              (a['W'] + a['Y'] + X, 0), (a['W'] + a['Z'] + X, 0), (2 * a['Y'] + X, 0), (a['Y'] + a['Z'] + X, 0), (2 * a['Z'] + X, -1)]
        for (A, C) in pl:
            dA = 1 + A - 2 * BUB[par]; cc = 1 + C - 2          # (1 + K + A K + C) - (2 BUB K + 1) >= 1
            good = dA >= 0 and dA * 2 ** k1 + cc >= 0
            ok &= good
            if not good: print("FAIL final", par, A, C)
        print(f"part 2, m {'even' if par == 0 else 'odd'}: sub-solution inequalities hold for all k >= {k0}; final inequality for all k >= {k1}; "
              f"asymptotic margin coefficient >= {float(min(1 + A - 2 * BUB[par] for A, C in pl)):.4f}")
    # base of the induction
    for s, seq in (('U', U), ('W', W), ('Y', Y), ('Z', Z), ('b', be)):
        good = AL[s][M0 % 2] * 2 ** (M0 // 2) <= seq[M0]
        ok &= good
        if not good: print("FAIL base", s)
    print(f"part 2: base level m = {M0}: alpha~ * 2^{M0 // 2} <= exact value for U, W, Y, Z, beta")
    # numerical confirmation of the symbolic part far beyond M0 (not needed for the proof)
    S2 = system(300); U, W, Y, Z, be = S2
    for m in range(M0, 301):
        for s, seq in (('U', U), ('W', W), ('Y', Y), ('Z', Z), ('b', be)):
            assert AL[s][m % 2] * 2 ** (m // 2) <= seq[m]
        if m < 300: assert deta_lb(S2, m + 1) > 2 * abcd(m)[1] + 1
    print("confirmation: sub-solution <= exact system and Det_a bound > 2 b + 1 for all n <= 300 by direct evaluation")
    # optional comparison with exact detours
    f = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'boundary_28.txt')
    if os.path.exists(f):
        cnt = 0
        for line in open(f):
            mm = re.match(r'n=(\d+) a direct=(\d+) detour=(\d+)', line)
            if mm:
                n, di, de = map(int, mm.groups())
                if n >= 2:
                    assert deta_lb(S2, n) <= de, n; cnt += 1
        print(f"comparison: bound (10.4) <= exact Det_a(n) for the {cnt} values of n in out/boundary_28.txt")
    # ---------- part 4: Conjecture 1 for (b) all n, (c) n odd, (d) n even  (Theorem I)
    #   Det_b(n) = B_(n-1) + 2^(floor((n-1)/2)+1) >= beta_(n-1) + ...            > b_n >= B_n
    #   Det_c(n) >= beta_(n-1) + 3*2^k - 1   (n = 2k+1)                           > c_n >= C_n
    #   Det_d(n) >= beta_(n-1) + 2^(k+1) - 1 (n = 2k)                             > d_n >= D_n
    def det_lbs(n, bet):
        k = n // 2
        out = {'b': bet + 2 ** ((n - 1) // 2 + 1)}
        if n % 2 == 1: out['c'] = bet + 3 * 2 ** k - 1
        else: out['d'] = bet + 2 ** (k + 1) - 1
        return out
    idx = {'b': 1, 'c': 2, 'd': 3}
    S3 = system(300); be3 = S3[4]
    for n in range(2, 301):
        for o, v in det_lbs(n, be3[n - 1]).items():
            good = v > abcd(n)[idx[o]]
            ok &= good
            if not good: print("FAIL part 4 direct", n, o, v, abcd(n)[idx[o]])
    # symbolic, for n - 1 = m >= M0:  beta_m >= AL['b'][m%2] * 2^floor(m/2);  upper bounds for b_n, c_n, d_n from BUB
    ab_e, ab_o = AL['b']
    sym = [  # (name, coefficient of 2^k in (lower bound of Det) - (upper bound of candidate), constant)
        ('b, n=2k   (m odd,  2^floor(m/2) = 2^k/2)', ab_o / 2 + 1 - BUB[0], 0),
        ('b, n=2k+1 (m even)', ab_e + 2 - BUB[1], 0),
        ('c, n=2k+1 (m even), c_n = b_(2k-1) + 5*2^(k-1) - 1', ab_e + 3 - (BUB[1] / 2 + Fr(5, 2)), 0),
        ('d, n=2k   (m odd),  d_n = b_(2k-2) + 3*2^(k-1) - 1', ab_o / 2 + 2 - (BUB[0] / 2 + Fr(3, 2)), 0),
    ]
    for name, A, C in sym:
        good = A > 0 and C >= 0
        ok &= good
        print(f"part 4 symbolic [{name}]: margin >= {float(A):.4f} * 2^k {'OK' if good else 'FAIL'}")
    for n in range(3, 300):   # the two candidate identities used above
        k = n // 2
        if n % 2 == 1: assert abcd(n)[2] == abcd(n - 2)[1] + 5 * 2 ** (k - 1) - 1
        else: assert abcd(n)[3] == abcd(n - 2)[1] + 3 * 2 ** (k - 1) - 1
    print("part 4: Det > candidate checked directly for 2 <= n <= 300 and symbolically for n > M0 + 1")
    if os.path.exists(f):
        cnt = 0
        for line in open(f):
            mm = re.match(r'n=(\d+) ([bcd]) direct=(\d+) detour=(\d+)', line)
            if mm:
                n = int(mm.group(1)); o = mm.group(2); de = int(mm.group(4))
                if n >= 2 and o in det_lbs(n, be3[n - 1]):
                    assert det_lbs(n, be3[n - 1])[o] <= de, (n, o); cnt += 1
        print(f"comparison: the Det lower bounds of part 4 are <= the exact detours in {cnt} cases of out/boundary_28.txt")
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1
if __name__ == "__main__":
    sys.exit(main())
