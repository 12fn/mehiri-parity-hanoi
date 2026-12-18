"""audit-opus: compare my anchor profiles with exact distances computed by BFS on the physical
4-peg puzzle (pegs N1, N2, E, O; disc i may use N1, N2 and the peg of its parity).
Checks, on every gate state, Psi <= exact distance; beta_m <= B_m; obj_m <= d(0^m, t_m)."""
import sys
import itertools
from collections import deque
from mystep import initial, step, condI, condII, ncls, cost, tower, cand

# physical pegs: 0=N1, 2=N2, 'O'=3 (odd parity peg), 'E'=4 (even parity peg)


def phys(i, digit):
    if digit == 1:
        return 3 if i % 2 == 1 else 4
    return digit


def bfs(m, src):
    """src: tuple of digits x_1..x_m. returns dict state(int base 3, digit i at 3^(i-1)) -> dist"""
    pw = [3 ** i for i in range(m)]
    N = 3 ** m
    dist = bytearray(b'\xff') * N  # too small for distances > 254; use array
    import array
    dist = array.array('i', [-1]) * N
    s = sum(src[i] * pw[i] for i in range(m))
    dist[s] = 0
    dq = deque([s])
    while dq:
        u = dq.popleft()
        du = dist[u]
        digs = []
        v = u
        for i in range(m):
            digs.append(v % 3)
            v //= 3
        top = {}
        for i in range(m - 1, -1, -1):   # disc i+1; smaller overwrite
            top[phys(i + 1, digs[i])] = i
        for P, i in top.items():
            disc = i + 1
            for d2 in (0, 1, 2):
                if d2 == digs[i]:
                    continue
                Q = phys(disc, d2)
                if Q in top and top[Q] < i:
                    continue
                w = u + (d2 - digs[i]) * pw[i]
                if dist[w] < 0:
                    dist[w] = du + 1
                    dq.append(w)
    return dist, pw


def enc(z, pw):
    return sum(z[i] * pw[i] for i in range(len(z)))


def gate(m, cls, j):
    """all states of G_m(cls, j) as digit tuples x_1..x_m"""
    free = [i for i in range(1, m + 1) if i % 2 != cls]
    for digs in itertools.product((j, 1), repeat=len(free)):
        z = [j] * m
        for i, dg in zip(free, digs):
            z[i - 1] = dg
        yield tuple(z)


def psi_at(anchors_by_cond, conddiscs, freecls, m, z):
    key = tuple(z[i - 1] for i in conddiscs)
    low = tuple(z[i - 1] for i in range(1, m - 2) if i % 2 == freecls)
    return min(k + cost(a, po, low) for (k, a, po) in anchors_by_cond[key])


if __name__ == '__main__':
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    _, b, c, d = cand(M)
    P = initial()
    for m in range(1, M + 1):
        P = step(P)
        phi, cc = m % 2, 1 - m % 2
        d0, pw = bfs(m, (0,) * m)
        ds, _ = bfs(m, (1,) * m)
        viol = 0
        eq = [0, 0, 0]
        tot = [0, 0, 0]
        minslack = [None] * 3
        for z in gate(m, cc, 2):  # T_m
            e0 = d0[enc(z, pw)]
            es = ds[enc(z, pw)]
            vF = psi_at(P['F'], condI(m), phi, m, z)
            vS = psi_at(P['SI'], condI(m), phi, m, z)
            for idx, (v, e) in enumerate(((vF, e0), (vS, es))):
                tot[idx] += 1
                if v > e:
                    viol += 1
                    print('VIOLATION', m, idx, z, v, e)
                eq[idx] += (v == e)
        for z in gate(m, phi, 2):  # T'_m
            es = ds[enc(z, pw)]
            v = psi_at(P['SII'], condII(m), cc, m, z)
            tot[2] += 1
            if v > es:
                viol += 1
                print('VIOLATION SII', m, z, v, es)
            eq[2] += (v == es)
        Bm = d0[enc((1,) * m, pw)]
        t = tuple(1 if (i % 2 == phi) else 2 for i in range(1, m + 1))
        Tm = d0[enc(t, pw)]
        candt = c[m] if m % 2 else d[m]
        print('m=%d viol=%d eq(F,SI,SII)=%s/%s  beta=%d B=%d b=%d  obj=%d exact=%d cand=%d' % (
            m, viol, eq, tot, P['beta'], Bm, b[m], P['obj'], Tm, candt), flush=True)
        assert P['beta'] <= Bm and P['obj'] <= Tm and viol == 0
    print('BFS validation OK up to m=%d' % M)
