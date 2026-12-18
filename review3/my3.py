# my own constrained three-peg walk solver: Dijkstra on (configuration, #events done); physical simulation of 3 pegs.
import heapq, sys, random
sys.path.insert(0, 'g')
def mycost(x, ev, y):
    # ev: list of (p, delta): no disc except the delta largest on peg p.  x[0] = smallest disc
    n = len(x); r = len(ev)
    def sat(s, e):
        p, dl = e
        return all(s[i] != p for i in range(0, max(n - dl, 0)))
    def nbrs(s):
        for i in range(n):
            if any(s[j] == s[i] for j in range(i)): continue       # not on top
            for g in range(3):
                if g != s[i] and not any(s[j] == g for j in range(i)):
                    yield s[:i] + (g,) + s[i + 1:]
    D = {(x, 0): 0}; H = [(0, x, 0)]
    while H:
        c, s, i = heapq.heappop(H)
        if D[(s, i)] < c: continue
        if s == y and i == r: return c
        if i < r and sat(s, ev[i]):
            if D.get((s, i + 1), 1 << 60) > c: D[(s, i + 1)] = c; heapq.heappush(H, (c, s, i + 1))
        for t in nbrs(s):
            if D.get((t, i), 1 << 60) > c + 1: D[(t, i)] = c + 1; heapq.heappush(H, (c + 1, t, i))
    return None
if __name__ == "__main__":
    import h3walk
    def hw(x, ev, y): return h3walk.cost(x, tuple((p, len(x) - dl) for p, dl in ev), y)
    mode = sys.argv[1]
    if mode == 'towers':
        import ast
        triples = []
        for line in open('out_cert_baseline.txt'):
            if 'cost(T_' in line:
                a = int(line.split('cost(T_')[1][0]); pegs = ast.literal_eval(line.split('empty pegs ')[1].split(', T_')[0]); b = int(line.split(', T_')[1][0])
                C = int(line.split('(')[-1].split(')')[0]); triples.append((a, tuple(pegs), b, C))
        print(len(triples), "triples"); bad = 0
        for n in range(1, int(sys.argv[2]) + 1):
            for a, pegs, b, C in triples:
                v = mycost((a,) * n, [(p, 0) for p in pegs], (b,) * n); h = hw((a,) * n, [(p, 0) for p in pegs], (b,) * n)
                if v != h: bad += 1; print("h3walk MISMATCH", n, a, pegs, b, v, h)
                if n >= 6 and v != 2 ** n + C: bad += 1; print("FORM MISMATCH", n, a, pegs, b, v, 2 ** n + C)
                if n < 6 and v != 2 ** n + C: print("  (info) form fails below N0 at n =", n, (a, pegs, b), v, 2 ** n + C)
            print("n =", n, "done, bad =", bad, flush=True)
    else:
        random.seed(int(sys.argv[2])); N = int(sys.argv[3]); bad = 0
        for it in range(N):
            n = random.randint(1, 8); r = random.randint(0, 5)
            def cfg():
                t = random.random()
                if t < .3: return (random.randint(0, 2),) * n
                if t < .7:
                    h = random.randint(0, min(3, n)); return (random.randint(0, 2),) * (n - h) + tuple(random.randint(0, 2) for _ in range(h))
                return tuple(random.randint(0, 2) for _ in range(n))
            x = cfg(); y = cfg(); ev = [(random.choice((0, 2, 0, 2, 1)), random.choice((0, 0, 0, 1, 2, 3))) for _ in range(r)]
            ev = [(p, min(dl, n)) for p, dl in ev]
            a = mycost(x, ev, y); b = hw(x, ev, y)
            if a != b: bad += 1; print("MISMATCH", x, ev, y, a, b)
        print(f"random structured instances n<=8, r<=5: {N} tested, {bad} mismatches")
