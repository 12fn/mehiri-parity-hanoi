import sys, importlib
res = {}
for d in ['g'] + [f'gm{i}' for i in range(1, 5)]:
    sys.path.insert(0, d)
    for mod in ('gen', 'h3walk'): sys.modules.pop(mod, None)
    import gen
    lv = gen.run(24); res[d] = lv; sys.path.pop(0)
for d in res:
    if d == 'g': continue
    first = None; bd = []
    for m in range(1, 25):
        if res[d][m] != res['g'][m] and first is None: first = m
        bd.append((res[d][m][3] - res['g'][m][3], res[d][m][4] - res['g'][m][4]))
    print(d, "first level whose full output differs from the true generator:", first, " (beta, obj) differences by level:", bd)
