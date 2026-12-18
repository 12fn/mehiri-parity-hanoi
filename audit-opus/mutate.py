"""audit-opus: mutation tests -- each mutant of mystep.py makes one term of the step too large by 1 (an invalid
'lower bound'); the BFS validator must detect it (profile > exact distance somewhere, or beta/obj > exact)."""
import sys, subprocess, re
src = open('mystep.py').read()
muts = {
 'F1 Dir at sep +1': ("add(F, key, [(1 + bprev + kk, a, po)", "add(F, key, [(2 + bprev + kk, a, po)"),
 'F2 Det C0 +1': ("add(F, key, complete(ctx, 2, Fp[t1]", "add(F, key, complete(ctx, 3, Fp[t1]"),
 'F3 Dir C0 +1': ("add(F, key, complete(ctx, 1, Fp[t1]", "add(F, key, complete(ctx, 2, Fp[t1]"),
 'F4 Det C0 +1': ("complete(ctx, 2 + bprev,", "complete(ctx, 3 + bprev,"),
 'SI q=2 Dir +1': ("add(SI, key, complete(ctx, 1,", "add(SI, key, complete(ctx, 2,"),
 'SI q=2 Det +1': ("add(SI, key, [(2 * pw + kk, a, po)", "add(SI, key, [(2 * pw + 1 + kk, a, po)"),
 'SI q=1 +1': ("add(SI, key, list(SIIp[t2]))", "add(SI, key, [(kk + 1, a, po) for (kk, a, po) in SIIp[t2]])"),
 'SII Dir +1': ("lst += complete(ctx, 1,", "lst += complete(ctx, 2,"),
 'SII Det +1': ("lst += [(2 * pw + kk, a, po)", "lst += [(2 * pw + 1 + kk, a, po)"),
 'beta Dir +1': ("beta = min(1 + best, Det)", "beta = min(2 + best, Det)"),
 'tokens: drop event of w': ("return ('o', ((tok[1], 0),))", "return ('o', ((tok[1], 0), (2 - tok[1], 0)))"),
 'no extension mixing (wrong t)': ("ext = [(kk, BK.ext(a, t1[1])", "ext = [(kk, BK.ext(a, 3 - t1[1])"),
}
for name, (a, b) in muts.items():
    assert src.count(a) == 1, name
    i = list(muts).index(name)
    open('mystep_mut%d.py' % i, 'w').write(src.replace(a, b))
    code = open('validate_bfs.py').read().replace('from mystep import', 'from mystep_mut%d import' % i)
    open('validate_mut%d.py' % i, 'w').write(code)
    p = subprocess.run([sys.executable, '-B', 'validate_mut%d.py' % i, '12'], capture_output=True, text=True, timeout=1200)
    import os; os.remove('mystep_mut%d.py' % i); os.remove('validate_mut%d.py' % i)
    out = p.stdout + p.stderr
    caught = ('VIOLATION' in out) or ('AssertionError' in out) or ('OK up to' not in out)
    first = re.search(r'VIOLATION.*', out)
    print('%-32s caught=%s  %s' % (name, caught, first.group(0)[:80] if first else out.strip().splitlines()[-1][:80]), flush=True)
