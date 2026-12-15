"""Second pass over the block implementation. Run with python -B audit.py."""
import sys
sys.dont_write_bytecode=True
import blocks as v
from collections import Counter
from pathlib import Path
if not __debug__: raise RuntimeError("Remove -O")
seen=Counter()
def check(m, name):
    assert m==m.transpose()
    coeffs=(-m).charpoly().coeffs()
    assert all(c>=0 for c in coeffs),name
    rank=m.nrows()-next(i for i,c in enumerate(coeffs) if c)
    assert v_psd(m,name)==rank
    seen[name[0]]+=1
    return rank
v_psd=v.psd
v.psd=check
pairs,g,blocks,target=v.load(Path(sys.argv[1]) if len(sys.argv)>1 else Path(v.__file__).with_name('d3.json'))
for l in range(81):
    n=0
    for w in v.weights(l):
        ps=v.tops(l,w)
        n+=len(ps)*v.dim(w)
        if ps:
            assert v.Mat([[v.inner(a,b) for b in ps] for a in ps]).rank()==len(ps)
        for a in ps:
            t=Counter()
            for (x,y,o),c in a.items():
                assert sum(x)==sum(y)==l and v.pweight((x,y,o))==w
                for i in range(3):
                    if x[i]*y[i]:
                        t[v.sub(x,v.e(i)),v.sub(y,v.e(i)),o]+=x[i]*y[i]*c
            assert not any(t.values())
    assert n==9*(l+1)**3
Q=v.first(pairs,g,blocks,target)
v.second(pairs,Q)
assert seen==Counter(plus=139,minus=139,transpose=145)
print('PASS charpoly and Schur',seen)
