"""Exact, standard-library verification of both phase-constrained SEP instruments.

Rows are input flags and data bits, in site order A,B,C,D. Real Paulis
are monomial. All arrays below contain Python integers for the real and
imaginary parts, with the common square-root factors cleared per block.
"""
from itertools import product
from collections import defaultdict

bits=list(product((0,1),repeat=4))
paulis=list(product((0,1),repeat=2))
edges=((0,1),(0,3),(2,3),(2,1)) # AB, AD, CD, CB

def action(system, flag):
    # X**p Z**q at both endpoints. The last index records endpoint order.
    chosen=[None]*4
    for i,(left,right) in enumerate(edges):
        if flag[left]==i%2: chosen[left]=(*system[i],1)
        if flag[right]==i%2: chosen[right]=(*system[i],-1)
    answer=[]
    for word in bits:
        phase=sum(2*q*x for x,(p,q,s) in zip(word,chosen))%4
        perm=tuple(x^t[0] for x,t in zip(word,chosen))
        answer.append((perm,phase))
    return answer

def reject(adjacent,f,d,ab):
    # Strip 1/sqrt(2) for each |+> and the global factor of four.
    if not adjacent:
        return int(d[0]==d[2]==0)
    a,b=ab
    if d[0]!=0 or d[1]!=(0 if f[1] else a^b) or d[2]!=(b if f[2] else 0):
        return 0
    if f[3] and d[3]!=a:
        return 0
    return -1 if not f[1] and (1-a)*b else 1

def check(adjacent):
    free=(2,3) if adjacent else (1,3)
    outcomes=paulis if adjacent else [(0,0)]
    fixed=set(range(4))-set(free)
    systems = [s for s in product(paulis,repeat=4)
               if all(sum(sum(s[e]) for e,edge in enumerate(edges) if i in edge)%2==0
                      for i in fixed)]
    assert len(systems)==64
    count=0
    for f,g in product(bits,repeat=2):
        xor=[x^y for x,y in zip(f,g)]
        if len(set(xor))!=1: # product-one flag signs
            continue
        count+=1
        # Twice the exponent in the common divisor for the failure effect.
        r=(2-f[3]-g[3]) if adjacent else 4
        pos,neg=defaultdict(int),defaultdict(int)
        for system in systems:
            left=action(system,f)
            right=action(system,g)
            for j,(a,p) in enumerate(left):
                for k,(b,q) in enumerate(right):
                    h=(q-p)%4
                    sign=1 if h<2 else -1
                    index=(j,k,h%2)
                    if a==b:
                        pos[index]+=sign*(-1 if f[0]!=g[0] else 1)
                    neg[index]+=sign*16*sum(reject(adjacent,f,a,z)*reject(adjacent,g,b,z)
                                             for z in outcomes)
        for j,k,h in product(range(16),range(16),range(2)):
            idx=(j,k,h)
            if f==g:
                want=64*int(j==k and h==0)
                assert pos[idx]==want and neg[idx]==want*len(outcomes)*(2**(r//2))
            elif adjacent:
                assert r==1
                # sqrt(2) times the success block plus the failure block.
                assert 2*len(outcomes)*pos[idx]+neg[idx]==0
            else:
                assert r==4
                assert 2*len(outcomes)*4*pos[idx]+neg[idx]==0
    assert count==32
    print("Adjacent" if adjacent else "Opposite",
          "phases: 224 zero blocks and 32 exact integer checks passed.")

if __name__=="__main__":
    patterns=set()
    for dets in bits:
        patterns.add(tuple(sum(dets[e] for e,pair in enumerate(edges) if i in pair)%2
                           for i in range(4)))
    assert patterns=={f for f in bits if sum(f)%2==0}
    check(False)
    check(True)
