"""Direct rational check of the c=1/2 filters in the computational basis.

All maps are positive and diagonal. The code stores their squared entries.
It checks the full diagonal POVM, physical probabilities, squared fidelity
and the mean over 16 local Pauli settings. Python 3.10+, standard library.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod, isqrt


bits = list(product((0,1),repeat=4))
strings = ["0000","0101","1010","1111","0011","0110","1001","1100"]
psi = dict(zip([tuple(map(int,w)) for w in strings],[1,3,3,1,-1,-1,-1,-1]))
assert sum(a*a for a in psi.values()) == 24
target = [x for x in bits if x[0]==x[2] and x[1]==x[3]]


def operator(kind,m):
    # Positive sign favours bit 0. Entries are probabilities on 0,1.
    plus = {"sign":(Q(3,4),Q(1,4)), "direct":(Q(1),Q(1,3)),
            "reverse":(Q(1),Q(1,9))}[kind]
    return plus if m==1 else plus[::-1]


def branches(mode):
    # Keep both stage-two outcomes even on failure.
    k = {"parallel":0, "four":1, "five":3}[mode]
    for signs in product((-1,1),repeat=k):
        maj = 1 if sum(signs)>=0 else -1
        first = [operator("sign",s) for s in signs]+[(Q(1),Q(1))]*(4-k)
        second = [(j,"reverse") for j,s in enumerate(signs) if s!=maj]
        second += [(j,"direct") for j in range(k,4)]
        assert k+len(second)<=dict(parallel=4,four=4,five=5)[mode]
        for yes in product((False,True),repeat=len(second)):
            E = first[:]
            for (j,kind),good in zip(second,yes):
                p = operator(kind,maj)
                E[j] = tuple(a*(b if good else 1-b) for a,b in zip(E[j],p))
            yield all(yes), {x:prod(E[i][x[i]] for i in range(4)) for x in bits}


def signed_pauli_mean(amp):
    # Sample from I I, X X, -Y Y, Z Z independently on AC and BD.
    total = 0
    for a,b in product("IXYZ",repeat=2):
        for x,v in amp.items():
            y = list(x)
            coeff = 1
            for op,i,j in ((a,0,2),(b,1,3)):
                if op in "YZ":
                    coeff *= (-1)**(x[i]+x[j])
                if op in "XY":
                    y[i] ^= 1
                    y[j] ^= 1
            total += v*coeff*amp.get(tuple(y),0)
    return Q(total,16*sum(v*v for v in amp.values()))


def check(mode,answer):
    completeness = dict.fromkeys(bits,Q(0))
    rate = total = Q(0)
    n = accepted = 0
    for yes,weights in branches(mode):
        n += 1
        for x in bits:
            completeness[x] += weights[x]
        prob = sum(v*v*weights[x] for x,v in psi.items())/24
        total += prob
        if not yes:
            continue
        rate += prob
        accepted += 1
        # Rescale amplitudes by a common factor so each is an integer.
        mn = min(weights[x] for x in psi)
        assert mn>0
        amp = {}
        for x,v in psi.items():
            d = weights[x]/mn
            z = isqrt(d.numerator)
            assert z*z==d
            amp[x] = v*z
        assert sorted(amp.values())==[-3,-3,-3,-3,1,9,9,9]
        fidelity = Q(sum(amp[x] for x in target)**2,4*sum(v*v for v in amp.values()))
        assert fidelity==signed_pauli_mean(amp)==Q(7,10)
    assert total==1 and all(t==1 for t in completeness.values())
    assert rate==answer
    print(mode,n,"histories,",accepted,"successful, probability",rate,"squared fidelity",fidelity)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check("parallel",Q(35,243))
    check("four",Q(35,162))
    check("five",Q(35,144))
