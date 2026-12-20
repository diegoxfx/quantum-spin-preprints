"""Rational checks of the approximate-design vertices. Run with analytic.py
and certify.py in this directory.
"""
from fractions import Fraction as F
from analytic import EDGES, SINGLES, fourth, require

words = {
    'B': '01 23 02 04 25',
    'A': '01 02 34 35',
    'E': '01 02 03 14',
    'G': '01 02 34',
    'H': '01 23 45',
    'I': '01 23',
    'L': '01',
    'O': '',
}
vertices = [
    (F(45,224), 'BA', F(11,56)),
    (F(95,336), 'AE', F(94,105)),
    (F(8,21), 'AG', F(52,63)),
    (F(99,112), 'GH', F(15,28)),
    (F(9,7), 'HI', F(13,28)),
    (F(45,14), 'LO', F(15,28)),
    (F(30,7), 'OO', F(1)),
]
lines = [(F(131,28), F(12,5)), (F(851,189), F(16,9)),
         (F(405,91), F(64,39)), (F(117,28), F(4,3)),
         (F(15,4), 1), (F(15,7), F(1,2)), (0,0)]

def moments(word):
    w = [tuple(map(int,e)) for e in word.split()]
    p = [F(1,2)]*len(w)
    C = 1 + fourth(w,p,EDGES)
    S = fourth(w,p,SINGLES)
    return len(w), C-2*S, S

def check_vertices():
    for i,(d,(a,b),p) in enumerate(vertices):
        require(0<=p<=1)
        cost,J,S = [p*x+(1-p)*y for x,y in
                    zip(moments(words[a]),moments(words[b]))]
        require(abs(J+F(2,7))<=d and abs(S-F(9,4))<=d)
        bounds = [m-n*d for m,n in lines]
        require(cost == max(bounds) == bounds[i])
        if i:
            require(cost == bounds[i-1] and vertices[i-1][0]<d)
        print(d, a+b, p, cost, J, S)

if __name__ == '__main__':
    check_vertices()
    print('PASS')
