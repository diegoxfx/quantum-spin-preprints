"""Exact rounding of the three rows of the table and input to the label game."""
from domain import predict, RAD, S, Fr, check

def main():
    check()
    p = predict()[2].p
    for z,digits in [(-1,2512431222),(0,2517073655),(1,2518989865)]:
        K = sum(q*z**i for i,q in enumerate(p))
        lo, hi = Fr(S, 2*(K+RAD)), Fr(S, 2*(K-RAD))
        assert (2*digits-1) < 2*10**10*lo < 2*10**10*hi < (2*digits+1)
        if z==1: assert Fr('.25189898651525')<lo<hi<Fr('.25189898651527')
        if z==-1: assert Fr('.25124312220973')<lo<hi<Fr('.25124312220976')
        print("mu =",Fr(7+z,2), "probability rounded to ten places: 0."+str(digits))
    print("Table bounds verified.")

if __name__=='__main__':main()
