"""Rational constants in the stability estimate."""
from fractions import Fraction as Q
b,l,t,e,a,d,H=map(Q,('.7394','1.2555','.021','.09','.0106','.117','.088725'))
j=b-Q(1,2)
k=t*(1+e)
K=130
B=b*b+H
C0=(1-b)**2
D=b*b-2*b+Q(1,2)-l+k*(2*a+d+(C0-a)**2/d)
L=B-D
p=1-2*B/L
assert 7*15-Q('45.8')>15+k*(2*a+d+225/d)
assert (7-1+2*t)*(b+2)**2<Q('45.8')
assert 7*Q(25,8)+k*(2*a+d)+Q(1,2)+l-D<K/5
assert 2*j>Q('.69')**2 and 1-3*t-t*b/Q('.69')-3*k/d > Q('.32')
assert Q('.32')*2*j/4>Q('.038')
for x in (0,1):
    for y in (Q('-.5'),Q('.5')):
        assert (-2*j*x+4*j*y)**2/(2*j)+4*(y+j*x)**2<=3
assert Q(13,8)**2+4<Q('2.6')**2
assert Q('2.5')**2+16<25
diff=2*a+2*d+2*Q('.55')*Q('1.92')/d
diff+=2*(Q('1.92')*Q('1.5')+Q('.55')*Q('4.4'))/d
assert diff<110
assert (Q('2.6')+5*t+110*k)/2 < Q('2.7')
assert b*b<Q('.55') and 2*b<Q('1.5')
# weights, also for a unit-product discard
assert Q('1.5')+2*b*Q('.6')/Q('1.8')<2
assert 2*b+l+2+k/d*(4*b*Q('.55')+20)+2*Q('2.7')**2/(4*Q('.038'))<K
# geometry
assert 2*b+2<4
assert 2*Q('1.77')*Q('2.83')+2*Q(25,8)+2*d*Q('1.6')<17
assert Q('2.83')**2+Q('1.77')*Q('5.66')+4*Q('1.77')*Q('2.83')+3*Q(25,8)<Q('47.5')
assert Q('47.5')+2*d*Q('1.6')<48
curv=Q('47.5')+8+4*l+183*t+k*(4*(a+d)+(2*Q(25,8)*48+17**2)/d*Q(25,16))
print("geometric cost",float(curv*160/343))
assert curv*160/343 < K
assert L/(8*K)>Q(1,450)
print('p',p,float(p),'slope',L/(8*K),float(L/(8*K)))
