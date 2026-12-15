"""Rational signs for the three-interval tall overlap, with elementary constants."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Run with assertions enabled")
for n,x,sgn in [(6,'14.4',1),(4,'14.3',1),(8,'12.3',-1),(5,'15.69',1),(10,'14.48',-1),(6,'16.95',1),(12,'16.7',-1)]:
    t=F(x); w=s=F(1)
    for l in range(1,34):
        w*=-t*t/(4*l*(l+n))
        s+=w
    assert t*t/4<34*(n+34)
    lo=s;hi=s-w
    assert lo<=hi and sgn*lo>0 and sgn*hi>0
    print('J',n,x,'normalized',float(lo),float(hi))
    if sgn>0: assert n+7*F('3.14')/2>t
assert F('.866')**2<F(3,4)
assert (4*F('.9238')**2-2)**2<2
assert F('14.3')*F('.866')>F('12.3')
assert F('15.69')*F('.9238')>F('14.48')
assert F('16.95')*(1-F('.052')/5)>F('16.7')
def P(y):return F((2*y+3)*(2*y+4)*(5*y+1),2*(2*y+1))
assert P(3)<15*9
assert P(5)<9*25
# sec^2(pi/10)<1.11 and 5 L(5)<.26
# cos(pi/10)^2=(5+sqrt(5))/8
assert F('2.236')**2<5
assert 8/(5+F('2.236'))<1+F('.104')+F('.104')**2/2<F('1.11')
assert 4*9*F('1.11')*F('.26')**2/F('3.14')**2 < F(1,3)
print('PASS')
