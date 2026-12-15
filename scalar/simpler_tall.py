"""Elementary rational checks for the unified tall proof. No eigenvalue solver."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Run with assertions enabled")
pi0=F(157,50)
pi1=F(22,7)
sec2=F(134,125)
assert (8-sec2)**2 < 48
assert pi1**2*sec2/4 < F(8,3)
# 6 log(sec(pi/12)) < .21 <=> sec^2(pi/12) < exp(.07)
assert sec2 < 1+F(7,100)+F(7,100)**2/2
# check cubic comparisons at nu=t+6 by four exact finite differences converted to power coefficients
def cubic_coeffs(f):
    x0,x1,x2,x3=[f(n) for n in range(6,10)]
    a=(x3-3*x2+3*x1-x0)*F(1,6)
    b=(x2-2*x1+x0)*F(1,2)-3*a
    c=x1-x0-a-b
    return (x0,c,b,a)
def P(n):
    return (2*n+3)*(2*n+4)*(5*n+1)
def Q(n):
    return 2*(2*n+1)
for f in [lambda n: 8*n*n*Q(n)-P(n),
          lambda n: (F(12,5)*n+pi0)**2*Q(n)-sec2*P(n)]:
    coeff=cubic_coeffs(f)
    print("Ascending cubic coefficients",*[str(x) for x in coeff])
    assert min(coeff)>0
R=M=0
for i,a in enumerate([5,-9,4],8):
    for j,b in enumerate([5,-9,4],8):
        R+=a*b*F(i*j+144,i+j)
        M+=a*b*F(1,i+j+2)
print("At 6",R/M)
assert R/M == F(946946,3349) < F(1682,100)**2
assert F(8,45)*F(21,600) < F(7,1007)
assert F(1682,100)*F(1007,1000)<F(339,20)
assert 6+pi0*F(1,2)+3*F(16,15)*pi0>F(339,20)
assert 1-F(143,4)/F(339,20)**2 < F(15,16)**2
v=p=F(1)
for l in range(1,30):
    p*=-F(339,40)**2/(l*(l+6))
    v+=p
assert F(339,40)**2<30*36
assert v>F(19,10**6)
print('Lower partial sum J6(16.95) normalized (rounded for display)',float(v))
# cap and strip
assert F(32)*sec2*F(21,100)**2/pi0**2 < F(1,4)
assert F(9)*F(3,8)+F(5,4)*F(3,8)<4
assert F(2,15)*F(21,100)*4/3 < F(1,5)**2
assert F(1,2)-F(7,48)>F(7,20)
assert pi0**2/F(71,100)**2 >8*sec2
# fraction error
d=F(8,45)
eps=2*sec2*6*(4*d/3)**3
assert eps< F(1,5)
assert 2*d+eps/36 < F(2,5)
assert F(8,9)*d < F(1,5)
assert F(2,5)+F(1,5)+F(8,3) < F(10,3)
# kernel, zero spacing and derivative margin
assert pi0/2/(F(12,5)+F(25,24)*2/pi0)**2>F(1,6)
assert 1-F(143,144)/F(12,5)**2 < F(15,16)**2
assert F(16,15)*pi0>F(10,3)
print('All rational checks passed.')
