"""Exact small checks for the standalone two-speed fourth-tone lemma.

No external modules, floating-point assertions, or data files.
All acceptance checks are rational. Decimal printing is diagnostic only.
"""
from fractions import Fraction as F
from math import isqrt, prod
import json
assert __debug__
def q(x): return F(str(x))
def sqrt_upper(x, digits=32):
    scale=10**digits
    r=F(isqrt(x.numerator*scale**2//x.denominator)+1,scale)
    assert r*r>x
    return r
def cbrt_upper(x, digits=32):
    scale=10**digits
    low,high=0,scale*max(1,(x.numerator+x.denominator-1)//x.denominator)
    while high-low>1:
        m=(low+high)//2
        if m**3*x.denominator<=x.numerator*scale**3: low=m
        else: high=m
    r=F(high,scale)
    assert r**3>=x
    return r
pi_low,pi_high=q('3.14159'),q('3.14160')
def atan_interval(x,terms):
    s=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(terms))
    next_term=(-1)**terms*x**(2*terms+1)/F(2*terms+1)
    return min(s,s+next_term),max(s,s+next_term)
# Machin's identity pi=16 atan(1/5)-4 atan(1/239).
lo5,hi5=atan_interval(F(1,5),10)
lo239,hi239=atan_interval(F(1,239),3)
assert pi_low<16*lo5-4*hi239
assert 16*hi5-4*lo239<pi_high

# U=F-A G is positive and decreasing on the positive axis, so A>F'(3)/G'(3).
# F_n=3^(3n)/prod (3j)(3j-1); G_n=3^(3n+1)/prod (3j)(3j+1).
def Ft(n): return F(3**(3*n),prod((3*j)*(3*j-1) for j in range(1,n+1)))
def Gt(n): return F(3**(3*n+1),prod((3*j)*(3*j+1) for j in range(1,n+1)))
fd=sum(F(n)*Ft(n) for n in range(1,9))
gd=sum(F(3*n+1,3)*Gt(n) for n in range(9))
gtail=2*F(28,3)*Gt(9)
assert F(27,28*30)<F(1,2) # following derivative-term ratio
assert fd>q('18.621389')
assert gd+gtail<q('25.589390')
assert fd/(gd+gtail)>q('.727')

# Optional Airy appendix: the upper slope and the remaining phase constants.
fv=sum(Ft(n) for n in range(9)); gv=sum(Gt(n) for n in range(9))
assert (fv+2*Ft(9))/gv<q('.731')
def airy_enclosure(A,z,n=99):
    c=[F(1),A,F(0)]
    for j in range(3,n+4): c.append(-c[j-3]/(j*(j-1)))
    value=sum(c[j]*z**j for j in range(n+1))
    derivative=sum(j*c[j]*z**(j-1) for j in range(1,n+1))
    vt=2*sum(abs(c[j]*z**j) for j in range(n+1,n+4))
    dt=2*sum(abs(j*c[j]*z**(j-1)) for j in range(n+1,n+4))
    assert z**3/(n*(n+2))<F(1,2)
    return value,derivative,vt,dt
for A in [q('.727'),q('.731')]:
    value,derivative,vt,dt=airy_enclosure(A,q('1.08'))
    assert derivative+dt<-q('.095')
    value,derivative,vt,dt=airy_enclosure(A,q('2.34'))
    assert value+vt<-q('.002')
    value,derivative,vt,dt=airy_enclosure(A,q('6.78'))
    assert -q('.019')<value-vt<value+vt<-q('.016')
    assert vt<q('1e-20')
assert F(4,9)*q('1.08')**3<q('.749')**2
assert F(4,9)*q('2.34')**3<(pi_low-q('.75'))**2
assert pi_low/2-q('.749')-(q('.749')-q('.57'))/(6*q('.57'))>q('.75')
assert F(4,9)*q('1.015')**3>q('.68')**2
assert 1+2*q('.727')-F(8,6)-F(16,12)*q('.731')>0
assert pi_low*pi_low/q('6.78')>q('1.20')**2
assert 2+4*q('1.20')>q('6.78')

# Lower bound on B'(1.015), where B(z)=U(-z). Alternating-series tails
# have the favorable sign after the displayed negative terms.
z=q('1.015')
H=-z**2/2+z**5/30-z**8/1440
J=1-z**3/3+z**6/72-z**9/4536
assert J>0
assert H+q('.727')*J>q('.004')
assert z**3/F(6)<1
assert z**3/F(12)<1
# The first maximum of Theta(p)-p is below .89.
assert F(4,9)*z**3>(pi_high/2-q('.89'))**2

# Transverse moving-sine derivative and the high-mode margin.
C=pi_high*pi_high/3+F(1,4)
assert C<q('3.54')
high_floor=4*pi_low*pi_low-q('3.54')/q('.39')
assert high_floor>q('30.40')
h=q('.165'); D=q('.39')*h*h
Etau=cbrt_upper((q('15.12')*2*h/pi_low)**2)
target=pi_high*pi_high*(1+Etau/3)**3
assert target<q('30.33')

# Moderate short arm: phase sum <4pi.
La=sqrt_upper(q('.901')**2+D)
Lb=sqrt_upper(q('.099')**2+D)
assert La+Lb<q('1.050')
assert Lb/q('.099')<q('1.444')
r=1/q('1.444')
assert (1-r)/(1+r)<q('.183')-q('.183')**3/6
moderate_sum=q('10.08')*q('1.050')+q('1.78')+q('.183')
assert moderate_sum<4*pi_low

# Vanishing short arm: phi_b<pi and the lifted transmission angle is small.
assert 10*Lb<q('1.44')
assert q('1.44')+q('.89')<pi_low
assert pi_low/2-q('.89')>q('.68')
assert q('.76')<pi_low/4 # tan(.76)<1
for x in [q('.68'),q('1.44')]:
    assert (x-q('.68'))/q('.76')<=q('.8')*x
assert sqrt_upper(1+D/q('.901')**2)<q('1.007')
assert q('.8')*q('1.007')<1
assert D/(2*q('.901'))<q('.006')
small_sum=q('10.06')+q('.89')+pi_high/2
assert small_sum<4*pi_low

# Stated weaker decimal forms and the complete welded parameter rectangle.
assert pi_low*pi_low>q('9.86')
assert (q('15')/pi_high)**2>(3*q('.945'))**3
assert (q('15.12')/pi_high)**2>(3*q('.95'))**3
assert q('.45')**3/4<q('.165')**2
assert q('2.67')**2/(4+q('2.67')**2)<(1-2*q('.099'))**2

print(json.dumps({
    'status':'PASS',
    'scope':'standalone scalar constants; analytic proof is in the companion note',
    'initial_slope_lower':float(fd/(gd+gtail)),
    'Bprime_1_015_lower':float(H+q('.727')*J),
    'high_mode_floor_lower':float(high_floor),
    'target_upper':float(target),
    'moderate_phase_sum_upper':float(moderate_sum),
    'short_arm_phase_sum_upper':float(small_sum),
    'four_pi_lower':float(4*pi_low),
},indent=2))
