"""Standalone rational checks for the single supporting line proof.
Finite scalar arithmetic only. No spectrum approximations or floating point."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("assertions required")

def add(X,Y):return X[0]+Y[0], X[1]+Y[1]
def mul(X,Y):
    v=[i*j for i in X for j in Y]
    return min(v),max(v)
def div(X,Y):
    assert Y[0]*Y[1]>0
    return mul(X,(1/Y[1],1/Y[0]))
def point(t):return (Q(t),Q(t))

def basis(x,r,p):
    # normalized solutions of y''=p x y (r=0,1).
    assert 0 < x <= 5
    term=x**r
    f=term
    d=r*term/x
    for n in range(r+3,r+61,3):
        term*=p*x**3/(n*(n-1))
        f+=term
        d+=n*term/x
    # for n>=60, next term / current in value and derivative <=125/60^2 < 1/2
    err=abs(term); de=n*err/x
    return (f-err,f+err),(d-de,d+de)

F,Fp=basis(Q(5),0,1)
G,Gp=basis(Q(5),1,1)
sigma=(div(Fp,Gp)[0],div(F,G)[1])
assert Q(729,1000)<sigma[0]<sigma[1]<Q(7291,10000)
assert 5*Q(73,100)**3<2

def data(x):
    U,Up=basis(x,0,-1)
    V,Vp=basis(x,1,-1)
    return add(U,mul(sigma,V)), add(Up,mul(sigma,Vp))

def sign(X):
    assert X[0]*X[1]>0
    return 1 if X[0]>0 else -1

def g(x):
    f,fp=data(x)
    H=div(fp,f)
    D=add(point(x),mul(H,H))
    val=div(mul(point(-1),H),D)
    gp=add(div(add(point(x),mul(point(-1),mul(H,H))),D),div(H,mul(D,D)))
    return H,val,gp

def inside(X,u,v):
    assert Q(u) < X[0] <= X[1] < Q(v)
    return [str(Q(u)),str(Q(v))]

for a,expected in [('1',(1,1)),('1.1',(1,-1)),('2',(1,-1)),
                   ('2.4',(-1,-1)),('3.2',(-1,-1)),('3.8',(-1,1))]:
    assert tuple(map(sign,data(Q(a))))==expected
    print(a,expected)

x=Q('2.93')
H,G,D=g(x)
print('H(2.93)',inside(H,'1.10','1.11'))
print('g(2.93)',inside(G,'-.27','-.26'))
print("g'(2.93)",inside(D,'.47','.48'))
print('H(3.2)',inside(g(Q('3.2'))[0],'.15','.16'))
print('g(3.8)',inside(g(Q('3.8'))[1],'.23','.24'))
assert Q('-.26')-Q('.47')*(x-Q('.25')) < -Q(25,18)
assert Q('-.26')-Q('.47')*(x-Q('1.1')) < -1
assert Q('-.26')+Q('.48')*(Q('3.8')-x) < Q('.23')
assert Q('3.2')**3>Q('5.72')**2 and x**3>Q('5.01')**2
S=Q(2,3)*Q('10.73')
assert S>7 and (1+Q(22,7)/(S-Q(1,3)))**2 < (Q('3.8')/x)**3
print('PASS')

