# Interior sector proof. All accepted signs use exact integer bounds.
# Floating point generates only proposed dyadic trial columns and congruences.
import math, functools, numpy as np
from fractions import Fraction as F
from math import comb
S=2**117
def up(a,b=S):return (a+b-1)//b
def ab(v):return max(abs(int(v.min())),abs(int(v.max())))
class Ball:
 # All entries of the real matrix are enclosed by (v +/- e)/S.
 def __init__(self,v,e=0):
  self.v=np.asarray(v,dtype=object);self.e=int(e);self.m=ab(self.v)
 def __getitem__(self,s):return Ball(self.v[s],self.e)
 def tr(self):return Ball(self.v.swapaxes(-1,-2),self.e)
 def __neg__(self):return Ball(-self.v,self.e)
 def __add__(self,b):return Ball(self.v+b.v,self.e+b.e)
 def __sub__(self,b):return self+(-b)
 def mul(self,b,k=1):return up(k*(self.m*b.e+self.e*(b.m+b.e)))+1
 def __mul__(self,b):return Ball((self.v*b.v)//S,self.mul(b))
 def __matmul__(self,b):return Ball((idot(self.v,b.v))//S,self.mul(b,self.v.shape[-1]))
 def fac(self,k,l=1):return Ball(self.v*k//l,up(self.e*abs(k),l)+(l!=1))
assert __debug__
# Exact products in signed 26-bit limbs. Every inner sum fits signed int64.
def idot(a,b):
 k=a.shape[-1]
 assert k*2**52 < 2**63
 if min(a.shape[0],b.shape[1],k)<17:return a@b
 def limbs(x):
  ans=[]
  while ab(x)>=2**26:
   ans.append(np.ascontiguousarray(x%(2**26),np.int64));x=x//(2**26)
  ans.append(np.ascontiguousarray(x,np.int64))
  return ans
 X=limbs(a);Y=[v.T for v in limbs(b.T)]
 ans=np.zeros((a.shape[0],b.shape[1]),dtype=object)
 for i,u in enumerate(X):
  for j,v in enumerate(Y):
   ans+=(u@v).astype(object)*(2**(26*(i+j)))
 return ans
def real(A):return (A.v/S).astype(float)
def bj(k,a,b,mapped):
 out=[0]*(k+1)
 for j in range(k+1):
  for r in range(k-j+1):
   v=comb(k+a,j)*comb(k+b,k-j)*comb(k-j,r)*(-1)**(k-j-r)
   if mapped:out[r+j]+=v
   else:
    for l in range(j+1):out[r+l]+=v*comb(j,l)
 return out

def kron(a,b):
 m,l=a.v.shape;n,k=b.v.shape
 c=a[:,None,:,None]*b[None,:,None,:]
 return Ball(c.v.reshape(m*n,l*k),c.e)


def hloop(A,B):
 return Ball(np.hstack([A.v,B.v]),max(A.e,B.e))
def build_axis(n,rad):
 top=n+7 if rad else n+4
 m=top+8
 D=math.lcm(*range(1,2*m+3))
 I=np.array([[D//(i+j+1) for j in range(m)] for i in range(m)],dtype=object)
 def der(A):
  return np.concatenate([A[:,1:]*np.arange(1,m,dtype=object),np.zeros((len(A),1),dtype=object)],axis=1)
 def sh(A,j=1):
  assert not np.any(A[:,-j:])
  return np.roll(A,j,axis=1)
 def y(A):return A-sh(A,2)
 def d(A):return 2*(A-sh(A))
 def v(A):return 2*sh(A)-sh(A,2)
 def make(deg,t,u,c=0):
  P=np.zeros((deg+1+c,m),dtype=object)
  for i in range(len(P)):P[i,:i+1]=bj(i,t,u,True)
  for _ in range(c):
   a=P@np.array([(-1)**j for j in range(m)],dtype=object)
   assert a.all()
   Z=P[1:]*a[:-1,None]-P[:-1]*a[1:,None]
   for l in range(1,m):Z[:,l]-=Z[:,l-1]
   assert not np.any(Z[:,-1])
   P=np.array([r//math.gcd(*r) for r in Z],dtype=object)
  return P
 R=make(top,0,0)
 if rad:
  G=make(top-1,1,1,1)
  T=sh(make(n,3,5,3),2)
  M=2*sh(y(y(y(T))))@I
  w=M[:,0];diag=(M@T.T).diagonal()
  Dd=math.lcm(*diag)
  U=np.zeros(m,dtype=object);U[0]=Dd
  U-=((Dd//diag)*w)@T
  T=4*np.vstack([T,U//math.gcd(*U)])
  P=-y(np.roll(der(T),-1,axis=1))//2
  Q=-y(der(P))//2
  weights=[(R,R),(2*sh(y(G)),G),(2*sh(y(y(T))),y(T))]
 else:
  G=make(top+1,1,0)
  A=make(n,5,2)
  T=sh(d(d(A)))
  P=2*(A-3*sh(A)+sh(der(A))-sh(der(A),2))
  Q=der(P)
  weights=[(R,R),(d(G),G),(d(T),T)]
 norm=[]
 for a,b in weights:
  M=a@I@b.T
  assert np.array_equal(M,np.diag(M.diagonal())) and (M.diagonal()>0).all()
  norm.append(M.diagonal())
 def z(A,src,dst):
  h=A@I@weights[dst][1].T
  def sc(u,a,b):return math.isqrt((u*S)**2//(a*b))*(1 if u>=0 else -1)
  return Ball(np.array([[sc(u,a,b) for u,b in zip(row,norm[dst])]for row,a in zip(h,norm[src])],dtype=object),1)
 def trace(A,i):
  return Ball(np.array([[math.isqrt((u*S)**2*D//a)*(1 if u>=0 else -1)]for u,a in zip(A[:,0],norm[i])],dtype=object),1)
 def moments(dst):
  W=lambda A:z(A,2,dst)
  if rad:
   return W(2*sh(y(y(T)))),W(2*sh(T)),W(2*sh(P)),W(2*Q)
  return W(d(T)),W(Q),W(v(v(Q))),W(2*v(d(P))-d(T))
 if rad:
  return z(2*sh(G),1,0),z(y(der(G)),1,0),trace(G,1),moments(0),moments(2),trace(T,2),trace(P,2)
 bd=lambda A:z(A,2,0)[:,:-1]
 return z(der(G),1,0),z(d(G),1,0)[:-2,:],z(v(der(G)),1,0)[:-2,:],z(G,1,0)[:-2,:-1],moments(0),moments(2),bd(T-v(P)),bd(T),z(d(T-v(P)),2,2),z(d(T),2,2)
def build(na,nr,total):
 X,C,D,Fg,as0,as1,Gt,Ht,Gc,Hc=build_axis(na,False)
 Y,E,Fz,rs0,rs1,Rb,Rh=build_axis(nr,True)
 i,j=np.meshgrid(np.arange(na+1),np.r_[np.arange(1,nr+2),0],indexing='ij')
 use=(i+j<=total).ravel();keep=j.ravel()[use]!=0
 p,q=na+4,nr+7
 l,h=np.meshgrid(np.arange(p+1),np.arange(q+1),indexing='ij')
 mask=((h!=0)|(l<p)).ravel()
 def matrices(angular,radial,bulk):
  A,B,H,C=angular
  Z,Q,R,T=radial
  def K(x,y):return kron(x,y)[use,:][:,mask if bulk else use]
  M=K(A,Z);xx=-K(H,Q)+K(C,R)-K(A,T);yy=-K(B,Q)
  if bulk:
   seam=(kron(Gt,Rb)+kron(Ht,Rh))[use,:]
   z=Ball(seam.v*0)
   return hloop(M,z),hloop(xx,seam),hloop(yy,z)
  return M,xx+K(Gc,Rb@Rb.tr())+K(Hc,Rh@Rb.tr()),yy
 M,Xp,Yp=matrices(as1,rs1,False)
 assert ab(M.v-np.eye(len(keep),dtype=object)*S)<=M.e
 for R in [Xp,Yp]:assert ab(R.v-R.v.T)<=2*R.e
 Mt,Xm,Ym=matrices(as0,rs0,True)
 print('ready',len(keep),sum(mask),flush=True)
 V=kron(C.tr()@D,E.tr()@Y)
 L=kron(X.tr()@X,Y.tr()@Y)+(kron(C.tr()@C,E.tr()@E)+kron(D.tr()@D,Y.tr()@Y)+V+V.tr()).fac(1,150)
 M=(kron(C.tr()@Fg,E.tr()@Fz)+kron(D.tr()@Fg,Y.tr()@Fz)).fac(1,150)
 H=kron(Fg.tr()@Fg,Fz.tr()@Fz).fac(1,150)
 L=hloop(hloop(L[mask,:][:,mask],M[mask,:]).tr(),hloop(M[mask,:].tr(),H).tr()).tr()
 print('flux',L.v.shape,flush=True)
 R=np.linalg.inv(np.linalg.cholesky(real(L)))
 G=R.T@R
 Z=np.rint((G+G.T)*2**63)
 Q=Ball(np.frompyfunc(int,1,1)(Z)*(S//2**64))
 assert np.array_equal(Q.v,Q.v.T)
 Y=L@Q
 err=ab(Y.v-np.eye(len(R),dtype=object)*S)+Y.e
 print('flux inverse',float(err/S*len(R)),flush=True)
 assert 100*err*len(R)<S
 W=Q.fac(100,99)
 Ws=real(Q)
 T=-np.linalg.solve(Ws[-p:,-p:],Ws[-p:,:-p])
 U=Ball(np.frompyfunc(int,1,1)(np.rint(T*2**56))*(S//2**56))
 B=W[:-p,-p:]@U
 Wd=W[:-p,:-p]+B+B.tr()+U.tr()@(W[-p:,-p:]@U)
 return Xp,Yp,Mt,Xm,Ym,W,Wd,keep,p
from math import comb
from scipy.sparse.linalg import eigsh,LinearOperator
def eig(A):
 C=cho_factor(A)
 e,Z=eigsh(LinearOperator(A.shape,lambda u:cho_solve(C,u),dtype=float),v0=np.sin(np.arange(len(A))+.123),k=3,which='LA',tol=1e-14)
 return 1/e[::-1],Z[:,::-1]
def nodes(n):return np.polynomial.chebyshev.chebpts1(n+1)
def pv(n):return np.polynomial.polynomial.polyvander(nodes(n),n)


from scipy.linalg import cho_solve,cho_factor

X,Y,Mt,Xm,Ym,W,Wd,keep,seam=build(17,28,36)
def cols(X,Y,D,du=10,dv=11):
 n=len(X);Q=X[:,D]
 def rz(u,t):
  P=u**3*(1+t*t/4)
  K=np.block([[X,t*Q],[t*Q.T,(1+t*t)*Q[D]]])
  A=P*K;A[:n,:n]+=Y;A[n:,n:]+=Y[D][:,D]
  return eig(A)
 _,Z=rz(.365,1.91)
 def samp(u,t):
  a,V=rz(u,t)
  out=[]
  for k in range(3):
   v0=V[:,k].copy()*np.sign(V[:,k]@Z[:,k])
   p=v0[:n];q=np.zeros_like(p);q[D]=v0[n:]
   out.append([*p,*q,a[k]])
  return out
 B=np.array([[samp(.365+.085*x,1.91+.76*y)for y in nodes(dv)]for x in nodes(du)])
 sample=np.einsum('ijkq,mi,nj->kmnq',B,np.linalg.inv(pv(du)),np.linalg.inv(pv(dv)),optimize=True)
 for val in sample:
  def rd(x):return Ball(np.frompyfunc(int,1,1)(np.rint(x*2**60))*(S//2**60))
  assert not val[:,:,n:2*n][:,:,~D].any()
  yield rd(val[:,:,:n]),rd(val[:,:,n:2*n]),rd(val[:,:,2*n:2*n+1])
def bsize(x):return x.v.shape
def apply(t,M):
 m,l,d=bsize(t)
 z=Ball(t.v.reshape(-1,d),t.e)@M
 return Ball(z.v.reshape(m,l,-1),z.e)
def add(*L):
 a,b=[max(bsize(x)[j] for x in L) for j in [0,1]]
 v=np.zeros((a,b,bsize(L[0])[2]),dtype=object)
 for x in L:v[:len(x.v),:bsize(x)[1]]+=x.v
 return Ball(v,sum(x.e for x in L))
def mul(a,b):
 m,l,d=bsize(a);n,k,Q=bsize(b)
 assert d==1
 u=np.zeros((m+n-1,l+k-1,Q),dtype=object)
 for i,j in np.ndindex(m,l):
  if a.v[i,j,0]:u[i:i+n,j:j+k]+=a.v[i,j,0]*b.v
 return Ball(u//S,a.mul(b,min(m,n)*min(l,k)))
def dot(a,b):
 m,l,d=bsize(a);n,k,Q=bsize(b)
 v=Ball(a.v.reshape(-1,d),a.e)@Ball(b.v.reshape(-1,Q).T,b.e)
 w=v.v.reshape(m,l,n,k)
 u=np.zeros((m+n-1,l+k-1,1),dtype=object)
 for i,j in np.ndindex(m,l):u[i:i+n,j:j+k,0]+=w[i,j]
 return Ball(u,v.e*min(m,n)*min(l,k))
def dx(a):
 m,l,_=bsize(a)
 return mul(u,Ball(a.v[1:]*np.arange(1,m,dtype=object)[:,None,None],a.e*(m-1)).fac(200,51))
def dw(a):
 m,l,_=bsize(a)
 return Ball(a.v[:,1:]*np.arange(1,l,dtype=object)[None,:,None],a.e*(l-1)).fac(25,19)
def const(c,d=1):return Ball([[[c*S//d]]],1)


u=Ball([[[365*S//1000]],[[85*S//1000]]],1)
v=Ball([[[191*S//100],[76*S//100]]],1)
def cube(a):return mul(a,mul(a,a))
P=mul(cube(u),add(const(1),mul(v,v).fac(1,4)))
@functools.lru_cache(None)
def bern(n,m):
 return Ball([[sum((-1)**(k-i)*comb(j,i)*comb(n-j,k-i)for i in range(k+1))*S//comb(n,k)for k in range(m+1)]for j in range(n+1)],1)

def controls(X):
 m,l,d=bsize(X)
 r=max(l-1,30)
 q=bern(m-1,m-1)@Ball(X.v.reshape(m,-1),X.e)
 t=bern(r,l-1)@Ball(q.v.reshape(m,l,d).swapaxes(0,1).reshape(l,-1),q.e)
 return Ball(t.v.reshape(r+1,m,d).swapaxes(0,1),t.e)
def sup(x):return x.m+x.e
def pos(x):
 q=controls(x)
 assert min(q.v.flat)>q.e,(min(q.v.flat)-q.e)/S
# Derivative controls via adjacent differences. Row tests by convexity.
def estimate(X,M):
 m,l,d=bsize(X)
 a=controls(X);b=apply(a,M) if M is not None else a
 def bd(u,v):
  p=u*v
  n=(p.v.sum(axis=-1)).max()+d*p.e
  return F(n,S)
 def dd(t,k):
  return Ball(np.diff(t.v,axis=k),2*t.e).fac((bsize(t)[k]-1)*(15 if k==0 else 25),17 if k==0 else 38)
 return [bd(a,b)]+[bd(dd(a,k),dd(b,k))for k in range(2)]
def forms(p,q,a,H,V,T=None):
 def g(p):
  return mul(P,apply(p,H)),add(apply(p,V),-mul(a,apply(p,T) if T is not None else p))
 E,B=g(p);F,C=g(q)
 return add(B,E,mul(v,F)),add(C,F,mul(v,mul(v,F)),mul(v,E))
def show(name,u):
 bounds=(1.01,1.5,.75) if name in ('p','q') else (.00035,.0025,.00035)
 for z,v in zip(u,bounds):assert z<F(str(v))**2
 
 print(name,[round(math.sqrt(x),10)for x in u],flush=True)
arr=[]
for i,(p,q,a) in enumerate(cols(real(X),real(Y),keep)):
 B,C=forms(p,q,a,X,Y)
 G,H=forms(p,q,a,Xm,Ym,Mt)
 g=add(dot(p,B),dot(q,C))
 n=add(dot(p,p),dot(q,q),-const(1))
 arr.append(a)
 show('p',estimate(p,None));show('q',estimate(q,None))
 show('G',estimate(G,W));show('H',estimate(H[:,:,:-seam],Wd))
 print('mass etc',i,[round(sup(controls(k))/S,10) for k in [g,dx(g),dw(g),n,dx(a),dw(a)]],flush=True)
 for t,m in zip([g,dx(g),dw(g),n,dx(a),dw(a)],[.000001,.00001,.00001,.00001,9,.5]):assert F(sup(controls(t)),S)<F(str(m))
 d=controls(a)
 assert F(d.v.min()-d.e,S)>F([123,156,187][i],10)
 assert F(d.v.max()+d.e,S)<F([151,211,273][i],10)
 print('levels',i,(d.v.min()-d.e)/S,(d.v.max()+d.e)/S,flush=True)
low=cube(add(const(1),u.fac(95,100))).fac(986,100)
pos(add(low.fac(20),-arr[2].fac(21)))
pos(add(arr[2],-arr[1],-const(29,10)))
pos(add(arr[1],-arr[0],-const(31,10)))
d=const(0)
for i,a in enumerate(arr):
 b,c=arr[i-2],arr[i-1]
 d=add(d,mul(a,add(mul(dx(b),dw(c)),-mul(dx(c),dw(b)))))
den=mul(arr[0],mul(arr[1],arr[2]))
pos(add(d,-den.fac(5,100000)))
def row(a,b,der):return add(mul(der(a),b),-mul(a,der(b)))
for i,a in enumerate(arr):
 b=arr[i-1]
 for sign in [1,-1]:
  pos(add(a.fac(33,100),dx(a).fac(sign)))
  pos(add(a.fac(30,1000),dw(a).fac(sign)))
  pos(add(mul(a,b).fac(19,100),row(a,b,dx).fac(sign)))
  pos(add(mul(a,b).fac(40,1000),row(a,b,dw).fac(sign)))
 if i:pos(add(row(a,b,dx),-mul(a,b).fac(4,100)))
d=controls(add(arr[0].fac(127,100),-arr[1]))
print('low-height R', (d.v[0].min()-d.e)/S,flush=True)
assert 100*(d.v[0].min()-d.e)>S
print('PASS')
