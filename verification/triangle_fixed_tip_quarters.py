# Interior sector proof. All accepted signs use exact integer bounds.
# Floating point generates only proposed dyadic trial columns and congruences.
import math, functools, numpy as np
from fractions import Fraction as F
from math import comb
S=2**130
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
 if min(a.shape[0],b.shape[1],k)<20:return a@b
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

def axis(n,radial):
 # Integer tensor coefficients. Include denominator-clearing factors in
 # unnormalized functions; they disappear upon L2 normalization.
 top=n+7 if radial else n+6
 m=top+9
 D=math.lcm(*range(1,2*m+5))
 I=np.array([[D//(i+j+1) if radial else (0 if (i+j)%2 else 2*D//(i+j+1)) for j in range(m)]for i in range(m)],dtype=object)
 def der(A):
  return np.concatenate([A[:,1:]*np.arange(1,m,dtype=object),np.zeros((len(A),1),dtype=object)],axis=1)
 def sh(A,j=1):
  assert not np.any(A[:,-j:])
  return np.roll(A,j,axis=1)
 def y(A):return A-sh(A,2)
 def make(deg,t,u,c=0):
  P=np.zeros((deg+1+c,m),dtype=object)
  for i in range(len(P)):P[i,:i+1]=bj(i,t,u,radial)
  for _ in range(c):
   a=P@np.array([(-1)**j for j in range(m)],dtype=object)
   assert a.all()
   Z=P[1:]*a[:-1,None]-P[:-1]*a[1:,None]
   for l in range(1,m):Z[:,l]-=Z[:,l-1]
   assert not np.any(Z[:,-1])
   P=np.array([r//math.gcd(*r) for r in Z],dtype=object)
  return P
 R=make(top,0,0)
 if radial:
  G=make(top-1,1,1,1)
  T=4*sh(make(n,3,5,3),2)
  P=-y(np.roll(der(T),-1,axis=1))//2
  Q=-y(der(P))//2
  weights=[(R,R),(2*sh(y(G)),G),(2*sh(y(y(T))),y(T))]
 else:
  G=make(top+1,1,1)
  X=make(n,5,5)
  T=3*y(y(X))
  P=-8*sh(X)+2*y(der(X))
  Q=der(P)
  weights=[(2*R,R),(3*y(G),G),(3*y(T),T)]
 norm=[]
 for a,b in weights:
  M=a@I@b.T
  assert np.array_equal(M,np.diag(M.diagonal())) and (M.diagonal()>0).all()
  norm.append(M.diagonal())
 def z(A,src,dst):
  h=A@I@weights[dst][1].T
  # normalized entry h / sqrt(a b)
  M=np.array([[math.isqrt((u*S)**2//(a*b))*(1 if u>=0 else -1)for u,b in zip(row,norm[dst])] for row,a in zip(h,norm[src])],dtype=object)
  return Ball(M,1)
 def moments(dst):
  W=lambda A:z(A,2,dst)
  if radial:
   return W(2*sh(y(y(T)))),W(2*sh(T)),W(2*sh(P)),W(2*Q)
  def V(A):return 3*sh(A)-sh(A,3)
  return W(3*y(T)),W(2*Q),W(V(V(Q))).fac(1,2),W(3*V(y(P))-3*y(T)),W(3*y(P)),W(V(Q))
 if radial:return z(2*sh(G),1,0),z(y(der(G)),1,0),moments(0),moments(2)
 return z(2*der(G),1,0),z(3*y(G),1,0)[:-3,:],z(3*sh(der(G))-sh(der(G),3),1,0)[:-3,:],moments(0),moments(2)
def build(na,nr,total):
 X,C,D,as0,as1=axis(na,False)
 Y,E,rs0,rs1=axis(nr,True)
 a,b=np.meshgrid(np.arange(na+1),np.arange(nr+1),indexing='ij')
 use=(a+b<=total).ravel();par=a.ravel()[use]%2
 p,q=na+6,nr+7
 l,j=np.meshgrid(np.arange(p+1),np.arange(q+1),indexing='ij')
 mask=((j!=0)|(l<=p-2)).ravel();bp=l.ravel()[mask]%2
 def matrices(angular,radial,bulk):
  A,B,H,C,D,F0=angular
  Z,Q,R,T=radial
  def K(x,y):return kron(x,y)[use,:][:,mask if bulk else use]
  M=K(A,Z)
  xx=-K(B,Q)
  yy=(-K(H,Q)+K(C,R)-K(A,T))
  xy=(K(D,R)-K(F0,Q))
  return M,xx,yy,xy.fac(2)
 M,H,V,U=matrices(as1,rs1,False)
 assert ab(M.v-np.eye(len(par),dtype=object)*S)<=M.e
 for Z in [H,V,U]:assert ab(Z.v-Z.v.T)<=2*Z.e
 M,Hm,Vm,Um=matrices(as0,rs0,True)
 print("matrices",len(par),len(bp),flush=True)
 L0=kron(X.tr()@X,Y.tr()@Y).fac(1,4)
 B=kron(C.tr()@D,E.tr()@Y)
 L=L0+(kron(C.tr()@C,E.tr()@E)+kron(D.tr()@D,Y.tr()@Y)+B+B.tr()).fac(1,1750)
 L=L[mask,:][:,mask]
 W=np.zeros_like(L.v)
 for bit in [0,1]:
  idx=np.where(bp==bit)[0]
  A=L[idx,:][:,idx]
  R=np.linalg.inv(np.linalg.cholesky(real(A)))
  G=R.T@R
  Z=np.rint((G+G.T)*2**60)
  Q=Ball(np.frompyfunc(int,1,1)(Z)*(S//2**61))
  assert np.array_equal(Q.v,Q.v.T)
  Y=A@Q
  err=ab(Y.v-np.eye(len(idx),dtype=object)*S)+Y.e
  print('flux inverse',bit,float(err/S*len(idx)),flush=True)
  assert 100*err*len(idx)<S
  W[np.ix_(idx,idx)]=Q.v
 return par,bp,H,V,U,M,Hm,Vm,Um,Ball(W).fac(100,99)

par,bp,H,V,U,Emb,Hm,Vm,Um,Wf=build(34,39,54)
n=len(par)
from scipy.linalg import cho_solve,cho_factor
from scipy.sparse.linalg import eigsh,LinearOperator
def eig(A):
 C=cho_factor(A)
 e,Z=eigsh(LinearOperator(A.shape,lambda u:cho_solve(C,u),dtype=float),v0=np.sin(np.arange(len(A))+.123),k=3,which='LA',tol=1e-14)
 return 1/e[::-1],Z[:,::-1]
def nodes(n):return np.polynomial.chebyshev.chebpts1(n+1)
def pv(n):return np.polynomial.polynomial.polyvander(nodes(n),n)
def get(par,Hn,Vn,Un,J,K):
 n=len(par)
 _,center=eig(Hn+.060**2*Vn)
 def sample(d,w):
  k=d**3;t=np.sqrt(w)
  A=(1+k**4*w)*Hn+k*k*(1+w)*Vn+k*t*(1+k*k)*Un
  vals,Z=eig(A)
  rows=[]
  for i,a in enumerate(vals[:3]):
   l=Z[:,i]*np.sign(center[:,i]@Z[:,i])
   p=l*(par==False);q=l*(par!=False)/t
   rows.extend([*p,*q,a])
  return rows
 rs=(.384+.051*nodes(J));vs=.8*(1+nodes(K))
 B=np.array([[sample(r,v)for v in vs]for r in rs])
 return np.einsum('ijk,mi,nj->mnk',B,np.linalg.inv(pv(J)),np.linalg.inv(pv(K)),optimize=True)
J,L=11,12
def cols():
 data=get(par,real(H),real(V),real(U),J,L)
 for j in range(3):
  vals=data[:,:,j*(2*n+1):(j+1)*(2*n+1)]
  def roundit(x):
   c=np.array([int(round(float(y)*2**58))*(S//2**58) for y in x.flat],dtype=object)
   return Ball(c.reshape(x.shape))
  p=roundit(vals[:,:,:n]);q=roundit(vals[:,:,n:2*n]);a=roundit(vals[:,:,2*n:2*n+1])
  p.v[:,:,par!=False]=0;q.v[:,:,par==False]=0
  yield p,q,a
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
 return mul(t,Ball(a.v[1:]*np.arange(1,m,dtype=object)[:,None,None],a.e*(m-1)).fac(1000,153))
def dw(a):
 m,l,_=bsize(a)
 return Ball(a.v[:,1:]*np.arange(1,l,dtype=object)[None,:,None],a.e*(l-1)).fac(5,4)
def const(c,d=1):return Ball([[[c*S//d]]],1)

t=Ball([[[384*S//1000]],[[51*S//1000]]],1)
w=Ball([[[4*S//5],[4*S//5]]],1)
def cube(a):return mul(a,mul(a,a))
k=cube(t)
k2=mul(k,k)
xx=add(const(1),mul(w,mul(k2,k2)))
yy=mul(k2,add(const(1),w))
cross=mul(k,add(const(1),k2))
@functools.lru_cache(None)
def bern(n,m):
 return Ball([[sum((-1)**(k-i)*comb(j,i)*comb(n-j,k-i)for i in range(k+1))*S//comb(n,k)for k in range(m+1)]for j in range(n+1)],1)

def controls(X):
 m,l,d=bsize(X)
 r=max(l-1,36)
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
  return Ball(np.diff(t.v,axis=k),2*t.e).fac((bsize(t)[k]-1)*(145 if k==0 else 5),102 if k==0 else 8)
 def weighted(v):
  m,n,d=bsize(v)
  q=np.arange(n,dtype=object)[None,:,None]
  x=Ball(v.v*(n-q),v.e*n).fac(1,n)
  y=Ball(v.v*(1+q),v.e*n).fac(3,5*n)
  z=np.zeros((m,n+1,d),dtype=object)
  z[:,:-1,:]=x.v;z[:,1:,:]+=y.v
  return Ball(z,x.e+y.e)
 return [bd(a,b)]+[bd(dd(a,k),dd(b,k))for k in range(2)]+[bd(weighted(a),weighted(b))]
def residual(p,q,a,h,v,u,e,bit):
 idx=(bp if e is not None else par)==bit
 def map(x,M,j):return apply(x[:,:,par==j],M[par==j,:][:,idx])
 t=map(p,e,bit) if e is not None else p[:,:,idx]
 G=map(q,u,not bit)
 return add(mul(xx,map(p,h,bit)),mul(yy,map(p,v,bit)),-mul(a,t)),mul(cross,G)
def pair(p,q,a,h,v,u,e,bit,full=False):
 P,A=residual(p,q,a,h,v,u,e,bit)
 Q,B=residual(q,p,a,h,v,u,e,not bit)
 return add(P,mul(w,A)),add(Q,B)

def show(name,m,i):
 b={'p':(1.05,2.9,.37),'q':(.45,1,.19),'P':(.00046,.0028,.00072,.00025),'Q':(.00037,.0024,.00051,.0002)}[name]
 for z,v in zip(m,b if i==2 else b[:3]):assert z<F(str(v))**2,(name,float(z),v)
 print(name,[round(math.sqrt(x),10)for x in m],flush=True)
arr=[]
for i,(p,q,a) in enumerate(cols()):
 bit=False
 R,T=pair(p,q,a,H,V,U,None,bit)
 P,Q=pair(p,q,a,Hm,Vm,Um,Emb,bit)
 g=add(dot(p[:,:,par==bit],R),mul(w,dot(q[:,:,par!=bit],T)))
 norm0=add(dot(p,p),mul(w,dot(q,q)),-const(1))
 arr.append(a)
 show('p',estimate(p,None),i);show('q',estimate(q,None),i)
 for name,D,j in [('P',P,bit),('Q',Q,not bit)]:show(name,estimate(D,Wf[bp==j,:][:,bp==j]),i)
 print('mass etc',i,[round(sup(controls(k))/S,10) for k in [g,dx(g),dw(g),norm0,dx(a),dw(a)]],flush=True)


 for k0,v0 in zip([g,dx(g),dw(g),norm0,dx(a),dw(a)],[.000002,.00002,.00002,.000015,[1.7,3.4,5.1][i],.27]):
  assert F(sup(controls(k0)),S)<F(str(v0))
 d=controls(a)
 assert F(d.v.min()-d.e,S)>F([331,408,482][i],100)
 assert F(d.v.max()+d.e,S)<F([432,600,767][i],100)
 print('levels',i,(d.v.min()-d.e)/S,(d.v.max()+d.e)/S,flush=True)
low=cube(add(const(1),mul(t,t).fac(238,100),k2.fac(16,100),mul(k,w).fac(1,4))).fac(986,400)
pos(add(mul(add(const(45),-w.fac(115,10)),add(low,-arr[2])),-low))
pos(add(arr[2],-arr[1].fac(1169,1000),-const(3,100)))
pos(add(arr[1],-arr[0].fac(121,100),-const(3,100)))
d=const(0)
for i,a in enumerate(arr):
 b,c=arr[i-2],arr[i-1]
 d=add(d,mul(a,add(mul(dx(b),dw(c)),-mul(dx(c),dw(b)))))
den=mul(arr[0],mul(arr[1],arr[2]))
pos(add(-d,-den.fac(43,1000000)))
def row(a,b,der):return add(mul(der(a),b),-mul(a,der(b)))
for i,a in enumerate(arr):
 b=arr[i-1]
 for sign in [1,-1]:
  pos(add(a.fac(68,100),dx(a).fac(sign)))
  pos(add(a.fac(54,1000),dw(a).fac(sign)))
  pos(add(mul(a,b).fac([35,21,16][i],100),row(a,b,dx).fac(sign)))
  pos(add(mul(a,b).fac([18,9,11][i],1000),row(a,b,dw).fac(sign)))
 if i:pos(add(row(a,b,dx),-mul(a,b).fac(75,1000)))
 pos(dw(a))
a,b,c=arr
for sign in (127,-127):
 pos(add(mul(k,row(b,a,dx)),row(b,a,dw).fac(sign,100),-mul(a,b).fac(1,1000)))
def val(a):
 i,j,d=bsize(a)
 M=Ball([[(S*(-389)**l)//510**l for l in range(i)]],1)
 N=Ball([[(S*461**l)//500**l for l in range(j)]],1)
 return N@(a[:,:,0].tr()@M.tr())
endpoint=val(add(a.fac(12485,10000),-b))
print('endpoint margin',(endpoint.v[0,0]-endpoint.e)/S,flush=True)
assert 1000*(endpoint.v[0,0]-endpoint.e)>S
print('PASS')
