# Degree-19 by degree-23 proposal in two compact parameters.
# Only test inputs come from floating-point operations. All proof inequalities
# use integer arithmetic; see thin_arm_orientation.md for definitions.
# Run with assertions, OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=3.
import numpy as np
from scipy.linalg import eigh, cholesky, solve_triangular, cho_factor, cho_solve
from scipy.fft import dctn,idctn,dct,idct
from numpy.polynomial.chebyshev import chebvander,chebder
from math import comb

def td(N,nt=1000):
 n=np.arange(1,nt+1)[:,None];m=np.arange(1,N+1)[None,:]
 with np.errstate(divide='ignore',invalid='ignore'):
  D=np.where(n==m,-.5,(-1)**(m+n)*2*n*m/(m*m-n*n))
  T=np.where(n==m,n*n*np.pi**2/3+.5,(-1)**(m+n)*2*m*n*((m-n)**-2.0+(m+n)**-2.0))
 return D,T
def setup(j=22,n=18,mu=5/3):
 global J,N,q,dd,D,T,NN,Seam,Ri,bt
 J=j;N=n;q=2*mu
 D,T=td(N,N);NN=np.arange(1,N+1)**2-1
 dd=-.5*q*(np.eye(J+1)+2*np.triu(np.ones((J+1,J+1)),1))
 Ri=np.eye(J+1);Ri-=np.eye(J+1,k=1);Ri[0,0]=1.
 Seam=(np.arange(N)[:,None]*(1+2*J)+np.arange(J+1))
 bt=np.array([[comb(i,j) for j in range(J+1)] for i in range(J+1)])

def Wt(x):
 i=np.arange(J+1);de=i[:,None]-i[None,:]
 B=bt*x**np.maximum(0,de)*(1-x)**i[None,:]
 W=(1-x)*(B@B.T)
 return W

def ingredients(x):
 t=q*x/(1-x)
 M=Wt(x)
 V=(np.eye(J+1)-M)/t
 r=Ri.T@dd@Ri
 L=np.kron(np.eye(N),Ri.T@dd.T@dd@Ri)+.5*t*(np.kron(D,r.T)+np.kron(D.T,r))+.25*t*t*np.kron(T,Ri.T@Ri)
 H=np.kron(np.eye(N),Ri.T@V@Ri)+np.kron(np.diag(NN/t),Ri.T@Ri)
 Z=np.kron(np.eye(N),Ri.T@M@Ri)
 return np.stack([L,H,Z])/q

def node(x,u,mat=None):
 t=q*x/(1-x)
 L,H,Z=ingredients(x) if mat is None else mat
 d=N*(1+2*J)
 A=np.zeros((d,d));M=A.copy(); ids=[]
 for i,l in enumerate(((1+u)*.5,(1-u)*.5)):
  idd=Seam+i*J*(np.arange(J+1)>0)
  ids.append(idd)
  A[np.ix_(idd.ravel(),idd.ravel())]+=L/l+H*l
  M[np.ix_(idd.ravel(),idd.ravel())]+=l*Z
 # standard inverse iteration via inverse A
 basis=np.zeros((d,4));basis[:1+2*J,:]=eigh(A[:1+2*J,:1+2*J],M[:1+2*J,:1+2*J],subset_by_index=(0,3))[1]
 Lc=cho_factor(A,check_finite=False,overwrite_a=True)
 for _ in range(12):
  z=cho_solve(Lc,M@basis,check_finite=False)
  e,V=eigh(z.T@M@basis,z.T@M@z)
  basis=z@V
 e=e[:3]
 U=np.stack([basis[i,:3] for i in ids])
 U=np.einsum("kl,anli->anki",Ri,U)
 return e,U

def props(nx,nu):
 assert nu%2==0
 ts=.5*(np.cos(np.pi*(np.arange(nx)+.5)/nx)+1)/21
 us=.5*np.cos(np.pi*(np.arange(nu)+.5)/nu)
 Z=np.empty((nx,nu,3));Y=np.empty((nx,nu,2,N,J+1,3))
 W0=None
 for i,x in enumerate(ts):
  mat=ingredients(x);old=W0
  for j in reversed(range(nu//2)):
   z,y=node(x,us[j],mat)
   if old is not None:y*=np.sign((old*y).sum(axis=(0,1,2)))
   if j==nu//2-1:W0=y
   old=y
   Y[i,j]=y;Y[i,-1-j]=y[::-1]*np.array([1,-1,1])
   Z[i,j]=Z[i,-1-j]=z
 def d2(U):
  C=dctn(U,type=2,axes=(0,1))/(nx*nu)
  C[0]*=.5;C[:,0]*=.5
  # taper radial tail
  C*=np.clip((nx-np.arange(nx))/(nx*.36),0,1).reshape((nx,)+(1,)*(C.ndim-1))
  return C
 Y[:,:,:,1:]/=ts[:,None,None,None,None,None]*21
 return d2(Z),d2(Y)
from fractions import Fraction as F
from math import isqrt
import struct,subprocess,time
S=1<<50
O=np.array
def intval(z):return z.numerator*S//z.denominator
def gTail(seam,K=2048):
 d=N if seam else 2*N
 A=[];B=[]
 for i in range(N+1,K+1):
  l=[F(2*i*j*(-1)**(i+j),j*j-i*i) for j in range(1,N+1)]
  if not seam:l=[2*x for x in l]+[F(4*i*j*(i*i+j*j)*(-1)**(i+j),(i*i-j*j)**2) for j in range(1,N+1)]
  w=F(i if seam else 1,i*i-1)
  A.append([intval(a) for a in l]);B.append([intval(w*a) for a in l])
 A=O(A,dtype=object);B=O(B,dtype=object)
 G=A.T@B
 err=abs(A).sum(axis=0)[:,None]+abs(B).sum(axis=0)[None,:]+K
 h=O([(-1)**(j+1)*2*j for j in range(1,N+1)],dtype=object)
 if not seam:h=np.concatenate((2*h,-2*h))
 E=np.eye(d,dtype=np.int64).astype(object)
 tail=(101*S**2*h[:,None]*h[None,:])//(100*(2*K**2 if seam else 3*K**3))
 loss=1+203*(5 if seam else 194)*S**2*sum(j**6 for j in range(1,N+1))//(6*K**6 if seam else 7*K**7)
 G=G+tail+loss*E
 R=np.linalg.cholesky(G.astype(float)/float(S**2)+np.eye(d)*1e-10).T
 T=np.rint(R*S).astype(np.int64)
 dif=T.T.astype(object)@T-G
 assert np.all(2*dif.diagonal()>(abs(dif)+err+1).sum(axis=1))
 return T
def matrices():
 D=[];T=[]
 p=F(314159265358979323846,10**20)
 for i in range(1,N+1):
  D.append([F(-1,2) if i==j else F(2*i*j*(-1)**(i+j),j*j-i*i) for j in range(1,N+1)])
  T.append([i*i*p*p/3+F(1,2) if i==j else F(4*i*j*(i*i+j*j)*(-1)**(i+j),(i*i-j*j)**2) for j in range(1,N+1)])
 d=O([[intval(a) for a in l] for l in D])
 t=O([[intval(a) for a in l] for l in T])
 for i in range(N):
  assert (p+F(1,10**20))**2*S*(i+1)**2/3+S//2<int(t[i,i])+1
 a,b=gTail(False),gTail(True)
 return (np.vstack([2*d+S*np.eye(N,dtype=np.int64),a[:,:N]]),np.vstack([t,a[:,N:]]),np.vstack([d,b]))
def weights():
 def root2(k):return isqrt(S**2//int(k))
 def root4(k):return isqrt(isqrt(S**4//int(k)))
 d=[];g=[];s=[];u=[]
 for n in range(1,3*N+1):
  k=n*n-1
  d.append(0 if n==1 else root2(k) if n<=N else S)
  g.append(0 if n==1 else root2(n**4-1) if n<=N else root2((N+1)**2+1))
  s.append(0 if n==1 else root4(k) if n<=N else S)
  u.append(0 if n==1 else root4(n*n*(n**4-1)) if n<=N else root4((N+1)**2*((N+1)**2+1)))
 return d,g,s[:2*N],u[:2*N]
def cheb(x,n):
 v=[F(1),x];d=[F(0),F(1)];w=[F(0),F(0)]
 for j in range(2,n):
  v.append(2*x*v[j-1]-v[j-2])
  d.append(2*x*d[j-1]+2*v[j-1]-d[j-2]);w.append(2*x*w[j-1]+4*d[j-1]-w[j-2])
 return v,d,w
def grid(n):
 return [F(round(np.cos(np.pi*(i+.5)/n)*2**40),2**40) for i in range(n)]
def xx(c):
 x=(1+c)/42;t=x*10/(3*(1-x))
 v,d,_=cheb(c,20)
 a=[intval(z) for z in v]+[intval(z*42*x*(1-x)) for z in d]+[intval(z) for z in (t,21*x,21*x*(1-x),F(63,10)*(1-x),-F(63,10)*x*(1-x))]
 # exact Laguerre weight and derivative
 j=O([[comb(i,k)*x.numerator**max(0,i-k)*(x.denominator-x.numerator)**k for k in range(J+1)] for i in range(46)],dtype=object)
 A=j@j[:J+1].T
 weights=[];der=[]
 for i in range(46):
  for k in range(J+1):
   w=F((x.denominator-x.numerator)*A[i,k],x.denominator**(i+k+1))
   weights.append(w);der.append((i+k-(i+k+1)*x)*w)
 JJ=(j*np.arange(J+1))@j[:J+1].T
 der=[der[h]-2*F((x.denominator-x.numerator)*JJ[i,k],x.denominator**(i+k+1)) for h,(i,k) in enumerate(np.ndindex(A.shape))]
 V=[(int(i==k)-weights[h])/t for h,(i,k) in enumerate(np.ndindex(A.shape))]
 Vs=[-V[h]-der[h]/t for h in range(len(V))]
 for m in [V,Vs,weights,der]:a.extend(intval(x) for x in m)
 return a
def uu(c):
 z,d,w=cheb(c,24);L=[(2+c)/4,(2-c)/4]
 return [intval(t) for t in z+[2*y for y in d]+[y/32 for y in w]+L+[1/l for l in L]+[-1/(2*L[0]**2),1/(2*L[1]**2)]+[1/(2*l**3) for l in L]]
def proposal():
 a,b=props(20,24)
 Q=np.rint(b[:,:,0]*2**44).astype(np.int64)
 # enforce equal seam; eliminate the antisymmetric trace cell
 for i in range(3):
  for j in range(24):
   if (i+j)%2:Q[:,j,:,0,i]-=Q[:,j,:,:,i].sum(axis=-1)
 a[:,1::2]=0
 E=np.rint(a*2**44).astype(np.int64)
 return 64*np.concatenate((Q.reshape(20,24,-1,3),E[:,:,None,:]),axis=2).transpose(3,2,1,0)

def checkgrid(n):
 a=grid(n)
 assert all(a[i]>a[i+1] for i in range(n-1))
 for i,y in enumerate(a):
  f,g=S,intval(y)
  for k in range(2,n+1):f,g=g,2*intval(y)*g//S-f
  assert abs(g)*10**6<S and ((-1)**i)*f*10**5>S
 return a

def scalars(U,n=560):
 # Integer trigonometric controls in two dimensions
 C=U[:,-1].transpose(0,2,1).astype(object)
 assert all(abs(c).sum()<20*S for c in C)
 nodes=checkgrid(n)
 V=[];W=[];Vd=[];Wd=[];p=[];w=[]
 for i,x in enumerate(nodes):
  y,d,_=cheb(x,24);p.append(intval(x))
  V.append([intval(v) for v in y[:20]])
  Vd.append([intval(v*(1+x)*(41-x)/42) for v in d[:20]])
  if 2*i<n:
   w.append(intval(x));W.append([intval(v) for v in y]);Wd.append([intval(2*v/x) if j%2==0 else 0 for j,v in enumerate(d)])
 L=1<<28
 def product(a,b):
  P=O(a,dtype=object);Q=O(b,dtype=object).T
  return [(P@c@Q+S**3//(2*L))//(S**3//L) for c in C]
 z=product(V,W);dz=product(Vd,W);vz=product(V,Wd)
 # all three errors < 1/L by S rounding
 ix=41*S-O(p,dtype=object)[:,None]; it=10*(S+O(p,dtype=object)[:,None])
 iw=O(w,dtype=object)[None,:]
 def chk(name,f,b):
  lo,hi=int(f.min()),int(f.max())
  assert 100*(lo-b)>2*(hi+b),(name,lo/hi)
 for i in range(3):
  chk('Elo'+str(i),100*z[i]-[159,350,500][i]*L,100)
  chk('Ehi'+str(i),[210,495,760][i]*L-100*z[i],100)
  for sign in (1,-1):chk('DE'+str(i),3*L+sign*dz[i],1)
 chk('E21',100*z[1]-201*z[0],301)
 chk('E32',1000*z[2]-1375*z[1],2375)
 # L4=6.28(1+.35*.6...+.08...); ratio threshold
 Q=3*ix;R=628*it
 chk('E43', 51*628*(100*(100*Q)**2 +35*R*(100*Q)+8*R**2)*L-61*100*100*(100*Q)**2*z[2],61*100*100*(100*126*S)**2)
 Z=[Q*(L)+it*a for a in z]
 A=[2*Q*(a+b) for a,b in zip(z,dz)]
 B=[Q*a for a in vz]
 H=126*S
 assert max(max(abs(a).max() for a in b) for b in (Z,A,B))<24*H*L
 for i in range(3):
  for sign in (1,-1):
   chk('B',65*Z[i]+sign*100*B[i],165*H)
   chk('A',11*Z[i]+sign*A[i],15*H)
 def d(a,b,c,d):return a*d-b*c
 def diff(i,j):return d(A[i],A[j],Z[i],Z[j])
 for (i,j,c) in [(0,1,435),(1,2,350),(0,2,730)]:
  for sign in (1,-1):
   chk('gapA',c*Z[i]*Z[j]+sign*100*diff(i,j),50000*H*H*L)
 det=diff(0,1)*B[2]+diff(1,2)*B[0]+diff(2,0)*B[1]
 # diff=A_i Z_j−A_j Z_i; det desired opposite sign
 chk('det',-2*S**2*det-(S**2+2*(S**2-iw**2))*Z[0]*Z[1]*Z[2],100000*S**2*H**3*L**2)

def replay():
 import tempfile,pathlib,os
 nx,nu=300,180
 setup(23,18)
 U=proposal()
 assert np.all(U[:,-1,1::2]==0)
 for i in range(3):
  B=U[i,:-1].reshape(N,J+1,24,20)
  assert np.all(B.sum(axis=1)[:,(i+1)%2::2]==0)
 scalars(U)
 print('scalar Chebyshev controls pass',flush=True)
 a,b,c=matrices()
 # off-diagonal 2D entries originally twice floor, add 1 ulp
 a[:N]+=np.where(np.eye(N,dtype=bool),0,1)
 def raw(x):return np.asarray(x,dtype=np.int64).tobytes()
 data=struct.pack('ii',nx,nu//2)+raw(a)+raw(b)+raw(c)+raw(U)
 data+=b''.join(raw(x) for x in weights())
 data+=b''.join(raw(xx(x)) for x in checkgrid(nx))
 data+=b''.join(raw(uu(x)) for x in checkgrid(nu)[:nu//2])
 print('dyadic operator and grid controls pass',flush=True)
 with tempfile.TemporaryDirectory() as directory:
  f=pathlib.Path(directory)/'arm'
  src=pathlib.Path(__file__).with_suffix('.cpp')
  subprocess.run(['g++','-std=c++17','-O3','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=signed-integer-overflow','-fopenmp',str(src),'-o',str(f)],check=True)
  z=subprocess.run([str(f)],input=data,stdout=subprocess.PIPE,check=True,env={**os.environ,'OMP_NUM_THREADS':os.environ.get('OMP_NUM_THREADS','3')})
 rr=O(list(map(int,z.stdout.split())),dtype=object).reshape(3,13)
 print(rr.astype(float)/S,flush=True)
 # outward rounded uniform bounds after norming and all radial tails
 final=O([
  [2300,14200,1780,7500,139,21000,60000,200000],
  [1850,9400,3730,10800,112,35000,182000,345000],
  [1790,7200,6470,20700,110,58000,306000,913000]],dtype=object)
 assert np.all(rr[:,:8]*150000000000 < S*(1000000*final-10))
 assert np.all(rr[:,8:]*172000000000 < S*O([4000,50000,150000,30000000,200],dtype=object))
 print('continuous modal residual controls pass')
if __name__=='__main__':
 replay()

