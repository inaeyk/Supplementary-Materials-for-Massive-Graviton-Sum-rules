def exchange(pp,Z):
 def add(a,b,k=1):return [(x+k*y)%P for x,y in zip(a,b)]
 def J(i,j):
  p,r=pp[i],pp[j];e,f=Z[i],Z[j]
  q=add(p,r);pc=[v*inv(2)%P for v in add(p,r,-1)]
  a,b,c=dot(e,r),dot(f,p),dot(e,f)
  V=[c*(a*l-b*k)%P for k,l in zip(e,f)]
  W=[(a*l-b*k)%P for k,l in zip(e,f)]
  return [[(c*c,pc,pc)],[(1,pc,V)],[(1,W,W)]],a*b*c%P,a*a*b*b%P,dot(q,q)
 def sew(j,k):
  return sum(w*z*(dot(a,c)*dot(b,d)+dot(a,d)*dot(b,c))*inv(2) for w,a,b in j for z,c,d in k)%P
 out=[0]*8
 for j,k,l in [(1,2,3),(2,1,3),(3,1,2)]:
  a,b,c,q=J(0,j);e,f,g,_=J(k,l)
  for m,(i,h) in enumerate(it.combinations_with_replacement(range(3),2)):
   out[m]+=(sew(a[i],e[h])+(i!=h)*sew(a[h],e[i]))*inv(q)**2
  out[6]+=b*f*inv(q)**2;out[7]+=c*g*inv(q)**2
 return [v%P for v in out]
"""R04: D3 contact and first mass insertion. python3 rank3.py flat-contact-basis.json.
Read the supplied contraction basis and check its SHA256 digest. Exact finite-field lower bounds, no rounding."""
import itertools as it,random,json,hashlib,sys,numpy as np
raw=open(sys.argv[1],'rb').read()
assert hashlib.sha256(raw).hexdigest()=='00b5bba4d379c3a64fc60fa60e3528d7d152a87a9becd8da695a5a1613f252f5'
data=json.loads(raw)
P=10009
assert all(P%i for i in range(2,101))
I=next(i for i in range(P) if (i*i+1)%P==0)
def inv(x):return pow(x%P,-1,P)
def dot(a,b):return (sum(x*y for x,y in zip(a,b))-2*a[0]*b[0])%P
def points(d,seed=1,n=300):
 rng=random.Random(seed)
 r=lambda:rng.randrange(P)
 for _ in range(n):
  u=r()
  while u*(1+u*u)%P==0:u=r()
  c=(1-u*u)*inv(1+u*u)%P;s=2*u*inv(1+u*u)%P
  pp=[];zs=[];ts=[]
  for x,y,sign in ((1,0,1),(-1,0,1),(c,s,-1),(-c,-s,-1)):
   p=[sign,sign*x,sign*y]+[0]*(d-3)
   a=r();v=[r() for _ in range(d-4)];h=sum(z*z for z in v)%P
   t=[0,-y*(1-h),x*(1-h),rng.choice([I,-I])*(1+h)]+[2*z for z in v]
   z=[(ti+a*pi)%P for ti,pi in zip(t,p)]
   assert not (dot(z,z) or dot(p,z) or dot(p,p))
   pp.append(p);zs.append(z);ts.append(t)
  def vec(Z):
   return ([dot(Z[i],Z[j]) for i,j in it.combinations(range(4),2)]+
      [dot(Z[i],pp[j]) for i in range(4) for j in [k for k in range(4) if k!=i][:2]]+
      [-6*dot(pp[0],pp[1])%P,-6*dot(pp[0],pp[2])%P])
  yield vec(zs),vec(ts),exchange(pp,zs),exchange(pp,ts)
def rank(M):
 A=M.copy()%P;j=0
 for col in range(A.shape[1]):
  piv=np.nonzero(A[j:,col])[0]
  if not len(piv):continue
  k=j+piv[0];A[[j,k]]=A[[k,j]]
  A[j]=A[j]*inv(int(A[j,col]))%P
  A[j+1:]=(A[j+1:]-A[j+1:,col,None]*A[j])%P
  j+=1
 return j
import numpy as np, itertools as it
def collect():
 for i in range(1,7):
  u=i
  c=(1-u*u)*inv(1+u*u)%P;s=2*u*inv(1+u*u)%P
  pp=[];tt=[]
  for x,y,sg in [(1,0,1),(-1,0,1),(c,s,-1),(-c,-s,-1)]:
   pp.append([sg,sg*x,sg*y]);tt.append([0,-y,x])
  for z in it.product((0,1,-1),repeat=4):
   Z=[[(pi+a*ti)%P for pi,ti in zip(p,t)] for p,t,a in zip(pp,tt,z)]
   v=([dot(Z[j],Z[k]) for j,k in it.combinations(range(4),2)]+
      [dot(Z[j],pp[k]) for j in range(4) for k in [k for k in range(4) if k!=j][:2]]+
      [-6*dot(pp[0],pp[1])%P,-6*dot(pp[0],pp[2])%P])
   y=exchange(pp,Z)
   yield v,(y[0]+2*y[1]+y[2]+4*y[3]+2*y[4]+y[5])%P
R=list(collect());pts=np.array([v for v,y in R]);values=[]
for ct in data['basis']:
 out=np.zeros(len(R),dtype=np.int64)
 for v,w in ct['polynomial']:
  z=np.ones_like(out)
  for i,n in enumerate(v):
   for _ in range(n):z=z*pts[:,i]%P
  out+=w*z
 values.append(out)
M=np.array(values+[[y for v,y in R]]).T.reshape(6,3,3,3,3,96)
for a in range(1,5):
 M=np.stack((M.take(0,a),M.take(1,a)-M.take(2,a)),axis=a)
M=M.reshape(-1,96)
print([rank(M[:,i:j]) for i,j in ((0,2),(2,10),(10,39),(39,95))],rank(M[:,[0,1,-1]]))
assert [rank(M[:,i:j]) for i,j in ((0,2),(2,10),(10,39),(39,95))]==[1,5,7,7] and rank(M[:,[0,1,-1]])==2
