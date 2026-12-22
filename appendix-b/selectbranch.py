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
   out[m]+=(sew(a[i],e[h])+(i!=h)*sew(a[h],e[i]))*inv(q)
  out[6]+=b*f*inv(q);out[7]+=c*g*inv(q)
 return [v%P for v in out]
"""R04: leading homogeneous contact test. python3 selectbranch.py flat-contact-basis.json.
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
def test(d):
 rows=list(points(d));pts=np.array([r[:2] for r in rows],dtype=np.int64);X=np.array([r[2:] for r in rows],dtype=np.int64)
 values=[]
 for ct in data['basis']:
  out=np.zeros(pts.shape[:2],dtype=np.int64)
  for v,w in ct['polynomial']:
   z=np.ones_like(out)
   for i,n in enumerate(v):
    for _ in range(n):z=z*pts[:,:,i]%P
   out+=w*z
  values.append(out[:,0]-out[:,1] if ct['derivative_degree']==2 else out[:,0])
 M=np.array(values).T
 for degree,U,N in [(2,M[:,2:10],(X[:,0,:7]-X[:,1,:7])%P),(6,M[:,39:],X[:,0,7:])]:
  print("order",degree,rank(U),rank(np.column_stack((U,N))))
  assert rank(np.column_stack((U,N)))-rank(U)==(6 if degree==2 else 1)
  if degree==2:
   import sympy as s
   from sympy.polys.matrices import DomainMatrix as DM
   A=np.column_stack((U,N))
   ker=DM.from_Matrix(s.Matrix(A.tolist())).convert_to(s.GF(P)).nullspace().to_Matrix()
   for v in ker.tolist():
    if any(v[-7:]):print([int(i)*inv(int(next(z for z in v[-7:] if z)))%P for i in v[-7:]])
 return [rank(M[:,i:j]) for i,j in ((0,2),(2,10),(10,39),(39,95))]
for d in range(4,14):
 ranks=test(d);print(d,ranks,sum(ranks))

 assert ranks==[2,7 if d==4 else 8,{4:23,5:28}.get(d,29),{4:37,5:54,6:55}.get(d,56)]
