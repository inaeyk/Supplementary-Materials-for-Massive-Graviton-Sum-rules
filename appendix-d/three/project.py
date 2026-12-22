"""Reconstruct a polynomial column basis, solve for every input column and verify all rows."""
from flat_matrix import *
import re
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import QQ
M=s.Symbol('M')
r=s.Symbol('r')
R=QQ.poly_ring(M)
K=669692775628800
metric=json.load(open('dimensionless.json'))
def data(flat=False):
 tag='flat' if flat else 'matrix'
 cols=defaultdict(lambda:defaultdict(dict))
 for rec in ['','new-']:
  for h,n,k,l,name,m,x,val in csv.reader(gzip.open(rec+tag+'.csv.gz','rt')):
   if h=='polarizations': continue
   if rec:
    if name in ['SS','XTT']:continue
    if not name.startswith('C'):name+='.'+x
   else:
    if name not in metric['basis']:
     if name+'.'+x not in metric['basis']: continue
     name+='.'+x
   row=(h,int(n),int(k),int(l))
   val=int(val)*(1 if rec else K)
   assert int(m) not in cols[name][row]
   cols[name][row][int(m)]=val
   if not rec:assert int(m)>=0
 return {nm:{k:R.ring.from_dict({(m,):QQ(v) for m,v in vv.items()}) for k,vv in w.items()} for nm,w in cols.items()}
def grade2(key):
 from extra import degree
 if key in metric['basis']:
  if '.' not in key: return 2*(int(key[-1])+key.count('L')+int(key[1] in 'ABCD'))
  a,i=key.split('.')
  return 2*((3-a.count('T') if a[0]=='X' else {'RR':1,'V':1,'SS':-1,'SR':0}[a])-int(i))
 if key[0]=='C':return gr(key)
 a,i=key.split('.')
 val=0
 if a[0]=='X':val=degree[a[1]]+degree[a[2]]+2
 elif a[0]=='G':val=0 if a[1]=='N' else 1
 elif a[0]=='W':val=degree[a[0]]+degree[a[1]]-2
 else:val=degree[a[0]]+degree[a[1]]-2
 return val-2*int(i)
def group(c):return c in metric['basis'] or not oddkey(c)
def all_checks(cols,base,check=True):
 sample={name:{k:int(e.get((0,),0)) for k,e in u.items()} for name,u in cols.items()}
 from piv import getp
 basis,piv=getp(cols,base)
 print('base at M=0',len(basis),basis,flush=True)
 # keep all constraints symbolic for arbitrary masses
 mat=DomainMatrix.from_list([[cols[name].get(k,R.zero) for name in basis] for k in piv],R)
 d=mat.det()
 print('det degree',d.degree(),flush=True)
 assert d and d.degree()==0
 target=DomainMatrix.from_list([[cols[name].get(k,R.zero) for name in cols] for k in piv],R)
 def at(A,n):
  return DomainMatrix.from_list([[a.get((n,),QQ.zero) for a in row] for row in A.to_list()],QQ).to_sparse()
 h=at(mat,0).inv()
 last=max(grade2(c) for c in cols)-min(grade2(c) for c in basis)
 assert last%2==0
 mats=[at(mat,n) for n in range(last//2+1)]
 res=[]
 for i in range(last//2+1):
  p=at(target,i)
  for j in range(1,i+1):p=p-mats[j]*res[-j]
  res.append(h*p)
 out=[e.to_list() for e in res]
 solution={}
 for l,key in enumerate(cols):
  v=[R.ring.from_dict({(n,):e[j][l] for n,e in enumerate(out) if e[j][l]}) for j in range(len(basis))]
  if check:
   ans=defaultdict(lambda:R.zero)
   for a,nm in zip(v,basis):
    if a:
     for row,y in cols[nm].items():ans[row]+=a*y
   diff={row:w-cols[key].get(row,R.zero) for row,w in ans.items() if w!=cols[key].get(row,R.zero)}
   diff.update({row:w for row,w in cols[key].items() if row not in ans})
   if diff:
    print('FAIL',key,len(diff),len(cols[key]),sorted(diff.items(),key=lambda t:-t[0][1])[:1],flush=True)
    return
  solution[key]=v
 print('checked',len(cols),'columns with',len({k for u in cols.values() for k in u}),'rows')
 return basis,solution
def little(d):
 return max([int(a.get((0,),0)) for a in d.values()]+[0])
def modchk(cols,base=None):
 for t in [0,1,2]:
  sample={name:{k:sum(int(x)*t**m for (m,),x in e.items()) for k,e in u.items()} for name,u in cols.items()}
  if not base:base=[]
  print(t,pivots(sample,base+sorted(set(cols)-set(base)))[0],flush=True)
if __name__=='__main__':
 for flat in (True,False):
  a=data(flat);new={k:d for k,d in a.items() if k not in metric['basis']}
  print('flat',flat,'types',len(a))
  E={k:v for k,v in a.items() if group(k)}
  O={k:v for k,v in a.items() if not group(k)}
  modchk(E,metric['basis'])
  modchk(O,'CPS0 CZT0 CFT0 CGT0 CHT0 CJU0 CFA0 CFB0 CFC0 CFD0 CGA0 CGD0 CJU1'.split())
