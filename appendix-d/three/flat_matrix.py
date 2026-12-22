import sympy as s,csv,gzip,itertools,json,math
from collections import defaultdict
def vector(f):
 data=defaultdict(dict)
 for h,n,p,j,k,i,x,a in csv.reader(gzip.open(f,'rt')):
  if h=='polarizations':continue
  if k in ['SS','XTT']:continue
  data[k+('.'+x if not k.startswith('C') else '')][(h,int(n),int(p),int(j))]=int(a)
 return data
def pivots(D,cols,prime=10009):
 # rank lower bound with exact validation in separate step
 piv=[]; mat=[];basis=[]
 for c in cols:
  v=D[c].copy()
  for row,g in zip(piv,mat):
   y=v.get(row,0)%prime
   if not y:continue
   for k,a in g.items():v[k]=(v.get(k,0)-a*y)%prime
  if not any(t%prime for t in v.values()):continue
  h=next(k for k in v if v[k]%prime)
  v={k:t*pow(v[h],-1,prime)%prime for k,t in v.items() if t%prime}
  mat.append(v);piv.append(h);basis.append(c)
 return basis,piv
evens=['PP','WW','XYY','XYZ','XZZ','GN1','GN2','GN3']
def oddkey(s):
 return s.split('.')[0] not in evens+['GN']
def gr(k):
 from extra import degree
 if k.startswith('C'):return degree[k[1]]+degree[k[2]]+2*int(k[3])
 return 5
def sortkey(k):
 if k[0]!='C':return 1,0,k
 return 0,gr(k),k
if __name__=='__main__':
 D=vector('new-flat.csv.gz')
 print('all rows',len(set(i for u in D.values() for i in u)))
 print('odd',pivots(D,sorted([z for z in D if oddkey(z)],key=sortkey))[0])
 print('deg',[(k,max(i[1] for i in v)) for k,v in D.items() if k[0]!='C'])
 print('even',pivots(D,sorted([z for z in D if not oddkey(z)]))[0])
