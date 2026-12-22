from project import *
oddcontacts='CPS0 CZT0 CFT0 CGT0 CHT0 CJU0 CFA0 CFB0 CFC0 CFD0 CGA0 CGD0 CJU1'.split()
def cut(a):
 for j in ['GN','GE']:
  out={}
  for n in (1,2,3):
   for k,y in a.pop(j+str(n)+'.0').items():
    out[k]=out.get(k,R.zero)+y
  a[j+'.0']={k:v.exquo(R(3)) for k,v in out.items() if v}
 return a
def split(a,odd):
 return {k:v for k,v in a.items() if group(k)!=odd}
def row_order(k):
 h,n,j,z=k
 return (-n-h.count('1'),-n,h,abs(z),z,j)
def small(cols,flat=False):
 return {name:dict(sorted(((k,int(e.get((0,),0))) for k,e in u.items() if e.get((0,),0)),key=lambda t:row_order(t[0]))) for name,u in cols.items()}
def getp(cols,order):
 S=small(cols)
 basis,p=pivots(S,order)
 rows=sorted({k for v in S.values() for k in v},key=row_order)
 d=dict((k,dict((j,S[j].get(k,0)) for j in basis)) for k in rows)
 rp=pivots(d,rows)[0]
 return basis,rp
def checkd(cols,basis,p):
 A=DomainMatrix.from_list([[cols[name].get(k,R.zero) for name in basis] for k in p],R)
 print('degree',A.det().degree())
if __name__=='__main__':
 for flat in (True,False):
  cols=cut(data(flat))
  for odd in [True,False] if not flat else [True]:
   C=split(cols,odd)
   base=oddcontacts if odd else metric['basis']
   order=base+sorted(set(C)-set(base),key=lambda k:(grade2(k),k))
   b,p=getp(C,order)
   print(flat,odd,len(b),b[len(base):],flush=True)
   print('grade2 basis',list(map(grade2,b)),'pivots',[n+h.count('1')-8 for h,n,l,z in p])
   if not flat:checkd(C,b,p)
