from piv import *
def solve(odd):
 a=split(cut(data(True)),odd)
 U=split(cut(data(False)),odd)
 base=oddcontacts if odd else metric['basis']
 order=base+sorted(set(a)-set(base),key=lambda k:(grade2(k),k))
 basis=getp(a,order)[0]
 out=all_checks(U,basis)
 if out is None:raise ValueError("failed symbolic comparison")
 b,col=out
 print(b)
 entries={}
 for k,v in col.items():
  ent={}
  for key,c in zip(b,v):
   if not c:continue
   g=grade2(k)-grade2(key)
   assert g%2==0 and c.degree()<=g//2,(k,key,g,c)
   ent[key]=s.expand(R.to_sympy(c).subs(M,1/r)*r**(g//2))
  entries[k]=ent
  ans=defaultdict(lambda:0)
  for key,y in ent.items():
   v=y.subs(r,0)*2**(grade2(k)-grade2(key))
   if not v:continue
   for j,t in a[key].items():ans[j]+=v*t[(0,)]
  assert {j:y for j,y in ans.items() if y}=={j:int(y[(0,)]) for j,y in a.get(k,{}).items()},k
 with open('projection'+str(odd)+'.json','w') as f:json.dump([b,entries],f,indent=1,default=str)
 print('flat comparison exact',len(a),len(entries))
if __name__=='__main__':
 solve(True)
 solve(False)
