import sympy as S
from itertools import permutations
p,k,r,w,u,v=[S.eye(6)[:,i] for i in range(6)]
s=-p-k-r
a,b,c,d,e,f,g,h,i,j,l,m=S.symbols("a b c d e f g h i j l m")
G=S.Matrix([[0,a,b,c,d,e],[a,0,-a-b,0,f,g],[b,-a-b,0,h,0,-e-g],[c,0,h,i,j,l],[d,f,0,j,0,m],[e,g,-e-g,l,m,0]])
def dot(x,y): return (x.T*G*y)[0].expand()
def out(x,y):return x*y.T*G
def comm(X,Y):return X*Y-Y*X
def tr(X,Y):return (X*Y).trace().expand()
gauge=[(p,p),(k,w)]
screen=[(r,out(u,u)),(s,out(v,v))]
def coef():
 E2=K=N=B=0
 for (P,X),(F,Y) in permutations(gauge):
  for (R,U),(S,V) in permutations(screen):
   A=(out(P,X)-out(X,P))/2
   Bp=out(P,X)+out(X,P)
   C=(out(F,Y)-out(Y,F))/2
   Bf=out(F,Y)+out(Y,F)
   E=dot(X,R)*U+comm(A,U)
   J=dot(Y,S)*V+comm(C,V)
   E2-=tr(E,J)
   K+=tr(comm(Bp,U),comm(Bf,V))/4
   q=P+R
   CE=E*q
   CJ=-J*q
   N+=-8*(dot(CE,CJ)-dot(CE,q)*dot(CJ,q)/dot(q,q))/dot(q,q)
   B+=tr(U,V)*dot(X,R)*dot(Y,S)+2*dot(S,U*X)*dot(R,V*Y)-2*dot(X,R+S)*dot(Y,U*V*(R+S))+4*dot(X,S)*dot(S,U*V*Y)-2*dot(S,U*S)*dot(X,V*Y)
 return [S0.expand() for S0 in (E2,K,N,B)]
if __name__=='__main__':
 E,K,N,B=coef()
 assert S.cancel(E+K+N+B)==0
 print('result',S.factor(E+K+N+B))
 print('K',K)
 print('N',N)
