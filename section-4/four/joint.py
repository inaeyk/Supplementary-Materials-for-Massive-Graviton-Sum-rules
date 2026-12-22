"""principal exchange and contact matrix.
Real frames and even-contact contractions come from direct.py.
"""
from direct import *
channels=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
labels={6:"DD CC".split(),4:[],2:"EE EW EU WW WU UU AA AB BB YY SS".split(),0:[]}

@cache
def current(p,k,a,b):
    q=add(p,k); Z=sub(k,p); q2=dot(q,q)
    C=D=Y=S=HH=0
    A=B=I=U=W=(0,)*16
    for (sg,x),(tg,y) in product(a,b):
        d=dot(x,y); l=dot(x,k); t=dot(y,p); sig=sg*tg
        K=dot(star(p,k,x),y)
        C+=sig*l*t*K
        D+=sig*l*l*t*t
        N=star(q,x,y)
        F=sub(scale(t,x),scale(l,y)); R=add(scale(t,x),scale(l,y))
        Y+=sig*d*l*t; S+=sig*d*K; HH+=sig*d*d
        A=add(A,scale(-sig*d,sym(Z,N)))   # 4 A
        B=add(B,scale(sig,sym(F,N)))      # 2 B
        H=scale(-1,square(add(scale(2,F),scale(d,Z))))
        I=add(I,scale(sig,add(H,scale(d*d,sub(square(q),scale(q2,g))))))
        U=add(U,scale(-sig*d,sym(Z,F))) # 4 U
        w=add(scale(-6,square(F)),scale(-3*q2*d,sym(x,y)))
        w=add(w,scale(3*d,sym(q,R)))
        w=add(w,scale(-2*d*d,square(q)))
        w=add(w,scale(2*q2*d*d-6*d*l*t,g))
        W=add(W,scale(sig,w))
    assert tr(A)==-4*S and tr(B)==0 and tr(W)==0 and tr(U)==-4*Y and tr(I)==-2*q2*HH
    for M in (W,A,B,I,U):
        assert not any(contracted(q,M))
    return (I,W,U,A,B),D,C,Y,S

def combine(X,Y,i,j):
    norm=(8,6,4,4,2)
    def one(s,t):
        return Q(2*tensor(X[s],Y[t])-tr(X[s])*tr(Y[t]),2*norm[s]*norm[t])
    return one(i,j)+(one(j,i) if i!=j else 0)

def exchange(D,P,Z):
    cols=[0]*len(labels[D])
    if not cols: return 1,cols
    Q2=[2*dot(P[i],P[j]) for (i,j),right in channels]
    den=lcm(*Q2)*1152
    for (left,right),q2 in zip(channels,Q2):
        (L,f,c,y,s),(R,g,b,z,t)=(current(P[i],P[j],Z[i],Z[j]) for i,j in (left,right))
        if D==6:
            terms=[f*g,c*b]
        else:
            terms=[combine(L,R,i,j) for i in range(5) for j in range(i,5) if (i<3)==(j<3)]+[y*z,s*t]
        cols=add(cols,scale(den//q2,terms))
    assert all(int(x)==x for x in cols)
    return den,list(map(int,cols))

def row(D,u,v,hel,n):
    P,screens=kinematics(u,v,n)
    W=tuple(mode(k,e,f,h) for k,(e,f),h in zip(P,screens,hel))
    den,ex=exchange(D,P,W)
    C=contacts(D,P,W)
    A=list(scale(den,C))+ex
    common=gcd(*A) or 1
    return [x//common for x in A]


angles=(2,1)
tests={
    6:"LLLL VLLL PLLL VVLL VLVL VLLV WWLL WLWL WLLW PVLL PLVL XWLL VWWL VWLW PPLL PVVL PVLV PWWL PWLW PLPL PLVV PLLP XVWL VVVV VVWW VWVW VWWV PPVL PXWL PXLW PVVV PVWW PWVW PPVV PPWW PXVW PVPV PPPP PPXX",
    4:"LLLL LLLV LLLP LLVV LLWW LVLV LVVL LWLW LLPV LLWX LVVV LVWW LLPP LLXX LPLP LPVV LPWW LVPV LVVP LVWX VVVV VVWW VWVW",
    2:"PPPL PPVV PPWW PXXL PXVW PXWV PXLX PVPV PVXW PVVP PVWX PWPW PWXV PWVX",
    0:"LLLL LLLP"
}
def check(D,frame):
    H=tests[D].split()
    assert all(order(h)+D>2 for h in H)
    n=len(basis(D))
    a=[row(D,*angles,h,normals[frame]) for h in H]
    M=sp.Matrix(a)
    if __name__=='__main__':
        with open(f'matrix-{D}-{frame}.json','w') as out:
            json.dump(dict(rows=H,contacts=n,exchange=labels[D],matrix=M.tolist()),out,default=str)
    # Invert the unrestricted exchange and contact minor. The seven
    # two-derivative exchange pivots are EW, EU, WW, WU, UU, YY, SS.
    j2=[1,2,3,4,5,9,10]
    ex=j2 if D==2 else list(range(len(labels[D])))
    columns=list(range(n))+[n+j for j in ex]
    R=DomainMatrix.from_Matrix(M[:,columns])
    det=R.det()
    assert int(det)%1000000007
    print(frame,'D',D,'powers',sorted({D+order(h) for h in H}),'contact',n,
        'joint',len(H),'det mod 1000000007',int(det)%1000000007,flush=True)
    if ex:
        inv,den=R.inv_den()
        W=inv.to_Matrix()[n:,:]/sp.Integer(den)
        target=sp.zeros(len(ex),len(labels[D]))
        for i,j in enumerate(ex):target[i,j]=1
        if D==2:
            target[2,8]=1     # WW + BB
            target[3,7]=-1    # WU - AB
            target[4,6]=1     # UU + AA
        assert W*M==sp.zeros(len(ex),n).row_join(target)
        print('contact-free',labels[D],(W*M)[:,n:].tolist(),flush=True)
        changed=M.copy()
        i=next(i for i in range(len(H)) if W[0,i])
        changed[i,0]+=1
        assert W*changed!=W*M
        if D==2:
            # Wrong sign for the square of an epsilon vertex creates a
            # spurious simultaneous solution in these rows.
            wrong=M.copy()
            wrong[:,n+8]=-wrong[:,n+8]
            for matrix,expected in [(M,2),(wrong,0)]:
                assert (W*matrix[:,n+3]+W*matrix[:,n+8])[2]==expected
        return [[str(x) for x in r] for r in W.tolist()]

if __name__=='__main__':
    import json,sys
    data={f'{D}-{frame}':check(D,frame) for D in (6,4,2,0) for frame in normals}
    if '--weights' in sys.argv:
        with open('row-weights.json','w') as out:json.dump(data,out,indent=1)
        print('W matrices written to row-weights.json')
