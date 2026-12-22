"""Replay from this directory with python -B optimum.py (SymPy and mpmath)."""
import sys
import sympy as sp
import mpmath as mp


def master(d, t, x):
    """Original P,Q, with t=-(d-2)r. x,t are both SymPy or both mpmath."""
    D = d - 2
    r = -t / D
    P = (4*(d-1)**2*(x-1)*(x+t) - (d*x-4)**2)/(64*(d-1)*D)
    Q = (2*(d-1)*r-x)*P + (3*x-4)*(x+t)*(D*x-2*(d-3))/(32*D)
    return P, Q


def data(d, t, h):
    D, A = d-2, 3*d-4
    W0 = 4*(3*(d-1)**2*t + 16*D)/(9*D)
    W1 = 4*(3*(d-1)**2*t + 3*d**2-4*d+5)/(3*D)
    W2 = 3*d-2
    M = 4*h + 2*(d-4)*(d-1)*t/D
    C = 16*(3*(d-4)*(d-1)*t + 3*d**2-14*d+7)/(9*D)
    return D, A, W0, W1, W2, M, C


def algebra():
    d, t, x, z, k = sp.symbols('d t x z k')
    h = sp.Rational(4, 3)
    D, A, W0, W1, W2, M, C = data(d, t, h)
    P, Q = master(d, t, x)
    H = sp.cancel(64*(d-1)*x*(Q+(z+2*(d-1)*t/D)*P)-k*(x+t)*(3*x-4))
    y = x-h
    W = W0 + W1*y + W2*y**2
    S = 2 - (M + (z-h)*W2)/(2*A)
    zc = 4*(d-1)*(d-3)*t/((d-1)**2*t+4)
    T = 64*(d-1)*x*P/(x+t)
    alpha = 16/D+16*(3*d+2)/sp.Integer(9)
    f = h+y*(C-M*y-A*y**2)/W
    deriv = C*W0-2*M*W0*y-(C*W2+M*W1+3*A*W0)*y**2-2*A*W1*y**3-A*W2*y**4
    checks = [
        W-64*(d-1)*P,
        T+alpha*(1-3*x/4)-W2*y**2-64/sp.Integer(9)-t*(d*x-4)**2/(D*(x+t)),
        H - x*((z-h)*W+y*(A*y**2+M*y-C)) + k*(x+t)*(3*x-4),
        sp.Poly(H,x).nth(3)+2*A*S,
        H.subs(x, -t)-t*(t+z)*(d*t+4)**2/D,
        H.subs(x, h)-h*(z-h)*W0,
        H.subs(x, 0)-4*k*t,
        sp.diff(H, x).subs({k: 0, x: 0})-4*((d-1)**2*t+4)*(zc-z)/D,
        H.subs({k: 0, z: zc})/x**2 - (A*x**2-8*(2*d-3)*x+16*D
            +zc*((3*d-2)*x-4*(D**2+1)/D)+2*t*(d-4)*(d-1)*x/D),
        sp.diff(f, x)*W**2 - deriv,
        H.subs({d: 4, k: 0, z: h})-8*x*(x-1)**2*(x-h),
        (t+h)*(t+sp.Rational(1, 3))**2-t*(t+1)**2-sp.Rational(4, 27),
    ]
    for j, expr in enumerate(checks):
        assert sp.cancel(expr) == 0, j
    print(len(checks), 'exact identities passed')


mp.mp.dps = 80
h = mp.mpf(4)/3
one = mp.mpf(1)
tol = mp.mpf('1e-55')
maxima = {k: mp.mpf(0) for k in ('R1','R2','R3','certificate','gap','root')}


def test(key, value):
    maxima[key] = max(maxima[key], abs(value))
    assert abs(value) < tol, (key, value)


def zero(fun, lo):
    """Strictly decreasing, positive at lo, eventually negative."""
    assert fun(lo) > 0
    hi = lo+1
    while fun(hi) > 0:
        hi = lo+2*(hi-lo)
    for _ in range(265):
        mid = (lo+hi)/2
        if fun(mid) > 0:
            lo = mid
        else:
            hi = mid
    out = (lo+hi)/2
    test('root', fun(out))
    return out


def solve(d, t):
    D, A, W0, W1, W2, M, C = data(d, t, h)
    def S(z):
        return 2-(M+(z-h)*W2)/(2*A)
    if d == 4:
        L = h
    else:
        y = zero(lambda y: C*W0-2*M*W0*y-(C*W2+M*W1+3*A*W0)*y**2
                 -2*A*W1*y**3-A*W2*y**4, mp.mpf(0))
        u = h+y
        L = h+y*(C-M*y-A*y**2)/(W0+W1*y+W2*y**2)
        zc = 4*(d-1)*(d-3)*t/((d-1)**2*t+4)
        if L <= zc:
            v = 2*(S(L)-u)
            assert v <= 0
            return L, 0, None, u, lambda x: A*x*(x-u)**2*(x-v)
    def V(z):
        return mp.sqrt(h*(z-h)*W0/A)
    def F(z):
        return ((t+h)*(t-h+S(z))-(d*t+4)*mp.sqrt(t*(t+z)/(D*A))-V(z))
    z = zero(F, L)
    J = h*(S(z)-h)-V(z)
    u = (S(z)+mp.sqrt(S(z)**2-4*J))/2
    s = J/u
    assert 0 < s < h/2 < h < u
    return z, A*J**2/(4*t), s, u, lambda x: A*(x-s)**2*(x-u)**2


def replay(d, t, z, k, s, u, factored, eps):
    """Check a saturating spectrum and/or a finite near-saturating sequence."""
    B = z+2*(d-1)*t/(d-2)
    for x in [mp.mpf(0), one/7, one, h, u, mp.mpf(4)]:
        P, Q = master(d, t, x)
        test('certificate', 64*(d-1)*x*(Q+B*P)-k*(x+t)*(3*x-4)-factored(x))
    # b denotes b1^2. a2=0. Weights are the original g_n^2.
    if t == 0:
        spectra = [(b, [(eps, (3*u-4-16*b)/(4-3*eps)), (u, one)])
                   for b in [mp.mpf(0), eps]]
    elif s is None:
        spectra = [((3*u-4)/16, [(u, one)]),
                   (mp.mpf(0), [(eps, (3*u-4)/(4-3*eps)), (u, one)])]
    else:
        spectra = [(b, [(s, (3*u-4-16*b)/(4-3*s)), (u, one)])
                   for b in [mp.mpf(0), eps]]
    gaps = []
    for b, pairs in spectra:
        assert all(x > 0 and w > 0 for x, w in pairs)
        test('R1', 4*b+sum((1-3*x/4)*w for x,w in pairs))
        C0 = sum(x*w/(x+t)*master(d,t,x)[0] for x,w in pairs)
        C1 = -sum(x*w/(x+t)*master(d,t,x)[1] for x,w in pairs)
        assert C0 > 0 and C1 > 0
        gap = B-C1/C0
        test('gap', 64*(d-1)*C0*gap-16*k*b-sum(w*factored(x)/(x+t) for x,w in pairs))
        if len(gaps) == 0 and t != 0:
            test('gap', gap)
            y = B
        else:
            assert gap > 0
            y = C1/C0
        # Reevaluate with the original (unshifted) one-scalar rules.
        test('R2', C0-sum(w*x*master(d,t,x)[0]/(x+t) for x,w in pairs))
        test('R3', y*C0+sum(w*x*master(d,t,x)[1]/(x+t) for x,w in pairs))
        gaps.append(gap)
    return gaps


def run():
    print('Python', sys.version.split()[0], 'SymPy', sp.__version__, 'mpmath', mp.__version__)
    algebra()
    old = '1.427799 1.543250 1.616944 1.670855 1.719542 1.764717 1.803938 1.838390'.split()
    print('d  table     z_new           s                u               k')
    for d in range(4, 12):
        t = mp.mpf(d-2)/9
        answer = solve(d,t)
        z,k,s,u,_ = answer
        print(d, old[d-4], *(mp.nstr(x,14) if x is not None else '---' for x in [z,s,u,k]))
        gaps = [replay(d,t,*answer,eps=mp.mpf(e))[-1] for e in ('1e-5','1e-10','1e-20')]
        assert gaps[0] > gaps[1] > gaps[2] > 0
    print('Additional AdS and flat checks')
    for d in (4,5,6,8,11,20,100):
        D, A = d-2, 3*d-4
        flat = 8*(3*d*d-3*d-2-2*mp.sqrt(d*D*A))/(3*d-2)**2
        q = (8*(2*d-3)-(3*d-2)*flat)/(2*A)
        assert q>h and flat>h
        args = (d,mp.mpf(0),flat,4*flat/D,None,q,lambda x: A*x*x*(x-q)**2)
        gaps1 = replay(*args,eps=mp.mpf('1e-5'))
        gaps2 = replay(*args,eps=mp.mpf('1e-20'))
        assert all(0 < b < a for a,b in zip(gaps1,gaps2))
        for t0 in ('1e-24','1e-4','0.1','1','1e4'):
            t = mp.mpf(t0)
            answer = solve(d,t)
            if t0 == '1e-24':
                assert abs(answer[0]-flat) < mp.mpf('1e-10')
            replay(d,t,*answer,eps=mp.mpf('1e-44'))
    print('Max absolute residuals (all < 1e-55)')
    print({k:mp.nstr(v,5) for k,v in maxima.items()})


if __name__ == '__main__':
    run()
