"""Compute the scalar moments first. Only then compare with Section 4."""
from derive import extract
from proj import d, m, x, s

t, chi = s.symbols('t chi')
gap = t-(d-2)*chi

def restore(row, power):
    # m and x in this engine are squared masses in units of signed curvature.
    row = s.cancel(chi**power * row.subs({m:1/chi, x:t/chi}))
    # The graviton sum of 1-3t/4 is zero by the first three pivots.
    # Evaluate the massless term at generic chi before taking a flat limit.
    return s.cancel(row - row.subs(t,0)*(1-3*t/4))

def derive():
    f, g = extract()
    f, g = restore(f,2), restore(g,3)
    P, Q = (s.cancel(row*gap/(4*t)) for row in (f,-g))
    for a in [P,Q]:
        assert not s.denom(a).has(t,chi)
    print('Recovered P =', s.collect(s.factor(P),t))
    print('Recovered Q =', s.collect(s.factor(Q),t))
    return P,Q

def check(P,Q):
    p = (4*(d-1)**2*(t-1)*gap-(d*t-4)**2)/(64*(d-1)*(d-2))
    q = (2*(d-1)*chi-t)*p+(3*t-4)*gap*(t-2*(d-3)/(d-2))/32
    for label,a,b in [('P',P,p),('Q',Q,q)]:
        diff=s.cancel(a-b)
        assert diff==0,(label,s.factor(diff))
    print('PASS exact symbolic P and Q, with d and signed curvature free')
    print('R1 = a2^2 + 4 b1^2 + sum_n (1-3 x_n/4) g_n^2 = 0')
    print('R2 = C0 - 4 a2^2 P(1)/(1-delta) - sum_n w_n P(x_n) = 0')
    print('R3 = C1 + 4 a2^2 Q(1)/(1-delta) + sum_n w_n Q(x_n) = 0')
    print('delta=(d-2)chi, w_n=x_n g_n^2/(x_n-delta), chi=K/m_*^2')
if __name__=='__main__':
    check(*derive())

