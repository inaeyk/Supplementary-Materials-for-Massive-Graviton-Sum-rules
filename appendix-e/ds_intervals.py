"""Exact checks for the d >= 5 de Sitter intervals. Python with SymPy 1.14.
Use the three Einstein elastic sum rules (4.6)-(4.7) with b1 != 0,
x >= 1 and nonnegative scalar squared masses. See README.md in this folder.
Here t denotes delta in (E.5).
"""
import csv
import sympy as s

if not __debug__:
    raise SystemExit("Run without -O")

R = s.Rational
x, d, t, u, lam, v = s.symbols("x d t u lambda v")
h = R(4, 3)
p = 4*(d-1)**2*(x-1)*(x-t) - (d*x-4)**2
q = (2*(d-1)*t/(d-2)-x)*p + 2*(d-1)*(3*x-4)*(x-t)*((d-2)*x-2*(d-3))
ell = (3*x-4)*(x-t)/x


def zero(e):
    assert s.cancel(e) == 0, s.factor(e)


class Root:
    """One simple real root in an open rational interval."""
    def __init__(self, expr, var, left, right):
        f = s.Poly(expr, var, domain=s.QQ)
        self.var = var
        a, b = R(left), R(right)
        assert f.count_roots(a, b) == 1 and f.eval(a)*f.eval(b) < 0
        self.lo, self.hi = f.refine_root(a, b, eps=R(1, 10**28))
        factors = [g for g, _ in f.factor_list()[1] if g.count_roots(a, b)]
        assert len(factors) == 1
        self.factor = factors[0]

    def sign(self, expr):
        # Prove a strict sign by excluding zeros and poles throughout the interval.
        sign = 1
        for part in s.cancel(expr).as_numer_denom():
            a = s.Poly(part, self.var, domain=s.QQ)
            assert not a.is_zero and a.count_roots(self.lo, self.hi) == 0
            sign *= s.sign(a.eval(self.lo))
        return sign

    def zero(self, expr):
        num, den = s.cancel(expr).as_numer_denom()
        self.sign(den)
        assert s.Poly(num, self.var, domain=s.QQ).rem(self.factor).is_zero

    def digits(self, expr, places=12):
        scale = 10**places
        n = int(s.floor(scale*expr.subs(self.var, (self.lo+self.hi)/2)))
        assert self.sign(expr-R(n, scale)) == self.sign(R(n+1, scale)-expr) == 1
        return f"{n//scale}.{n%scale:0{places}d}..."


# General identities and the single-exchange construction.
a = 2*(d-3)/(d-2)
tc = 16*(d-2)/(3*(d-1)**2)
ta = (d-3)/(d-1)
zero(ell.subs(x, 1)/(1-t)+1)
zero(x*ell/(x-t)-(3*x-4))
zero(s.Poly(q, x).LC()-(d-2)*(3*d-4))
zero(s.Poly(p, x).LC()-(3*d-2)*(d-2))
zero(s.cancel(a-h)-2*(d-5)/(3*(d-2)))
zero(p.subs(x, 1)+(d-4)**2)
zero(p.subs(x, h)-4*(16*(d-2)-3*(d-1)**2*t)/9)
zero(p.subs(x, a)-4*(d-1)**2*(a-1)*(1-t))
zero(q.subs(x, a)-2*(d-1)/(d-2)*(t-ta)*p.subs(x, a))
zero(q.diff(t, 2)+16*(d-1)**3*(x-1)/(d-2))
zero(p.diff(t)+4*(d-1)**2*(x-1))
zero((3*(d-1)*(d-3)-16*(d-2)).subs(d, 8+v)-(3*v**2+20*v+9))
assert tc.subs(d, 6) == R(64, 75) and tc.subs(d, 7) == R(20, 27)
print("PASS d >= 8 and the P-root construction for d >= 6")


# At each tangency q has a double root above h and a third root below 1.
def tangent(n, left, right, direction):
    P, Q = p.subs(d, n), q.subs(d, n)
    root = Root(s.discriminant(Q, x), t, left, right)
    A, B, C, E = s.Poly(Q, x).all_coeffs()
    assert A > 0 and root.sign(B*B-3*A*C) == 1
    z = s.cancel((9*A*E-B*C)/(2*(B*B-3*A*C)))
    root.zero(Q.subs(x, z))
    root.zero(Q.diff(x).subs(x, z))
    assert root.sign(z-h) == root.sign(Q.subs(x, 1)) == 1
    assert root.sign(P.subs(x, z)) == 1
    assert root.sign(Q.diff(t).subs(x, z)) == direction
    if direction < 0:
        assert n == 7 and root.hi < tc.subs(d, 7)
        assert root.sign(P.subs({x: z, t: tc.subs(d, 7)})) == 1
    print(f"d={n}  t={root.digits(t)}  x={root.digits(z)}  m1^2/H^2={root.digits((n-2)/t)}")
    return root


t5 = tangent(5, ".523", ".524", 1)
t6 = tangent(6, ".600", ".601", 1)
t7 = tangent(7, ".692", ".693", 1)
t7b = tangent(7, ".738", ".739", -1)
assert t7.hi < t7b.lo

# At d=6 interpolate q - beta p, with beta affine in t.
P6, Q6 = p.subs(d, 6), q.subs(d, 6)
edge, beta = R(64, 75), R(64, 125)
zero((Q6-beta*P6).subs(t, edge)-56*(3*x-4)**2*(125*x-116)/1125)
zero(P6.subs({x: h, t: edge}))
assert beta/(edge-t6.hi) < R(5, 2)
zero((Q6-v*t*P6).diff(t, 2)+200*(R(5, 2)-v)*(x-1))
print("PASS d=6 interpolation and decoupled edge")

# d=5. Use u=1-t. The last certificate uses both multipliers.
P, Q, M = [g.subs({d: 5, t: 1-u}) for g in (p, q, ell)]
A = (5-32*u)/3
S = s.cancel((Q-A*P)/(x-1))
D = s.cancel(x*(P-M/u)/(x-1))
U = s.cancel(u*D)
zero(S-(33*x**2+(320*u-104)*x+512*u**2-448*u+80))
zero(D-(39*x**2+(64*u-49)*x-4+(4-3*x)/u))
zero(Q.subs(u, R(5, 32))-R(3, 2)*(x-1)*(22*x**2-36*x+15))
assert s.discriminant(22*x**2-36*x+15, x) < 0 and t5.hi < R(27, 32)
dis = s.discriminant(S, x)
zero(dis - 256*(136*u**2-29*u+1))
for w in [R(1, 16), R(5, 32)]:
    assert dis.subs(u, w) < 0 and A.subs(u, w) >= 0

# Locate the common physical root. Check the signs for the entire allowed branch.
F = 4096*u**3-2560*u**2+392*u-11
zero(s.resultant(S, U, x)-576*u*(5*u-1)**2*F)
root = Root(F, u, ".036", ".037")
assert s.Poly(F, u).count_roots(0, R(1, 16)) == 1
linear = s.Poly(s.rem(U, S, x), x)
assert linear.degree() == 1
root.sign(linear.LC())
X = s.cancel(-linear.TC()/linear.LC())
root.zero(S.subs(x, X))
root.zero(U.subs(x, X))
assert root.sign(X-h) == 1 and root.sign(D.diff(x).subs(x, X)) == -1
zero(P.subs(x, h)-64*u/3)
zero(S.subs(x, h)-64*u*(24*u-1)/3)
assert root.hi < R(1, 24)
zero(S.subs(u, 0)-(3*x-4)*(11*x-20))
assert U.subs({u: 0, x: R(20, 11)}) < 0
zero(M-u*P+(x-1)*U/x)
zero(Q+P*Q.subs(x, 1)-(x-1)*S)
zero(P.subs(x, 1)+1)
zero(M.subs(x, 1)+u)

# At u5, J is a cubic with double root X>h and negative third root.
L = s.cancel(-X*S.diff(x).subs(x, X)/D.diff(x).subs(x, X))
assert root.sign(L-R(1, 2)) == root.sign(1-L) == 1
J = x*S+lam*D
zero(Q-(A-lam)*P-lam*M/u-(x-1)*J/x)
root.zero(J.subs({x: X, lam: L}))
root.zero(J.diff(x).subs({x: X, lam: L}))
assert s.Poly(J, x).LC() == 33
zero(J.subs(x, 0)-4*lam*(1/u-1))
print("d=5  u5="+root.digits(u)+"  x5="+root.digits(X)+"  lambda="+root.digits(L)
      +"  m1^2/H^2="+root.digits(3/(1-u)))

# u5 <= u <= 1/16. For x>=h use monotonicity. For x<=h use uniform bounds.
assert A.subs(u, R(1, 16)) == 1
zero(J.diff(u)-x*(1024*u+320*x-448+64*lam)-lam*(3*x-4)/u**2)
assert 320*h-448+32 > 0
lower = -17*x**2+36*x-18
zero(S-lower-512*(u-(7-5*x)/16)**2)
assert min(lower.subs(x, z) for z in [1, h]) == -R(2, 9)
zero(D-(39*x**2-95*x+60)-(64*u-2)*x-(1/u-16)*(4-3*x))
assert 64*root.lo > 2 and s.discriminant(39*x**2-95*x+58, x) < 0
assert 1-h*R(2, 9) > 0
print("PASS d=5 exclusions, scalar-free family and edge")

# Weak curvature in Appendix E.1. The common normalization of p and q
# in (E.5) is positive, so it leaves all four signs unchanged.
k, r = s.symbols('k r')


def positive_expansion(expr):
    expr = s.cancel(expr.subs(t, (d-2)*(4-k)/(d-1)**2).subs(d, 5+v))
    for part in expr.as_numer_denom():
        f = s.Poly(part, k, v, r, domain=s.QQ)
        assert f.TC() > 0 and all(c > 0 for c in f.coeffs()), f


for expr in [p, p.diff(x), q*p.diff(x)-p*q.diff(x)]:
    positive_expansion(expr.subs(x, h))
comparison = q.subs(x, 1)*p-p.subs(x, 1)*q
positive_expansion(comparison.subs(x, h+r))
print("PASS weak-curvature scalar mass bound (5.13)")

# Figure 4. Isolate the d=3 root in chi (see gap.py). For d=4 the
# single-exchange mass at h vanishes when 2/t = 9/2 (t = 2 chi).
chi3 = Root(256*t**3-640*t**2+460*t-81, t, ".917", ".918")
zero((-q/p).subs({d: 4, x: h})-(h-3*t))
assert 2/(h/3) == R(9, 2) and 4/edge == R(75, 16)


def coordinate(algebraic, expr):
    # Truncate to ten decimal places after certifying both inequalities.
    return algebraic.digits(expr, 10)[:-3]


rows = [
    (3, 1, coordinate(chi3, 1/t), 3, 1, 1),
    (4, 2, 2, "4.5", 0, 1),
    (5, 3, coordinate(root, 3/(1-u)), coordinate(t5, 3/t), 1, 0),
    (6, 4, "4.6875", coordinate(t6, 4/t), 1, 0),
    (7, 5, coordinate(t7b, 5/t), coordinate(t7, 5/t), 0, 0),
    (8, 6, "", "", "", ""),
]
with open("ds-intervals.csv", "w", encoding="utf8", newline="") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["d", "higuchi", "left", "right", "left_excluded", "right_excluded"])
    writer.writerows(rows)
print("PASS Figure 4 coordinates")
