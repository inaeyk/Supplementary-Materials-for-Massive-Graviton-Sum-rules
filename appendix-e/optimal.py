"""Appendix E.1. Algebraic checks for the optimal mass bounds."""
import sympy as sp

x, d, c, B, alpha = sp.symbols("x d chi B alpha")
s, t, v = sp.symbols("s t v")
R = sp.Rational
h = R(4, 3)
delta = (d-2)*c
P = (4*(d-1)**2*(x-1)*(x-delta) - (d*x-4)**2)/(64*(d-1)*(d-2))
Q = (2*(d-1)*c-x)*P + (3*x-4)*(x-delta)*(x-2*(d-3)/(d-2))/32
N = x*(Q+B*P) + alpha*(x-delta)*(1-3*x/4)


def zero(expr):
    assert sp.cancel(expr) == 0, sp.factor(expr)


def positive(expr, *variables):
    poly = sp.Poly(expr, *variables, domain=sp.QQ)
    assert poly.TC() > 0 and all(a > 0 for a in poly.coeffs()), poly


# For d >= 5, chi <= 0, x >= h, clear the positive common denominator.
comparison = Q.subs(x, 1)*P - P.subs(x, 1)*Q
scaled = sp.cancel(comparison*(64*(d-1)*(d-2))**2)
positive(scaled.subs({x: h+t, d: 5+v, c: -s}), t, v, s)
# The trial alpha makes the slope in B positive on the whole positive axis.
flat = P.subs(c, 0)
slope = x*P/(x-delta) - (x-h)*flat.diff(x).subs(x, h)
lower = 1/(9*(d-1)) + (3*d-2)*(x-h)**2/(64*(d-1))
zero(slope-lower + delta*(d*x-4)**2/(64*(d-1)*(d-2)*(x-delta)))
print("PASS comparison at x=1 and trial bound")

# Match N = C (x-x_-)^2 (x-x_+)^2. At delta and h the signs of the
# two unsquared products are opposite. Adding the radicals removes x_- x_+.
C = (3*d-4)/(64*(d-1))
poly = sp.Poly(N, x)
zero(poly.nth(4)-C)
zero(poly.nth(0)+alpha*delta)
total = (8*(2*d-3)-4*(d**2-1)*c-(3*d-2)*B)/(2*(3*d-4))
zero(poly.nth(3)+2*C*total)
for z in (delta, h):
    zero(N.subs(x, z) - z*P.subs(x, z)*(B+2*(d-1)*c-z))
product, radicals = sp.symbols("product radicals")
zero((delta**2-total*delta+product) - (h**2-total*h+product)
     - (h-delta)*(total-h-delta))
# radicals = [sqrt(N(delta)) + sqrt(N(h))]/sqrt(C).
derived = sp.solve((h-delta)*(total-h-delta)-radicals, B)[0]
first = (8*(2*d-3)-4*(d**2-1)*c-2*(3*d-4)*(h+delta))/(3*d-2)
zero(derived.subs(radicals, 0)-first)
zero(derived.diff(radicals) + 2*(3*d-4)/((3*d-2)*(h-delta)))
zero(derived.diff(radicals)**2/C - 256*(d-1)*(3*d-4)/((3*d-2)*(h-delta))**2)
print("PASS double-zero matching and the unsquared relation (E.1)")

# In d=3 the first branch has a double zero at h.
N3 = N.subs(d, 3)
simple = h-4*c
a0 = sp.solve(N3.subs(x, 1), alpha)[0]
zero(a0 - (B+3)/(32*(1-c)))
a1 = sp.solve(N3.diff(x).subs({B: simple, x: h}), alpha)[0]
zero(a1 - R(4, 27))
quad = 15*x**2+(12*c-4)*x-32*c
zero(N3.subs({B: simple, alpha: a1}) - (3*x-4)**2*quad/3456)
zero(sp.discriminant(quad, x)-144*((c+R(19, 3))**2-40))
print("PASS d=3 thresholds chi_+ and chi_- in (E.2) and (E.3)")

# The smaller double zero reaches one. Require a second double zero.
pinned = N3.subs(alpha, a0)
critical = sp.solve(pinned.diff(x).subs(x, 1), B)[0]
den = 16*c**2-34*c+19
zero(critical - (-64*c**3+160*c**2-125*c+26)/den)
rest = sp.cancel(pinned.subs(B, critical)/(x-1)**2)
T = sp.Poly(sp.cancel(16384*den**2*sp.discriminant(rest, x)), c)
zero(T.as_expr() - (4096*c**6+57344*c**5-294784*c**4+504192*c**3
                    -368703*c**2+91048*c+7056))
lo, hi = R("-18.312065"), R("-18.312064")
assert T.count_roots(-sp.oo, -12) == 1 and T.eval(lo)*T.eval(hi) < 0
assert hi < -R(19, 3)-2*sp.sqrt(10) < -12
other = sp.solve(rest.diff(x), x)[0]
for bound, sign in [(R("7.67938"), 1), (R("7.67939"), -1)]:
    num, div = sp.cancel(other-bound).as_numer_denom()
    for p in (num, div):
        assert sp.Poly(p, c).count_roots(lo, hi) == 0
    assert sign*(other.subs(c, lo)-bound) > 0
print("PASS unique transition -18.312065 < chi_c < -18.312064, 7.67938 < x_+ < 7.67939")

# The endpoint branch is fixed by the maximum of F for x >= 3.
D = 7*x**2+(12-16*c)*x-c*(3*x-4)/(1-c)
F = (x-h)*(4*c*(3-x)-x*(5*x-3)+c/(1-c))/D
zero(pinned - (x-1)*D*(B-simple-F)/128)
positive(sp.cancel((1-c)*D).subs({x: 1+t, c: -v}), t, v)
print("PASS endpoint factorization and D > 0 for chi <= 0, x >= 1")
