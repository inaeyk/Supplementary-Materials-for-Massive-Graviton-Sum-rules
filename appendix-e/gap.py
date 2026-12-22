"""Appendix E.2. The sharp dS gap for the d=3 Einstein sum rules."""
import sympy as sp

x, u, lam, t, v = sp.symbols("x u lambda t v")
R = sp.Rational
h, end = R(4, 3), R(9, 20)
chi = 1 - u
P = (16*(x-1)*(x-chi) - (3*x-4)**2)/128
Q = (4*chi-x)*P + (3*x-4)*(x-chi)*x/32
w = x/(x-chi)


def zero(expr):
    assert sp.cancel(expr) == 0, sp.factor(expr)


def positive_coefficients(expr, *variables):
    poly = sp.Poly(expr, *variables, domain=sp.QQ)
    assert poly.TC() > 0 and all(c > 0 for c in poly.coeffs()), poly


def rules(a, b, c0, c1):
    # One heavier exchange of unit squared coupling. a = a_2^2, b = 4 b_1^2.
    return (a+b+1-3*x/4, c0+a/(32*u)-w*P, c1-3*a/(32*u)+w*Q)


def numerator(B, alpha):
    # N = (x-chi) f in R3 - B R2 + alpha R1.
    return x*(Q+B*P) + alpha*(1-3*x/4)*(x-chi)


# Eliminate the self coupling with R3 + 3 R2. Solve R2, R1 in turn.
a, b = sp.symbols("a b")
r1, r2, r3 = rules(a, b, 0, 0)
S = sp.cancel(128*(r3+3*r2)/(w*(x-1)))
zero(S - (5*x**2 - (8+32*u)*x + 16*u*(1-4*u)))
zero(S.subs(x, h) + 16*(1+3*u)*(1+12*u)/9)
zero(128*P - x*(7*x-8) - 16*u*(x-1))
A = sp.solve(r2, a)[0]
B4 = sp.solve(r1.subs(a, A), b)[0]
zero(A - 32*u*w*P)
U = sp.cancel(-4*(x-chi)*B4/(x-1))  # u D
D = U/u
zero(D - (7*x**2+(16*u-1)*x-4+(4-3*x)/u))
zero(S.subs(u, 0) - x*(5*x-8))
zero(U.subs({u: 0, x: R(8, 5)}) + R(4, 5))
for residual in rules(A, B4, 0, 0):
    zero(sp.rem(sp.cancel(residual).as_numer_denom()[0], S, x))
print("PASS scalar-free family and (E.4)")

# The roots are separated by rational endpoints. Only one lies in 0 < u < 9/20.
resultant = sp.resultant(S, U, x)
F = sp.Poly(sp.cancel(resultant/(16*(1+3*u)**3)), u, domain=sp.QQ)
zero(F.as_expr() - (256*chi**3 - 640*chi**2 + 460*chi - 81))
assert F.degree() == 3
for left, right in [(-1, 0), (0, end), (end, 1)]:
    assert F.eval(left)*F.eval(right) < 0
lo, hi = R("0.08224288"), R("0.08224289")
assert F.eval(lo)*F.eval(hi) < 0
lo, hi = F.refine_root(lo, hi, eps=R(1, 10**24))


def sign_at_root(expr):
    """Certify a strict sign at u0 by excluding zeros and poles on [lo, hi]."""
    sign = 1
    for part in sp.cancel(expr).as_numer_denom():
        p = sp.Poly(part, u, domain=sp.QQ)
        assert not p.is_zero and p.count_roots(lo, hi) == 0, p
        sign *= sp.sign(p.eval(lo))
    return sign


def vanishes_at_root(expr):
    num, den = sp.cancel(expr).as_numer_denom()
    sign_at_root(den)
    assert sp.Poly(num, u, domain=sp.QQ).rem(F).is_zero


def certify_digits(label, expr, places=10):
    # The midpoint only proposes digits. Both strict inequalities are exact.
    scale = 10**places
    n = int(sp.floor(scale * expr.subs(u, (lo+hi)/2)))
    assert sign_at_root(expr - R(n, scale)) == 1
    assert sign_at_root(R(n+1, scale) - expr) == 1
    print(f"{label} = {n//scale}.{n%scale:0{places}d}...")


# Recover the common root from the linear remainder, then check both equations.
linear = sp.Poly(sp.rem(U, S, x), x)
assert linear.degree() == 1
sign_at_root(linear.LC())
X = sp.cancel(-linear.TC()/linear.LC())
vanishes_at_root(S.subs(x, X))
vanishes_at_root(U.subs(x, X))
assert sign_at_root(X-h) == 1
vanishes_at_root(B4.subs(x, X))
assert sign_at_root(A.subs(x, X)) == 1
print("PASS resultant and physical common root")
certify_digits("u0", u)
certify_digits("chi_dS", chi)
certify_digits("x0", X)
certify_digits("1/chi_dS", 1/chi)

# One fixed lambda for the entire exclusion. Only at u0 do we substitute L(u0).
B = lam-3
alpha = lam/(32*u)
J = x*S + lam*D
zero(128*numerator(B, alpha) - (x-1)*J)
zero(numerator(B, alpha).subs(x, 1))
assert sign_at_root(D.diff(x).subs(x, X)) == -1
L = sp.cancel(-X*S.diff(x).subs(x, X)/D.diff(x).subs(x, X))
assert sign_at_root(L-R(13, 5)) == 1 and sign_at_root(3-L) == 1
certify_digits("lambda", L)
for term in [J, J.diff(x)]:
    vanishes_at_root(term.subs({x: X, lam: L}))
assert sp.Poly(J, x).degree() == 3 and sp.Poly(J, x).LC() == 5
zero(J.subs(x, 0) - 4*lam*(1/u-1))
# Thus J(x,u0) = (x-x0)^2 (5x + J(0,u0)/x0^2), with positive constant.
print("PASS double root and negative third root")

# x >= 4/3. Concavity at fixed lambda reduces the test to u0 and 9/20.
zero(J.diff(u, 2) + 128*x + 2*lam*(3*x-4)/u**3)
shift = R(13, 5) + v
positive_coefficients(J.subs({u: end, x: h+t, lam: shift}), t, v)
# 1 <= x <= 4/3. Drop a nonnegative term and extend the lower endpoint to 0.
lower = sp.cancel(J-lam*(4-3*x)/u)
zero(lower.diff(u, 2) + 128*x)
for value in (0, end):
    positive_coefficients(lower.subs({u: value, x: 1+t, lam: shift}), t, v)
print("PASS nonnegativity for u0 <= u <= 9/20 and every x >= 1")

# Complete the excluded interval with (6.5), up to and including u = 2/3.
quad = 15*x**2+(12*chi-4)*x-32*chi
zero(numerator(h-4*chi, R(4, 27)) - (3*x-4)**2*quad/3456)
zero(quad.subs(x, 1) - 20*(u-end))
positive_coefficients(quad.diff(x).subs({x: 1+t, u: 1-v}), t, v)
zero((h-4*chi).subs(u, R(2, 3)-t) + 4*t)
# In both ranges the combination has scalar terms C1 - B C0 >= 0
# and a strictly positive massless term 4 alpha b_1^2 when b_1 != 0.
print("PASS exclusion through m1^2/H^2 = 3 for nonzero b1")

# Above the gap choose x explicitly, with t = 1/3 - chi in (0, 1/3).
# The endpoint t=0 realizes the upper edge only after b1 is allowed to vanish.
choice = {u: R(2, 3)+t, x: h+t/4}
b4, c0, c1 = 3*x/4-1, w*P, -w*Q
for residual in rules(0, b4, c0, c1):
    zero(residual)
zero(b4.subs(choice) - 3*t/16)
for expr in (c0.subs(choice), c1.subs(choice)/t):
    for part in sp.cancel(expr).as_numer_denom():
        positive_coefficients(part, t)
zero(c0.subs(x, h) - R(1, 18))
zero((c1/c0).subs(x, h) - (h-4*chi))
print("PASS stable one-scalar family above the gap and both decoupled edges")
