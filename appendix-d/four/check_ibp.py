"""curved4. Forced inverse vs. local packet projection.

Run python -B check_ibp.py (standard library only). No input. Expected
zero differences with exact integer arithmetic at each growing order,
for both signs and arbitrary dimensionless inverse-square potential.
Scaling has set Omega=1; see the note. This tests the generic transport
algebra, separate from the tensor equations in check_modes.py.
"""
from math import comb, factorial


def fall(a, b):
    return 1 if b == 0 else a*fall(a-1, b-1)


def direct_poles(a, potential):
    # For A=u^a exp(i(1+alpha)u), write the forced solution with
    # coefficient s*i^n P_n / [alpha (2+alpha)]^(n+1) at degree a-n.
    # Return its alpha^(-1-r) coefficient, after stripping s*i^n
    # and multiplying by 2^(2*n+1).
    P = [ [1] ]
    poles = {(0, 0): 1}
    for n in range(1, a+5):
        prev = a+1-n
        nxt = [0]*(n+1)
        for j, coeff in enumerate(P[-1]):
            nxt[j] += 2*prev*coeff
            nxt[j+1] += 2*prev*coeff
        if n >= 2:
            for j, coeff in enumerate(P[-2]):
                shift = (potential-(prev+1)*prev)*coeff
                nxt[j+1] += 2*shift
                nxt[j+2] += shift
        P.append(nxt)
        for r in range(n+1):
            result = 0
            for j in range(n-r+1):
                z = n-r-j
                result += (-1)**z*comb(n+z,z)*2**(j+r)*nxt[j]
            poles[n,r] = result
    return poles


def run():
    count = 0
    # At m levels of transport the two sides have polynomial degree at
    # most m in the potential, so 12 exact points certify m <= 11.
    for potential in range(-5, 7):
        # Homogeneous coefficients c[k] * (i/u)^k / (2^k k!).
        c = [1]
        for k in range(1,12):
            c.append((potential-k*(k-1))*c[-1])
        for a in range(-4,8):
            poles = direct_poles(a,potential)
            for b in range(3-a,8):
                for m in range(a+b-2):
                    # Test A=u^a alpha^i, B=u^b beta^j (beta=e-alpha).
                    # Strip s*i^m and multiply both sides by 2^(2m+1) m!.
                    for i in range(m+1):
                        for j in range(m-i+1):
                            direct = 0
                            for l in range(j+1):
                                n = m-l
                                r = i+j-l
                                direct += (comb(j,l)*(-1)**(j-l)*fall(a+b-n,l)*
                                           poles[n,r]*2**(2*l)*factorial(m))
                            translated = 0
                            for k in range(m-i-j+1):
                                t = m-i-j-k
                                mult = factorial(m)//(factorial(k)*factorial(t))
                                translated += ((-1)**k*c[k]*c[t]*fall(a-k,i)*
                                               fall(b-t,j)*mult*2**(2*m-k-t))
                            assert direct == translated, (a,b,m,i,j,potential)
                            count += 1
    print('Canonical resolvent checks:',count,'exact equalities per common sign.')
    print('Both signs differ only by s, all powers E^3 to E^14 covered.')
    # Negative control. If beta were replaced by -alpha before IBP,
    # a=b=4, i=0, j=m=1 would give the wrong sign.
    poles = direct_poles(4,0)
    without = -poles[1,1]
    with_ibp = without+8*poles[0,0]*4
    assert (without,with_ibp) == (-16,16)
    print('Omitting mismatch transport changes the control from +2i to -2i'
          ' after removing s.')


if __name__ == '__main__':
    run()
