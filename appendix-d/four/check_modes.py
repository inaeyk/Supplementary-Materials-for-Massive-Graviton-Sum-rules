"""curved4. Exact frame waves, equations and signed flux.

Input is the dimensionless mass parameter lambda = s R^2 M^2, kept
symbolic.  Put R=1 in the coordinates.  Run python -B check_modes.py
with SymPy.  Expected output is the five flux ratios for each sign and
the scalar potential for the canonical radial/time equation, with all
trace, divergence, equation and flux residuals identically zero.
"""
from itertools import product
import sympy as sp

u, omega, lam, f, df = sp.symbols('u omega lambda f df', real=True)
I = sp.I
dim = range(4)


def run(s):
    # axes are u, k, screen 1, screen 2. k as a covector is omega*axis_1.
    metric = (s, -s, 1, 1)
    print('dS' if s < 0 else 'AdS', 'with s =', s)
    def christoffel(r, i, j):
        return -sp.Integer((r == i)*(j == 0) + (r == j)*(i == 0)
                           - s*metric[i]*(i == j)*(r == 0))/u

    for spin in (0, 1, 2):
        # g = f for spin 0,2 and g = g_1 for spin 1 (called f here).
        shift = 2 if spin == 1 else 0
        ddf = 2*df/u + ((lam - shift)/u**2 - omega**2)*f
        def prime(z):
            return sp.expand(z.diff(u) + z.diff(f)*df + z.diff(df)*ddf)
        def partial(i, z):
            return prime(z) if i == 0 else (I*omega*z if i == 1 else 0)
        def deriv(field, rank):
            result = {}
            for indices in product(dim, repeat=rank):
                for i in dim:
                    value = partial(i, field[indices])
                    for slot, j in enumerate(indices):
                        for r in dim:
                            gamma = christoffel(r, i, j)
                            if gamma:
                                swapped = indices[:slot] + (r,) + indices[slot+1:]
                                value -= gamma*field[swapped]
                    result[i, *indices] = sp.expand(value)
            return result
        def check(name, entries, target):
            # Covariant coordinate components include the conformal vielbein.
            T = {idx: sp.sympify(entries.get(idx, 0)) / u**spin
                 for idx in product(dim, repeat=spin)}
            if spin == 2:
                assert not sp.expand(sum(metric[i]*T[i,i] for i in dim))
            DT = deriv(T, spin)
            if spin > 0:
                for tail in product(dim, repeat=spin-1):
                    divergence = sum(metric[i]*DT[i,i,*tail] for i in dim)
                    assert not sp.expand(divergence), (name, tail, divergence)
            DDT = deriv(DT, spin + 1)
            # Box - M^2 - (0,3,2)K.  K = -s for unit radius.
            endomorphism = s*(lam - (0, 3, 2)[spin])
            norm = 0
            for idx, z in T.items():
                wave = u**2*sum(metric[i]*DDT[i,i,*idx] for i in dim)
                assert not sp.expand(wave - endomorphism*z), (name, idx, wave)
                # Wronskian coefficient of f* df - (df)* f.  DT_0 has
                # already removed the conformal factors' connection terms.
                dz = DT[0,*idx]
                ratio = sp.conjugate(z.diff(f))*dz.diff(df)
                ratio -= sp.conjugate(z.diff(df))*dz.diff(f)
                norm += sp.prod(metric[i] for i in idx)*ratio*u**(2*spin)
            assert not sp.expand(norm - target), (name, sp.factor(norm))
            print(f'  {name:13s}', sp.factor(norm))
        if spin == 0:
            check('scalar', {(): f}, 1)
        if spin == 1:
            check('vector-T', {(2,): f}, 1)
            b = u*f
            c = (prime(b) - 3*b/u)/(I*omega)
            check('vector-L', {(0,): b, (1,): c}, s*lam/omega**2)
        if spin == 2:
            check('spin2-T', {(2,2): f/sp.sqrt(2), (3,3): -f/sp.sqrt(2)}, 1)
            b = u*f
            c = (prime(b) - 4*b/u)/(I*omega)
            check('spin2-V', {(0,2): b, (2,0): b, (1,2): c, (2,1): c},
                  2*s*lam/omega**2)
            a = u**2*f
            b = (prime(a) - 4*a/u)/(I*omega)
            c = (prime(b) - 4*b/u)/(I*omega)
            check('spin2-L', {(0,0): a, (0,1): b, (1,0): b, (1,1): c,
                              (2,2): s*(c-a)/2, (3,3): s*(c-a)/2},
                  3*lam*(lam+2)/(2*omega**4))
        canonical = f/u
        assert not sp.expand(prime(prime(canonical)) +
                             (omega**2 - (lam + 2 - shift)/u**2)*canonical)
        print('  potential', lam + 2 - shift)


if __name__ == '__main__':
    run(-1)
    run(+1)
    print('All coordinate equations, constraints and fluxes agree.')
