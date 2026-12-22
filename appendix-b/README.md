# Appendix B. Contact terms

Run `python reproduce.py contacts`. This reproduces the parity-even contact counts. The odd contacts are in [Appendix D](../appendix-d/README.md). The finite matrix calculation and the argument for reducing an arbitrary finite derivative order serve different purposes.

## Counting the columns

[flat-contact-basis.json](flat-contact-basis.json) lists contractions of the four auxiliary polarization vectors and three independent momenta. Each auxiliary vector occurs twice. Use momentum conservation to eliminate the fourth momentum and impose trace, transversality and the leading mass-shell equation. The permutation sums over the four external legs reduce the 1,518 candidate monomials to 95 independent contractions before dimension-specific identities. The two momentum invariants in the leading basis are $-6p_1\cdot p_2$ and $-6p_1\cdot p_3$.

The Gram matrix of the seven vectors has rank at most $d$. Antisymmetrization over $d+1$ slots gives vanishing minors. [gram_relations.py](gram_relations.py) and [gram3.py](gram3.py) multiply the minors by monomials of the missing degrees, symmetrize and reduce the resulting relations over the rationals. Inspect `gram.json` and `gram3.json` in the results directory. The numbers of independent relations in dimensions three through six are 75, 26, 3 and 1.

| $d$ | $D=0$ | $D=2$ | $D=4$ | $D=6$ | Total |
|---|---:|---:|---:|---:|---:|
| 3 | 1 | 5 | 7 | 7 | 20 |
| 4 | 2 | 7 | 23 | 37 | 69 |
| 5 | 2 | 8 | 28 | 54 | 92 |
| 6 | 2 | 8 | 29 | 55 | 94 |
| $\ge7$ | 2 | 8 | 29 | 56 | 95 |

These reductions give upper bounds. [rank3.py](rank3.py) and [selectbranch.py](selectbranch.py) evaluate the contacts on physical data. A determinant nonzero modulo 10009 is nonzero over the rationals if the denominators are invertible modulo that prime. These determinants give the matching lower bounds. A vanishing modular determinant alone would be inconclusive. Seven-dimensional tests embed in all higher dimensions for these contractions. The symbol $D$ here counts derivatives, while in some scripts it denotes the spacetime dimension.

## Why the reduction stops at six derivatives

This argument applies to a **finite** maximum derivative order. Take the sum of the highest-order contacts, of order $D>6$, before reducing any individual term. At fixed leading polarizations with total weight $W$, its leading order $E^{D+W}$ is higher than every exchange and higher than $E^2$. Thus its coefficient vanishes for every physical multilinear choice. For an infinite tower this comparison uses the exchange and expansion assumption in Section 2.

It remains to show that the polynomial can be reduced locally. A relation obtained by dividing by a momentum invariant would not suffice. Here are the algebraic details behind the polynomial identity in Appendix B.

1. Eliminate $p_4$ using momentum conservation. Over the complex numbers take the polynomial ring of three momentum vectors and four auxiliary vectors. Impose the twelve scalar equations $p_i^2=p_i\cdot\xi_i=\xi_i^2=0$. For fixed nonzero null $p_i$, use a null frame. Transversality leaves the coefficient along $p_i$ and the transverse components. The quadratic polynomials in these variables modulo the transverse norm pair with $p_ip_i$, $p_i e+e p_i$ and transverse traceless tensors. These are exactly the leading polarizations. Testing all four slots independently therefore tests the full component of degree two in each $\xi_i$.

2. In $d=3$ write $\xi=ap+be$ with a single transverse unit vector. The relation is $b^2=0$. The degree-two quotient has basis $a^2,ab$. Evaluating only ordinary null auxiliary vectors loses the second coefficient because it sets $b=0$. The two physical tests in [rank3.py](rank3.py) extract the constant and odd terms of $(p+be)^2$ independently. This gives both required tests even in three dimensions.

3. On the open set $(p_1+p_2)^2\ne0$, put $q=p_1+p_2$. The pairs are $q/2\pm v$ and $-q/2\pm w$, with $v,w$ orthogonal to $q$ and of squared norm $-q^2/4$. These two smooth irreducible quadrics give momentum dimension $d+2(d-2)=3d-4$. Noncollinear real scattering configurations contain a smooth real open subset and are algebraically dense here. Each nonzero leg has auxiliary dimension $d-2$. Thus the total dimension is $7d-12$. On this open set the component of the quotient just described has constant rank in a local frame, so the physical tests imply zero in that component.

4. Check that no polynomial class can survive only on exceptional momenta. For nonzero null $q$ the base loses one dimension while each splitting still has dimension $d-2$. For $q=0$ the momentum dimension is $2d-2$. A zero external momentum gains one auxiliary dimension. With exactly one, two or four zero legs the momentum dimensions are at most $2d-3,d-1,0$ respectively. The respective losses $d-1,2d-3,3d-4$ exceed the gains $1,2,4$ for $d\ge3$. Three zero legs force the fourth to vanish. All these strata thus have smaller total dimension.

5. The ambient ring has $7d$ coordinates. The twelve equations have codimension twelve and form a complete intersection. Such a quotient has no embedded associated primes. Since the exceptional set contains no component of full dimension, a class zero on the open set is zero in the quotient. This uses no assumption that the equations define a reduced scheme. In particular it preserves the linear $b$ test above. This is the step that removes any need for inverse momentum invariants.

Restoring $p_4$, the leading polynomial is consequently a polynomial combination of $p_i^2$, $p_i\cdot\xi_i$, $\xi_i^2$ and $\sum_i p_i^\mu$. The identity may be symmetrized over the identical legs and projected onto invariant tensor contractions before restoring covariant derivatives. Momentum conservation becomes integration by parts. Trace and divergence vanish on the external waves. The wave equation and any derivative commutator replace two derivatives by masses or curvature. Repeating the argument reduces the total interaction to at most six derivatives. It gives no termination argument for an infinite derivative series.

