# From the vertices to the three sum rules

This is a reading guide to Sections 2–4. Use `python reproduce.py vertices higher rules pivots angles` from the root. Work at fixed angle away from forward and backward scattering. All momentum and polarization labels below are local to the calculation.

## Build one equation

For a pair of external waves form the current by inserting the waves into the two identical slots in both orders. Contract the current from the other pair with the full propagator acting on this current. Add the pairings $12|34,13|24,14|23$ and the quartic interaction. A contact coefficient must have the same value in every row.

For instance a longitudinal polarization supplies two powers of energy, a vector one and a transverse tensor zero. Write $W$ for their sum on the four legs. A term with net derivative order $D$ starts at most at $E^{D+W}$. Here a propagator denominator counts as $-2$. A leading-order test of an interaction therefore uses a row with $D+W>2$. For the remaining metric exchanges the starting power is $W+2$. Include the lower powers down to, but excluding, $E^2$.

The following functions implement the second part of the calculation after the cubic ratios have been fixed.

| Operation | Entry point |
|---|---|
| Expand the free external modes and build the pair current | [waves.py](dimensions/waves.py), `wave` and `current` |
| Solve the sourced wave equations iteratively, including the trace | [waves.py](dimensions/waves.py), `response` |
| Add the three pairings and the quartic terms | [waves.py](dimensions/waves.py), `amplitude` |
| Integrate by parts in the frequency mismatch and collect energy and angle coefficients | [poly.py](dimensions/poly.py), `extract` |
| Form the right-angle equations without inserting a solution | [solve.py](dimensions/solve.py), `test` |
| Test all remaining rows with the solution | [run.py](dimensions/run.py), `patterns` and [waves.py](dimensions/waves.py), `test` |

At a hard transfer the leading part of the kinetic operator is invertible. Starting with its inverse on the leading source, apply it at the next order to the source minus the kinetic operator acting on the terms already found. This is the recursion used for each exchanged line. Dropping the trace or the longitudinal terms of a nonconserved current would change the equations. [constraints.py](four/constraints.py) and [currents.py](dimensions/currents.py) test the identities used to simplify these terms.

## Cubic couplings

Write one system as $\mathsf C\lambda+\mathsf B v=0$. Here $v$ contains products of cubic couplings, summed over exchanged species when they multiply identical functions. For any nonsingular square submatrix containing the independent contact columns, the last rows of its inverse give a matrix $W_{\rm row}$ satisfying $W_{\rm row}\mathsf C=0$. Multiply **all** exchange columns by those rows. A nonzero minor already proves that the resulting conditions are necessary. Establishing that a single quartic interaction works for the other rows is a separate calculation.

### Four dimensions

[joint.py](four/joint.py) builds the columns for real polarizations and all three pairings. Its list `tests` gives the polarization labels. In this directory `L` denotes the longitudinal mode, `V,W` the two vector modes, and `P,X` two transverse traceless tensors. In each [saved matrix](../reference/vertices) the first `contacts` columns multiply quartic couplings. The remaining columns are named in `exchange`. The row factors in [row-weights.json](../reference/vertices/row-weights.json) act on these precisely scaled matrices.

* At six derivatives the matrix has 37 contact columns and two additional independent columns `DD` and `CC`. They come from the double divergences of the even and odd currents. Their positive weights are proportional to $1/[x(x-2\chi)]$. Thus $e_5-2e_4=0$ and $\widetilde e=0$, including the self-coupling substitutions in Appendix D. The four-derivative contact matrix has rank 23.
* At two derivatives seven contact columns and seven selected exchange columns form a rank-14 minor. In the order printed by `inspect_rows.py`, the contact-free equations are
$$
 EW=EU=WW+BB=WU-AB=UU+AA=YY=SS=0 .
$$
Each two-letter entry denotes a sum over products on the same internal line. In this equation $E,W,U$ label tensor couplings $2e_2,e_4-e_2,e_3-2e_2$. The letters $A,B$ label the two remaining odd tensor couplings of Appendix D. For the massless graviton use $2b_1,b_3-b_1,0$ and the odd couplings allowed by the Ward identity. Positive norm applied to $WW+BB$ and $UU+AA$ eliminates all four deviations separately.
* With those deviations zero, the last two columns give
$$
 0=\sum_I c_{2I}^2+4\sum_\ell\frac{d_\ell^2}{v_\ell}
 +\sum_{\rm massive}\frac{2(e_1-18\chi e_2)^2}{3x(x-2\chi)},\qquad
 0=\sum_I\widetilde c_I^2+4\sum_\ell\frac{\widetilde d_\ell^2}{v_\ell},
$$
where $v_\ell=m_{A_\ell}^2/m_*^2$. The massive sum here includes the external species. These are the coefficients of the scalar-shaped exchange columns **after** imposing the preceding zeros. This is where positivity fixes the remaining ratios.

The factors entering the scalar column can be checked before the last substitution. Put $U=e_3-2e_2$, $W=e_4-e_2$ on one line and set
$l=e_1-18\chi e_2-(10\chi-x)W-4\chi U$.
The trace and longitudinal response contribute $[2l-(x-2\chi)U]^2/[6x(x-2\chi)]$ to `YY` and $(x-2\chi)A^2/(6x)$ to `SS`. This explains why the separate trace terms cannot be dropped at the start.

### Five and higher dimensions

[d2.py](dimensions/d2.py) gives two useful small matrices. At six derivatives choose the two initial polarizations proportional to $(e_2+i e_3)^2$ and rotate their in-plane component with the scattered momentum for the two final waves. Here the $e_i$ are spatial unit vectors. With $c=\cos\theta$, every nonzero contraction between two polarization vectors is proportional to $1-c$ and each nonzero mixed contraction to $\sin\theta$. Six-derivative contacts lie in $(1-c)^4$ times polynomials of degree at most three. The crossed double divergences give $(1-c^2)^3$. The five columns evaluated at $c=(-4,-3,0,3,4)/5$ have nonzero determinant. Thus the coefficient in (4.2) vanishes. The other form and scalar currents cannot generate this order, as discussed in [Appendix D](../appendix-d/README.md).

After this step put $a=e_2$, $b=e_3/2$, $c=e_4$ on each massive graviton line, now using $c$ for a coupling. In units $m_*=1$ the algebraic part of its source left over after the conserved currents are separated has coefficient
$$
 u=e_1-2\chi\,[a+(d-1)b+(d+1)c].
$$
For the massless graviton use $(a,b,c)=(b_1,b_1,b_3)$. The 15 rows in `ROWS` act on eight contacts, one scalar column, one form column and the six tensor products $(aa,ab,ac,bb,bc,cc)$. Cross products include both vertex orderings. The matrix has rank 15. Its unique null direction has exchange entries proportional to
$$
 (0,0,1,1,1,1,1,1).
$$
Consequently $\sum(a-b)^2=\sum(b-c)^2=0$. The scalar column, after these equalities, gives
$$
 0=\sum_I c_{2I}^2+4\sum_\ell d_\ell^2/v_\ell
 +\sum_{\rm massive}\frac{(d-2)u^2}{(d-1)x[x-(d-2)\chi]} .
$$
The masses are in the domain of Section 2. Each term vanishes separately. The five-dimensional test embeds into larger dimensions because the dimension-dependent traces enter the scalar column. This embedding concerns the leading rows only.

### Result of the first elimination

With the self vertex $(a_1,a_2,a_3,a_2,a_3)$ these conditions give
$$
 a_3=2a_2,\quad a_1=2(2d+1)\chi a_2,\quad b_3=b_1,\quad
 2e_{2n}=e_{3n}=2e_{4n}=e_{5n}=g_n,\quad
 e_{1n}=(2d+1)\chi g_n,\quad c_{2I}=d_\ell=0.
$$
The matrix routines compute constraints on products. The use of positive norms and the conversion of each current to the coupling conventions of Section 2 are the algebraic steps above. The subsequent metric calculation uses these ratios.

## Five equations

Use $K=2\Lambda/[(d-1)(d-2)]$, $M=m_*^2$, $\chi=K/M$ and $q$ for a graviton mass squared. For this paragraph alone define $X_j=\sum s_i q_i^j$ with the following weights.

| Line | $q_i$ | $s_i$ |
|---|---|---|
| Massless graviton | $0$ | $b_1^2$ |
| External species | $M$ | $a_2^2$ |
| Other massive graviton $n$ | $M x_n$ | $g_n^2/4$ |

All weights enter $X_0$. Each extra power of exchanged mass squared in a hard propagator costs two powers of energy. The graviton diagrams start at most at $E^{10}$ and the nonderivative scalar diagrams at $E^6$. Thus terms above $E^2$ require at most $q^3$ for the graviton and the first scalar mass moment. The trace denominator $q-(d-2)K$ is treated separately.

The [saved matrices](../reference/pivots) have rows $(LLLL,8),(LLUU,6),(TLLL,6),(LLLL,6),(LLLL,4)$, where `U` is the in-plane vector and `T` a transverse traceless polarization. The columns are
$$
 (\lambda_1,\lambda_2,X_0,X_1,X_2,X_3,F_0,F_1).
$$
The last two columns combine the scalar response with terms obtained by dividing the graviton trace contributions. They are **not** $C_0,C_1$. The trace conversion is in `polynomial_comparison` in [solve.py](dimensions/solve.py). In the local variables of that function
$$
 z=q+2K,\quad u=q-2(d-1)K,\quad a=(d-2)/4,\qquad
 B=(M+az)^2/d,\quad C=\frac{(M+au)^2u}{d(d-1)[q-(d-2)K]} .
$$
For one unit of graviton weight the solved entries $f,g$ give $f+B+C$ and $g-zB-uC$. The script checks these against $4qM^2P(q/M)/[q-(d-2)K]$ and $4qM^3Q(q/M)/[q-(d-2)K]$ up to multiples of $3q-4M$. The second combination is the **negative** scalar first moment. The massless line uses its own trace prescription, also checked by the script.

To obtain (4.5), substitute $X_0=G_0/4$ and $X_1=MG_1/4$. Multiply the first row by $8/(3M)$ and the second by $-2/M$. Their difference gives $G_0-3G_1/4=0$. In the saved matrix columns numbered $0,1,3,6,7$ starting from zero have determinant 15552. Inverting this minor determines the two quartic coefficients, $X_1$, $F_0$ and $F_1$ in terms of $X_0,X_2,X_3$. The script uses a formal unit weight with $(X_0,X_2,X_3)=(1,q^2,q^3)$. Linearity gives the answer for a sum of lines.

## Three sum rules

There is also a direct symbolic calculation. [packet.py](symbolic/packet.py) generates the pair currents and exchanges with their trace terms. Its `descend` method integrates by parts in the mismatch before evaluating each coefficient. [derive.py](symbolic/derive.py) solves the three contact and graviton equations, then the two scalar equations. Its packets `P,U,T` correspond to `L,U,T` above. The cyclic and pair columns in this calculation include a different fixed contact subtraction. Their solved coefficients $0,-m/6$ should not be identified with the two $\lambda_i$ above.

In this implementation $m=M/K$ and $x=q/K$ are squared masses. After solving the first three rows the $E^6$ longitudinal row has form $a_6 C'_0+j_6=0$, the $E^4$ row has form $a_4 C'_0+b_4 C'_1+j_4=0$. Primes here indicate the scalar coefficients in curvature units. The response per unit graviton weight is $f=-j_6/a_6$ and $g=-(j_4+a_4 f)/b_4$. See the [actual rows](../reference/rules/output.txt).

[recover.py](symbolic/recover.py) sets $x=t/\chi$, $m=1/\chi$ and multiplies $f,g$ by $\chi^2,\chi^3$, respectively. From each resulting function $A(t)$ subtract $A(0)(1-3t/4)$. This changes the summed answer by a multiple of the first rule. Take the massless value before sending $\chi$ to zero. The two functions left over are $4tP(t)/(t-\delta)$ and $-4tQ(t)/(t-\delta)$ with $\delta=(d-2)\chi$. The program computes both polynomials before comparing them with (4.6).

In paper notation $C_0=\sum_I c_{1I}^2$, $C_1=\sum_I y_I c_{1I}^2$ and $w_n=x_n g_n^2/(x_n-\delta)$. The sum over $n$ excludes the massless and external species. Reading the three weight equations gives (4.7),

$$
\begin{aligned}
 R_1&=a_2^2+4b_1^2+\sum_n(1-3x_n/4)g_n^2=0,\\
 R_2&=C_0-\frac{4a_2^2P(1)}{1-\delta}-\sum_n w_nP(x_n)=0,\\
 R_3&=C_1+\frac{4a_2^2Q(1)}{1-\delta}+\sum_n w_nQ(x_n)=0 .
\end{aligned}
$$

## Angular and curvature checks

`angles` verifies the solution for all the coefficients generated by [run.py](dimensions/run.py) for each integer $d=4,\ldots,11$. The in-plane and normal polarizations are organized by contractions of normal indices. Terms related by the pair symmetries use one ordering. [poly.py](dimensions/poly.py) uses $\cos^2\theta=1-\sin^2\theta$ and compares Laurent coefficients, so this check is an angular identity. Its internal `x` denotes a frequency ratio, not a graviton mass. The calculation uses a separate Minkowski recursion and one curved recursion with formal $M$ in curvature units. Restoring dimensions gives the dependence on signed $K$. This continuation uses the local expansion of Section 3 and does not calculate a global AdS or dS S-matrix.

Two additional tests are available separately.

* `cross4` runs the dedicated four-dimensional Minkowski elimination and 213 equations at each of 24 rational angles for the curved recursion. The formal-angle test above is the main coverage check.
* `crossd` uses the 14 polarization patterns in [alltests.py](symbolic/alltests.py), with $d$ symbolic. At depth $n\ge4$, contributing orders need $W\ge5$. At most three transverse indices are available, so the normal indices occur in at most one pair. The patterns use this reduction. At depth $n\le7$, four moving polarization frames and four current derivatives give angular degree at most eight. With $j\le n$ additional inverse iterations there are at most $2j$ further powers and $j+1$ denominators in a crossed channel. Clearing by $(1-\cos^2\theta)^{n+1}$ bounds the degree by $8+2j+2(n+1)-(j+1)\le30$. The direct channel has no angular dependence in the inverse. Reflection fixes the sine parity. After removing a possible sine, 33 distinct cosines therefore suffice for these identities.

The symbolic derivation does not extrapolate in dimension from finitely many ranks. Conversely the explicit dimension-by-dimension runs stop at eleven. The checks concern the coefficient equations and the channels in the paper.

