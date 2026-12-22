# Appendix E. Optimal mass bounds

Run the following command from the top of the distribution.

~~~sh
python reproduce.py appendix-e
~~~

The two programs use SymPy with exact rational coefficients. Compare
`results/appendix-e/run.log` with the [reference output](../reference/appendix-e/output.txt).
This stage is also part of `python reproduce.py full`.

## E.1. Minkowski space and AdS

[optimal.py](optimal.py) starts from the mass polynomials (4.6). We write
$\delta=(d-2)\chi$, $h=4/3$ and
$$
N(x)=x[Q(x)+BP(x)]+\alpha(x-\delta)(1-3x/4).
$$
The program checks the comparison at $x=1$ for $d\ge5$, the positive slope
of the trial bound in $B$ and the coefficient matching for two double zeros.
At $\delta$ and $h$ the products $(x-x_-)(x-x_+)$ have opposite signs.
Adding the two square roots cancels $x_-x_+$ and gives (E.1) without
introducing roots by squaring.

In three dimensions we recover $\chi_\pm=-19/3\pm2\sqrt{10}$ from (6.5).
At the transition to the endpoint branch in (E.3), $N(1)=N'(1)=0$ fixes
$\alpha$ and $B$. Requiring a double root of the remaining quadratic gives
the sextic in Appendix E.1. Exact root counts isolate $\chi_{\rm c}$ between
$-18.312065$ and $-18.312064$ and place the second double zero between
$7.67938$ and $7.67939$. The final check factors the endpoint polynomial
and verifies positivity of the denominator of $F$. The optimization argument
is given in the paper. See also the [Section 5 calculations](../section-5/README.md).

## E.2. The mass gap in three-dimensional dS

[gap.py](gap.py) uses the three elastic sum rules (6.3) with Einstein cubic
couplings, $m_*=m_1$, $b_1\ne0$ and nonnegative scalar squared masses.
Write $u=1-\chi=1-H^2/m_1^2$ and $x=m_n^2/m_1^2$. We take $0<u<1$ and
$x\ge1$. In each construction the heavier graviton has unit squared coupling.

### Below the gap

Set $C_0=C_1=0$. The combination $R_3+3R_2$ eliminates $a_2^2$.
Removing the weight $x/(x-\chi)$ and the factor $(x-1)/128$ gives
$$
 S(x,u)=5x^2-(8+32u)x+16u(1-4u).
$$
Since $S(h,u)<0$, there is exactly one root $x_+>h$. The other two
equations give (E.4), with $a_2^2>0$ and
$4b_1^2=-(x-1)uD/[4(x-\chi)]$. As $u$ tends to zero, $x_+$ tends to
$8/5$ and $uD$ tends to $-4/5$. The first zero of $b_1^2$ is determined by
$$
 \operatorname{Res}_x(S,uD)=16(1+3u)^3
 (256\chi^3-640\chi^2+460\chi-81).
$$
There is exactly one zero $u_0$ in $(0,9/20)$. The linear remainder of $uD$
upon division by $S$ gives the common root $x_0$ as a rational function
of $u_0$. We check both equations modulo the cubic and verify $x_0>h$.
Thus $b_1^2$ stays positive for $0<u<u_0$. To certify the printed digits
we isolate $u_0$ in a rational interval and check both bounds on each
quantity by excluding zeros and poles on that interval.

### Exclusion for any number of exchanges

Use $R_3-BR_2+\alpha R_1$ with $B=\lambda-3$ and
$\alpha=\lambda/(32u)$. The coefficient of a massive exchange obeys
$$
 128(x-\chi)f(x)=(x-1)J(x,u),\qquad J=xS+\lambda D.
$$
We fix $\lambda=-x_0 S_x(x_0,u_0)/D_x(x_0,u_0)$ once and obtain
$13/5<\lambda<3$. At $u_0$ the cubic $J$ has a double zero at $x_0$
and a negative third zero. For $x\ge h$ concavity in $u$ reduces the
remaining check to $u=9/20$. For $1\le x\le h$ we drop the nonnegative
term $\lambda(4-3x)/u$ and check the resulting concave polynomial at
$u=0$ and $9/20$. In each case the expansion in $x-h$ or $x-1$ and
$\lambda-13/5$ has nonnegative coefficients and a positive constant.

For $9/20\le u\le2/3$ we use (6.5) with $B=h-4\chi$ and $\alpha=4/27$.
Its quadratic factor is increasing for $x\ge1$ and equals $20u-9$ at one.
Throughout the gap, $C_1-BC_0\ge0$ and $f(x)\ge0$. The strictly positive
term $4\alpha b_1^2$ makes cancellation impossible.

### Above the gap

For $t=1/3-\chi>0$, choose $a_2=0$ and $x=h+t/4$. Then
$4b_1^2=3t/16$. We check all three equations with
$C_0=xP/(x-\chi)$ and $C_1=-xQ/(x-\chi)$. Both $C_0$ and $C_1/t$ have
positive numerator and denominator coefficients in $t$. One scalar of
squared coupling $C_0$ and mass squared $m_1^2 C_1/C_0$ suffices.
At $t=0$ this scalar is massless and $b_1=0$.

The resulting intervals in (6.8) and Figure 5 are
$$
 1<\frac{m_1^2}{H^2}<\frac{1}{1-u_0}=1.0896129088\ldots
 \qquad\text{or}\qquad \frac{m_1^2}{H^2}>3 .
$$
Both edges of the excluded interval are attained if $b_1=0$ is allowed.
The constructions solve the elastic sum rules for the lightest massive
graviton. Scattering involving other species can impose additional constraints.
