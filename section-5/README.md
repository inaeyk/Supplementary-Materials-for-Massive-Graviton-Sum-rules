# Section 5. Bounds and numerical results

Run `python reproduce.py bounds figures`. This part starts with the three sum rules. It is independent of the diagram generation.

For $C_0>0$, the lightest mass squared of a coupled scalar is bounded by the weighted mean $m_*^2 C_1/C_0$. An upper bound on that ratio is obtained by taking $R_3-BR_2+\alpha R_1$. With $x=m_n^2/m_*^2$ and $\delta=(d-2)\chi$, the massive exchange coefficient is
$$
 \frac{x}{x-\delta}\left[Q(x)+B P(x)\right]
       +\alpha(1-3x/4).
$$
Check its sign on the allowed interval, including the self term with weight $4a_2^2$, and the massless term $4\alpha b_1^2$ separately. A value of $B$ that passes this test is an upper bound. Establishing optimality additionally requires an allowed spectrum saturating it or approaching it in a limit.

## What to run and inspect

* [flat.py](flat.py) tests polynomial factorizations for Minkowski space. [optimum.py](optimum.py) and [identities.py](identities.py) check the AdS optimization and the transition between an interior and an endpoint zero.
* [ds.py](ds.py) checks the four-dimensional heavier-graviton estimate. Its local symbol `K` denotes the coefficient before subtracting $6\chi$, **not** the signed curvature. The simple choice $13/8$ in the paper exceeds the numerical extremum. This calculation uses the lightest-graviton lower bound.
* [table.py](table.py) computes the two bounds in Minkowski and at $m_*L=3$ in AdS in dimensions four through eleven. It compares the 32 answers with the manuscript after rounding to six decimal places. [Reference table](../reference/bounds/table2.csv).
* [plot_unified_bounds.py](plot_unified_bounds.py) calculates Figure 2. At each $s=m_*L$ the function `point` solves for the two mass ratios and verifies the sum-rule residuals and the quartic factorization. The internal variables are $t=(d-2)/s^2$ and the shift $2(d-1)/s^2$. For the physical bounds use the CSV columns `light_sup_mu2_over_mstar2` and `heavy_sup_mu2_over_mstar2`. The columns `beta_light` and `Z_heavy` omit the shift. On the lightest curve $m_*=m_1$. [Reference data](../reference/figures/ads-bounds.csv).
* [plot_flat_limit.py](plot_flat_limit.py) generates the large-$s$ data. [plot_unified_limit.py](plot_unified_limit.py) plots the values and the corresponding Minkowski limits in Figure 3. [Reference data](../reference/figures/ads-flat-limit.csv).

The PDFs are written to `results/figures/ads-bounds-unified.pdf` and `results/figures/ads-flat-unified.pdf`. Figure 2 in the paper crops the lower panel with `trim=0 184bp 0 0,clip`. Figure 3 uses the entire PDF. The comparison is on numerical data, since fonts and PDF metadata can vary.

For the total strength in Minkowski and AdS use $h=4/3$. Direct expansion of (4.6) gives
$$
 \frac{xP_{d,\chi}(x)}{x-\delta}-P_{d,0}(x)
 =\frac{-\delta(dx-4)^2}{64(d-1)(d-2)(x-\delta)}\ge0
$$
on every massive line. Add $4b_1^2 P_{d,0}(0)$ to include the massless line in the lower estimate. The resulting weights are $4b_1^2,4a_2^2,g_n^2$ at $0,1,x_n$. Their weighted sum of $x-h$ vanishes by $R_1$. The coefficient of $(x-h)^2$ is $(3d-2)/[64(d-1)]>0$, so the mean polynomial is at least $P_{d,0}(h)=1/[9(d-1)]$. Subtracting the massless term gives
$$
 C_0\ge\frac{4a_2^2+4b_1^2+\sum_n g_n^2}{9(d-1)}
       +\frac{b_1^2}{(d-1)(d-2)} .
$$

The scalar coupling statement needs no independent fit. For $Y>B$, split $C_0$ into the contributions below $Y$ and at or above $Y$. Write $F(Y)$ for the first fraction. If $y_I\ge y_{\min}$, then
$$
 B\ge C_1/C_0\ge y_{\min} F(Y)+Y[1-F(Y)].
$$
Thus $F(Y)\ge(Y-B)/(Y-y_{\min})$. This constrains a sum of squared couplings. It does not require a minimum coupling for each individual light scalar.

