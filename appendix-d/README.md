# Appendix D. Additional exchange and contact interactions

Run `python reproduce.py vertices higher odd3 odd4 oddcontacts`. The exchange calculation uses the same even contact coefficients as [Section 4](../section-4/README.md). Taking the average of a configuration and its reflection eliminates terms with one Levi-Civita tensor. Products of two odd vertices survive that average. Positive sums in the even equations first constrain these products. After the corresponding cubic amplitudes vanish, their mixed terms also vanish. The remaining odd contact equations are homogeneous.

## Three dimensions

The driver copies the five shared wave and diagram modules and the even coefficient tables from Appendix C into the working directory. [extra.py](three/extra.py) and [curved.py](three/curved.py) build the additional exchange columns. [solve.py](three/solve.py) reduces them. [old_columns.py](three/old_columns.py) compares the overlap with the original system. [validate.py](three/validate.py) checks the two positive combinations of Appendix D.

For a check by hand, label the last ten rows $f_1,\ldots,f_{10}$. In the notation of `validate.py`, $u,z$ are the two extra massive tensor coefficients and the ordinary tensor entries are fixed to the Einstein ratios. The first row receives $z^2/(2x)$, while the $c_2$ and vector squares have coefficients $1$ and $4/v$. After setting $z=0$, the tensor contribution to $f_2+4f_3$ is $u^2(5x-4r)/[2(x-r)]$. The other extra columns and their weights can be read directly from `check_pair`. Both tensor weights are positive for the allowed masses. This step uses the Einstein restriction in three dimensions. The unrestricted example is treated in Appendix C.

## Four dimensions

The odd tensor vertices in the order of Appendix D are `C,A,B` in [joint.py](../section-4/four/joint.py). The self substitution is $(\widetilde a,-\widetilde a,0)$. A massless graviton has no `C` entry. For nonzero curvature its `A` entry also vanishes. The `CC` equation at six derivatives and the `WW+BB` and `UU+AA` equations at two derivatives show why an odd tensor cannot cancel the positive even squares. The last `SS` condition then tests the odd scalar and vector couplings. [The row matrices](../reference/vertices) include the odd squares before they vanish.

The four additional programs test [mode identities](four/check_modes.py), [vertex contractions](four/check_vertices.py), [the massless Ward identities](four/check_ward_waves.py) and [integration by parts](four/check_ibp.py). Their checks complement the elimination. The latter is performed by `vertices`.

## Five and higher dimensions

Use the rank and duality conventions of Appendix D. Only physical polarizations are counted. A dual description does not supply a second exchange. A mode dual to an ordinary scalar can enter the original scalar sum.

* [forms.py](../section-4/dimensions/forms.py) tests the longitudinal propagator, Hodge duality and the projections in dimensions five through eleven. [dualcheck.py](../section-4/dimensions/dualcheck.py) checks the oriented endpoint signs.
* A massive form numerator can add two derivatives, while its denominator removes two. Even with two derivatives at each endpoint it cannot generate the six-derivative graviton equation. A local remainder from changing currents belongs in the contact columns.
* After the reduction to the two-derivative exchange columns, [d2.py](../section-4/dimensions/d2.py) builds the scalar and form columns simultaneously with the graviton and contact columns. The form contraction in `symbols` is the determinant of two vector contractions. Row reduction gives zero for the coefficient of this column. Deleting a row used by the form projection removes the ability to isolate it. This is a check on the role of the selected polarizations.

With the normalization of Appendix D the coefficient that must vanish is
$$
 \sum_a|\zeta_{2a}|^2+\sum_b\frac{m_*^2}{m_{3b}^2}|\zeta_{3b}|^2
   +\frac{\delta_{d,5}}4\sum_\ell|\widetilde d_\ell|^2.
$$
The first sum includes massless two-forms. The second is for massive three-forms in the form basis, with a massive three-form in $d=5$ counted in the vector basis instead. Where two couplings describe a single chirality, combine their on-shell amplitudes before squaring and include the factor $1/2$ from the even part of its projector. This constrains a physical combination, not every coefficient of a redundant vertex basis. The paper treats KK modes, with the cubic derivative limit of Section 2.

## Odd contact terms

[contacts.py](contacts/contacts.py) enumerates permutation sums and Schouten relations. [leading.py](contacts/leading.py) and [realcheck.py](contacts/realcheck.py) give lower bounds on the ranks from physical rows. The numbers before the growth test, through six derivatives, are

| $d$ | 3 | 4 | 5 | 6 | 7 | $\ge8$ |
|---|---:|---:|---:|---:|---:|---:|
| Odd contacts | 13 | 49 | 20 | 14 | 4 | 0 |

The three-dimensional calculation is in [contacts3.py](three/contacts3.py). A single antisymmetric tensor can receive at most one index from each symmetric external polarization and three independent momenta. This explains the last column. Vanishing of an independent odd contact amplitude in this process does not imply parity conservation of the complete theory.

