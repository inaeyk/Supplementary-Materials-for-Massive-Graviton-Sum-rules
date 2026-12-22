# Appendix C. Three dimensions

Use `python reproduce.py rebuild3 three` from the project root. To work from the included matrices alone use `python reproduce.py three`.

## Generating the diagrams

1. [contacts.py](contacts.py) selects quartics in increasing derivative order. [waves.py](waves.py), [diagram.py](diagram.py) and [amplitude.py](amplitude.py) implement the two external polarizations, pair currents, propagators and contact vertices. [generate.py](generate.py) evaluates the required leg assignments. Both $pp$ and $pe+ep$ must be tested.
2. [assemble.py](assemble.py) combines the three channels. [flat.py](flat.py) supplies the separate Minkowski calculation. Each compressed CSV is a sparse matrix. The fields `polarizations, power, pole, harmonic` identify the row. The remaining fields give the coupling product, mass exponents and coefficient. The pole and harmonic indices describe the angular decomposition in `assemble.dec`. They are not particle labels. See [check_tables.py](check_tables.py) for the normalization of the columns.
3. [eliminate.py](eliminate.py) solves for the columns in a basis of 30, checking each reconstructed column against the original coefficient array. [physical.py](physical.py) converts units. The first 20 columns in [dimensionless.json](clean/dimensionless.json) are contact unit vectors. The last ten rows therefore give the constraints without contact terms. [conditions.py](conditions.py) prints the [ten equations](../reference/rebuild3/ten-conditions.md).
4. The rebuild creates a new temporary working directory. It uses the supplied Minkowski solution to check the normalization of the example. The two sparse matrices and the dimensionless columns are generated from the vertices. The driver compares both decompressed CSVs and four JSON objects with the saved data, including the separate [dS example](ds_example.py). Intermediate serialized objects are produced and read in the same run.

In these scripts $r=\chi$, $x=m_n^2/m_*^2$, $v=m_V^2/m_*^2$, $y=\mu_I^2/m_*^2$. The five entries `T,A,B,C,D` refer in order to the five currents $\widehat J_i$ in Appendix C. The labels `S,L` mean $\operatorname{Tr}\widehat J_1$ and $\nabla^\nu\nabla^\mu\widehat J_{1,\mu\nu}$. For example `TA1` pairs $\widehat J_1$ with $\Box\widehat J_2$ using the symmetrization in the paper. The suffix on a **contact** counts boxes. On the exchange columns the number after the period is the power of the exchanged mass squared in the numerator.

## How the ten equations reduce to three

In [reconstruct.py](reconstruct.py), `col` assembles a polynomial column and `T` adds all 15 tensor products with a factor of two on off-diagonal entries. Divide the tensor numerator by $2x(x-r)$ and the vector column by $v$. A massless graviton has its own column $G=g_1-(g_2+2g_3)/3$, where $g_j$ denote column names in the saved table.

Take only the last ten components. Form the ten-by-three matrix with columns $G$, the scalar column at $y=0$, and the difference between that column at $y=1$ and $y=0$. Its minor on rows 2, 5, 9 has determinant $-128$. Put $(e_1,\ldots,e_5)=(14r,1,2,1,2)$ into the massive column and solve on those three rows. The program then checks all ten rows. The three coordinates per unit $e_2^2$ are
$$
 1-\frac{3x}{4},\qquad
 -\frac{4xP_{3,r}(x)}{x-r},\qquad
 \frac{4xQ_{3,r}(x)}{x-r}.
$$
Including the massless and scalar columns gives $R_1/4,R_2,R_3$. The Einstein ratios are an input in this step. They do not follow from the unrestricted three-dimensional system.

## The scalar-free example and its twenty quartic coefficients

[scalar-free.json](clean/scalar-free.json) specifies the seven massive spin-two directions and three vector masses. The example fixes these choices and sets the massless coupling to one. The objective is to solve for the ten squared strengths and the quartics for those choices. It is not a search over all spectra.

The reduced system has block form
$$
\begin{pmatrix}I_{20}&A\\0&M\end{pmatrix}
\binom{\lambda}{u}=-\binom{G_{\rm top}}{G_{\rm bottom}}.
$$
For each massive spin-two line the matrix column in the code has absorbed a factor $x-r$. Thus the corresponding physical squared strength is $(x-r)u_i$. For vectors it is $u_i$. At $r=0$ undo these factors and apply the row scalings in `reconstruct.py`. All 110 entries must agree with [the printed augmented matrix](table3-matrix.txt).

The program calculates $\det M$ and the ten determinants obtained by replacing one column by $-G_{\rm bottom}$. Their ratios give $u$. The quartic coefficients are then $\lambda=-G_{\rm top}-Au$. This determines all twenty entries in the contact basis printed in Appendix C. [The reconstructed result](../reference/three/reconstructed.json) gives exact rational functions of $r$. The ten strengths are squared couplings in the order of Table 3. At zero curvature take their positive square roots to compare with the table.

The determinant has degree 15. Root counts for the determinant and all ten numerators are zero on $[-13/1000,1/125]$. Checking signs at zero and $x-r>0$ proves positivity on the interval. [check_interval.py](check_interval.py) clears denominators and tests every coefficient of the original 1,320 curved rows. [check_tables.py](check_tables.py) checks the 704 Minkowski rows, four nonzero curvatures and a separate Einstein example at $r=15/16$. These are tests of the elastic equations of one external species.

