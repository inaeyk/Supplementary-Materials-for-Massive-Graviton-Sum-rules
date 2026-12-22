# Reproduction record

The original reference run used 64-bit CPython 3.13.13 on Windows with the versions in [requirements.txt](requirements.txt). The Appendix E run used CPython 3.14.8 and SymPy 1.14.0. The Python programs use integer, rational or polynomial arithmetic for elimination. Numerical roots and plotting are identified separately below. The driver sets the SymPy ground types to Python, calls FLINT explicitly for the polynomial recursions, and runs each stage in a fresh temporary directory.

## Expected results

| Stage | Expected output or check |
|---|---|
| `vertices` | Four-dimensional even contact ranks 2, 7, 23, 37. The six-derivative joint rank is 39. The two-derivative joint rank is 14. The same projected equations hold in the three frames. |
| `higher` | Five-angle determinant $8090535591936/2384185791015625$. The two-derivative matrix has rank 15 in each frame. Its exchange entries after normalization are $(0,0,1,1,1,1,1,1)$. |
| `rules` | The three initial equations give $X_1=4m/3$ per unit $X_0$ in curvature units. The symbolic differences of both recovered mass polynomials from (4.6) vanish. The additional Ward identity gives zero. |
| `pivots` | All 16 right-angle matrices give determinant 15552. Each of the first two rows agrees with (4.5) after rescaling. The complete solved column vector gives five zeros. |
| `angles` | For each of the two recursions, 1,134 coefficient identities in $d=4$, 1,932 in $d=5$, and 1,728 in each of $d=6,\ldots,11$. The total is 26,868 identities. These counts concern the tested coefficient lists, not their ranks. |
| `contacts` | Even ranks 20, 69, 92, 94, 95 in $d=3,4,5,6,\ge7$. The complete pattern is in [Appendix B](appendix-b/README.md). |
| `rebuild3` | Regenerate the two CSVs, the reduction, the dimensionless columns and the examples. Compare decompressed data and parsed JSON, independent of compression metadata and line endings. |
| `three` | Einstein projection determinant $-128$. All 110 entries of the printed matrix agree. Ten positive squares and twenty quartic coefficients. No residual in 704 Minkowski rows or 1,320 curved rows. |
| `odd3` | The mixed minor has determinant $-4$. The two positive combinations agree for symbolic masses. |
| `odd4` | Vertex, mode, Ward and integration-by-parts checks pass. Reversing the mismatch treatment changes a test coefficient. |
| `oddcontacts` | Odd counts 49, 20, 14 and 4 in $d=4,5,6,7$. The 13 three-dimensional contacts are tested by `odd3`. |
| `bounds` | All 32 Table 2 values agree at six decimal places. |
| `appendix-e` | Check (E.1), the three-dimensional AdS transition and (E.4). In three dimensions the excluded values of $m_1^2/H^2$ in dS run from $1/\chi_{\rm dS}=1.0896129088\ldots$ through $3$. Both edges require $b_1=0$. Check (5.13), the overlap for $d\ge8$, the exact intervals (E.8) and the Figure 4 coordinates. |
| `figures` | Two CSV data sets and the two PDF figures. Data are calculated before plotting. |
| `cross4` | Dedicated four-dimensional Minkowski calculation and 213 equations at each of 24 curved-space angles. |
| `crossd` | Fourteen symbolic polarization tests at 33 rational angles each. |

## How to tell a derivation from a check

* `vertices` and `higher` construct the necessary matrices from contractions. [inspect_rows.py](inspect_rows.py) checks the elimination from the saved matrices with rational arithmetic. Changing a contact entry or reversing an odd-square sign is detected by `joint.py`. Removing a row used to separate the form column destroys its isolation in `d2.py`.
* `rules` solves with symbolic $d$. `pivots` constructs the five equations separately in each listed dimension. Both compare with known formulas after solving. `angles` deliberately **uses** the resulting solution and tests cancellation on the remaining configurations. See [the derivation](section-4/README.md) for the difference between a finite minor and an angular identity.
* `three` starts from the supplied reduction. `rebuild3` performs that reduction from diagrams and compares with the saved tables. The ten chosen directions and masses defining the scalar-free example are inputs. The ten squared strengths and twenty contacts are outputs.
* The analytic steps in the guides include the sign of the physical weights, the reduction of high-derivative contacts, the interpretation of dual modes and the continuation in signed curvature. The programs alone do not prove the underlying EFT assumptions.
* The bounds and graphs take the three rules as inputs. They are separate from the derivation of the rules. The numerical checks apply to the data underlying the figures, not the bytes of PDFs rendered with different fonts.

## Saved files

[reference/vertices](reference/vertices) contains the four-dimensional matrices and elimination rows. [reference/higher](reference/higher) contains the three real frames for the higher-dimensional minor. [reference/pivots](reference/pivots) gives the $5\times8$ matrices. Exact rational entries and algebraic expressions may be encoded as strings. The symbolic and angular logs are [here](reference/rules/output.txt) and [here](reference/angles/output.txt).

[appendix-c/clean](appendix-c/clean) contains the saved diagram tables. [reference/three](reference/three) gives the independent determinant reconstruction from those columns. The [ten unrestricted equations](reference/rebuild3/ten-conditions.md) are generated by the full calculation.

[reference/bounds](reference/bounds) and [reference/figures](reference/figures) give the six-place results and the numerical plot data. Calculation outputs are separate from these reference files.

[Appendix E output](reference/appendix-e/output.txt) gives the exact checks and certified decimal digits. The [derivation](appendix-e/README.md) explains how the polynomial signs cover the full mass intervals in Figures 4 and 6. The [Figure 4 data](reference/appendix-e/ds-intervals.csv) include both endpoint flags.

To check the integrity of the distribution, run `python verify_files.py`. This compares the packaged files against the SHA-256 manifest. It does not replace any physics check.

