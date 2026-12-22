# Massive Graviton Sum Rules in Curved Spacetimes

Supplementary calculations for the paper by Savdeep Sethi and Kai Yan.

**Start with [From the vertices to the three sum rules](section-4/README.md).** The calculation has two parts. First the unrestricted cubic vertices and the quartic interactions must cancel the powers of energy above $E^2$. This fixes the Einstein ratios in $d\ge4$. The remaining equations determine three combinations of masses and couplings. In $d=3$ we impose the Einstein ratios separately.

The equation numbers follow the preprint with the boxed results table in the introduction. The package runs locally. It needs no other repository, credentials, notebook service, or access to the manuscript source.

## First calculation

Use **CPython 3.13** with the versions in [requirements.txt](requirements.txt). From this directory run

~~~sh
python -m venv .venv
~~~

Activate the environment with `source .venv/bin/activate` on macOS or Linux, or `.\.venv\Scripts\Activate.ps1` in PowerShell. Then run

~~~sh
python -m pip install -r requirements.txt
python reproduce.py quick
python reproduce.py pivots
~~~

The first command after installation derives the symbolic mass polynomials, checks the elimination that selects the cubic vertices, and tests the three-dimensional example. The order of these computer checks is discretionary. The logical order is to select the couplings first. The second command calculates the five rows in Section 4.2 directly from the diagrams for each dimension $4,\ldots,11$. It checks both polarization equations, including the contact terms, **before** subtracting them.

Look in [the symbolic output](reference/rules/output.txt) or in `results/rules/run.log` for the recovered $P,Q$ and $R_1,R_2,R_3$. The answer in the paper is used for comparison after the solve. Matrices [for $d=4$ in Minkowski](reference/pivots/pivots-d4-K0.json) and [for $d=5$ with curvature](reference/pivots/pivots-d5-K1.json) show the row and column conventions.

## Rebuild the calculation

~~~sh
python reproduce.py full
~~~

This includes the quick calculation, all five-row solves, angular identities, regeneration of both three-dimensional matrices from the cubic and quartic vertices, additional exchange channels, bounds and figures. Allow several minutes for each of the angular and three-dimensional calculations. The rebuild is substantially slower than reading saved tables. Each stage writes a log and its outputs to its own directory below `results/`. A failed assertion or script stops the run. Use an empty output directory to keep different runs separate.

| Aim | Command after `python reproduce.py` | Where to look |
|---|---|---|
| Derive $P,Q$ with symbolic dimension and curvature | `rules` | [Section 4.2](section-4/README.md#three-sum-rules) |
| Eliminate the quartic terms in $d=4$ and $d\ge5$ | `vertices higher` | [Section 4.1](section-4/README.md#cubic-couplings) |
| Recover the five independent equations and check the full angular dependence | `pivots angles` | [Five equations](section-4/README.md#five-equations) |
| Count even contacts and justify the derivative reduction | `contacts` | [Appendix B](appendix-b/README.md) |
| Reconstruct the ten squares and twenty quartics from the saved columns | `three` | [Appendix C](appendix-c/README.md) |
| Regenerate the three-dimensional diagrams and elimination | `rebuild3` | [Ten equations](reference/rebuild3/ten-conditions.md) |
| Check parity-odd terms and form exchange | `odd3 odd4 oddcontacts vertices higher` | [Appendix D](appendix-d/README.md) |
| Recalculate Table 2 and the data for Figures 2 and 3 | `bounds figures` | [Section 5](section-5/README.md) |
| Check the optimal mass bounds and derive the three-dimensional dS gap in Figure 5 | `appendix-e` | [Appendix E](appendix-e/README.md) |
| Additional four-dimensional and symbolic-dimension checks | `extra` | [Coverage](section-4/README.md#angular-and-curvature-checks) |

For a separate output location use `--out my-results`. With limited memory, `--jobs 1` reduces the number of Appendix C workers. The additional `odd3` calculation uses four workers. Run without Python optimization so the consistency checks remain enabled.

## Inspect the algebra without installing packages

~~~sh
python inspect_rows.py
python appendix-c/check_tables.py appendix-c/clean
~~~

These two checks use only the Python standard library. The first multiplies the saved matrices by the rows that cancel the quartic couplings in four dimensions. It also row reduces the higher-dimensional matrix using exact fractions. The second substitutes the example into the original three-dimensional equations at specified curvatures. For the entire curvature interval run `python reproduce.py three`.

[Verification](VERIFICATION.md) gives the expected results, the scope of the checks and a map of the saved data. The [reference directory](reference) is for comparison. The original three-dimensional coefficient tables are in [appendix-c/clean](appendix-c/clean). No precomputed matrix is needed to generate the diagrams in Section 4.

The calculation concerns the local tree amplitude under Section 2 of the paper. It uses the wave packet and infinite tower assumptions of the paper. It does not establish them for an arbitrary theory, or construct a nonlinear completion of the example in Appendix C.

