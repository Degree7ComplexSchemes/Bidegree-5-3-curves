# Readme for the bidegree (5,3) computation files

For my paper “Rigid Isotopy Classification of Real Algebraic Curves of Bidegree (5,3) on Hyperboloid.”

## Setup

Run the commands from the root of the full companion repository with Python 3.12. Install the dependencies with `python -m pip install -r requirements.txt`.

Keep the repository layout. Several programs read certificate tables or import helper modules supplied with the full repository. For a complete run, follow the command order in the repository's instructions. The numbering below follows the upload checklist. Several checks write JSON results alongside their scripts.

## Python scripts

### 1. `probe_111_odd_loops.py`

Checks the lattice actions for odd orientation loops in the nondividing four- and six-oval interior cases. Writes `111_odd_loop_probe.json`.

### 2. `interior_pure_actions.py`

Checks interior-oval permutations, integral chamber isometries, and four ordinary-contact attachments in the nondividing three-oval row.

### 3. `interior_oval_positive.py`

Recomputes nine endpoint exchanges for canonical-oval parents and the lattice actions for the two signed dividing three-oval witnesses.

### 4. `dessin_long_three.py`

Isolates the critical values of the explicit dividing one-oval source and follows the ordered trigonal sheets through its folds.

### 5. `dessin_long_three_high.py`

Checks the nodes and folds of the explicit dividing seven-oval source used in the fifteenth orientation reversal. Uses sheet-tracking routines from item 4.

### 6. `relative_I7_skeletons.py`

Enumerates tagged oval positions in the sixteen-pillar skeleton, checks the signs and residual degrees, and counts classes under the relative moves.

### 7. `bidegree53_invariants.py`

This module supplies `run(a)`, where `a[i][j]` is the coefficient of $x^iy^j$. It computes the long-component degree, the oval data $I_{ij}$, the chains and the $X$-signs, with type and complex orientations when certified by the sheet test. To check the 32 stored representatives and their reflections, run the driver that imports this module:

```sh
python verify_representatives.py representatives.json
```

### 8. `check_interpolation.py` `representatives.json`

Uses exact interpolation and root counts to check all 284 five-oval subsets. The final output reports the number of subsets checked.

### 9. `explicit_hyp.py`

Constructs one- and three-component hyperbolic examples and a companion-degree-five example. Prints the certification results and mirror labels.

## Python scripts continued

### 10. `wall_upper_positive.py`

Checks the filter for 30 degree-three parent records, including 28 with at most six ovals, and recomputes 14 integral orientation-reversal witnesses.

### 11. `check_hyperbolic_sector.py`

Checks the hyperbolic parent record filter, matching data, and the relevant orientation calculations. Writes `hyperbolic_sector_checks.json`.

### 12. `check_exceptional_spectral_family.py`

Checks the exact spectral seed for the exceptional hyperbolic family, including its determinant, discriminant tests, and real-lift record arithmetic. Writes `exceptional_spectral_family_checks.json`.

### 13. `check_coherent_d4.py`

Verifies the determinant identity and polynomial smoothness checks for the local $D_4$ smoothing used in the dividing three-oval sign calculation. Writes `coherent_d4_checks.json`.

### 14. `check_six_oval_model.py`

Checks the exact polynomial model and the root and separation bounds for the nondividing six-oval exterior case. Writes `six_oval_model.json`.

### 15. `dividing_seven_exterior_initial_prefix_audit.py`

Checks the initial Vinberg root list and identifies the $I_{14}$ fibre used in the dividing seven-oval exterior argument. Writes `dividing_seven_exterior_initial_prefix_audit.json`.

### 16. `dividing_seven_translation_independent.py`

Checks the integral elliptic translation, including the frame data and Shioda height. It gives a seven-cycle on the sphere classes for the exterior ovals. Writes `dividing_seven_translation_independent.json`.

## Atlas and representative data

### 23. `tcurve_bank.json`

Contains 48 base records for the 96 atlas entries. It records the parameter $T$, the patchworking heights and signs, the chart labels, and the prior T-code aliases. The minus entry in each pair is obtained by replacing $y$ with $-y$.

### 24. `plates.tex`

This generated TikZ file draws the 96 patchworking charts. The manuscript loads it with `\input`. Compile the main manuscript to render the atlas. LaTeX reads the drawing commands directly.

### 27. `representatives.json`

Provides 32 representatives in the companion-degree-three sector. Each record stores $T$, the coefficient signs and exponents, and the expected chamber data. It is the input for the verification driver in item 7 and the interpolation check in item 8.

### 28. `representatives_other.json`

Provides the 16 remaining base representatives as exact coefficient matrices and expected chamber labels. To check these representatives and print their mirror labels, run `python verify_other.py` from the directory containing the script in the full repository.

