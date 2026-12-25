# Programs
The proofs of the paper do not use a computer. These programs are tests. Python 3 with numpy; `check_formulas.py` and `limit_branch.py` need no packages. `../run_and_check.sh` runs everything.

| program | what it does |
|---|---|
| `check_formulas.py` | exact rational arithmetic: derivatives of the function V, thresholds for l = 2, means over the sphere, the slope of the branch in the limit r_h → r_c, the linearisation of the reduced equation, a formula at the horizon |
| `check_formulas.py control` | the same with one coefficient changed in each test: every test must fail |
| `limit_branch.py` | floating point: the branch for p = 1 in the limit r_h → r_c from the non-linear ordinary differential equations, D = 7, 8, 9, 10, 12, 15, both signs of the deformation; slope and difference of areas against the formulas of the paper. Controls: an equation that is not used stays satisfied, and is violated if an exponent is changed |
| `block_rates.py` | floating point: new in version 2.0. The numbers −(D−1), D−1, −(D−1−2p) and 0 behind the rates of Theorem 5, in the limit r_h → r_c, for D = 7 and 8 with p = 1, 2, 3 and D = 10 with p = 1, 4: second variation of the action on deformed solutions that are computed from the non-linear equations. The cubic invariant used in the paper is not put in. Control: the term with the electric field is changed by 2 per cent, and all numbers must be wrong |
| `slope.py` | floating point: critical charge, static deformation, T and the slope of the branch for D = 7, 8, 9, 10, 12, 15 and nine ratios r_h/r_c. Controls: first variation zero, second variation zero at the critical charge and not at another one or for a wrong field, three published critical charges. A row that is not resolved is printed with the reason and not used (D = 7, r_h/r_c = 0.3) |
| `charges.py` | floating point: the charges between 0.3 and 0.9995 of the extremal one at which there is a static deformation with l = 2, 3, 4, by shooting on a grid of 700 charges, for D = 8 and 14 and two ratios; `charges.py full` makes the whole table |

`results/` contains the output of one complete run and the full table of `charges.py`.
Every program prints one line that begins with RESULT and ends with exit code 1 if something is wrong. No program computes the black holes of Theorem 1 themselves at a finite ratio, and none tests the areas or the growing modes there. `block_rates.py` tests the numbers of the second variation, not the step from them to a growth rate; that step is proved in the paper.
