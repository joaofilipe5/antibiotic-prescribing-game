# Antibiotic prescribing game

Numerical companion to Assignment 2 (noncooperative games) of the course TPM035B Game
Theory and Strategic Decision Making, TU Delft, 2026/27.

It reproduces the numbers and figures of the report:

- the prescribing game of Colman et al. (2019), with its Nash equilibrium and social optimum;
- our examples with two and with ten doctors who account for their own effect on resistance;
- a regulator who sets a penalty per prescription, as Nash player and as Stackelberg leader;
- the same results for 1 to 20 doctors.

Equilibria are found by search, so the code is an independent check of the formulas in
the report.

## Model

Doctor `i` treats a share `p_i` of their symptomatic patients with antibiotics. With `q`
the average share over all `n` doctors and `phi` the probability that a symptomatic
patient has a bacterial infection, the payoff is

    J_i = phi * (p_i * (1 - q) - 1)

The regulator charges a penalty `s` per prescription and pays an enforcement cost
`kappa * s` per doctor.

## Contents

| File | What it is |
|------|------------|
| `assignment2.ipynb` | Notebook with the model, the results and the plots. Already run. |
| `assignment2_check.py` | The same checks as a plain script that prints the tables. |

## Run

The script needs only the Python standard library:

    python3 assignment2_check.py

The notebook needs matplotlib and Jupyter:

    pip install -r requirements.txt
    jupyter lab assignment2.ipynb

To try other parameters, change `PHI` and `KAPPA` at the top of either file.

## Reference

Colman, A. M., Krockow, E. M., Chattoe-Brown, E., & Tarrant, C. (2019). Medical
prescribing and antibiotic resistance: A game-theoretic analysis of a potentially
catastrophic social dilemma. PLOS ONE, 14(4), e0215480.
https://doi.org/10.1371/journal.pone.0215480
