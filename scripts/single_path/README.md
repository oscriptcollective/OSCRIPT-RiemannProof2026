# Scripts for The Single Path (paper 06)

Install once:

    py -m pip install numpy sympy mpmath python-sat

Each script runs with one command and no settings:

| Script | What it measures | Paper section | Time |
|---|---|---|---|
| `py single_path.py` | doubling digits; square-root balance; the cliff from two to three; the 4.27 seam; parity (mirror) vs path; quantum search | 2 to 7 | about 1 minute |
| `py three_explorations.py` | Li's criterion (the seam as a circle); olindromic scaling; the order of the lamps | 8 | about 3 minutes |
| `py shell_survival.py` | one 1/log law in primes and the strong force; where mass appears | 9 | about 1 minute |
| `py borromean_primes.py` | Borromean prime triples (Rédei symbols): pairwise unlinked, linked as three | 8.4 | about 1 minute |
| `py borromean_inconsistency.py` | how widely a puzzle's contradiction is spread: 2-SAT against 3-SAT | 8.5 | a few minutes |
| `py triple_obstruction_test.py` | six puzzle families: spread contradiction against hardness | 8.5 | a few minutes |

Each writes its results to a matching `_results.txt` file. The results from the runs reported in the paper are included.
