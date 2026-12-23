# regular-recurrences

Code accompanying the paper

> M. Mirzavaziri and D. Yaqubi, *How simple is the simple recurrence? Regular graphs and regular multipartite hypergraphs*.

All computations reported in the paper can be reproduced with the files below. Requirements: Python 3 with `sympy` and `numpy`, and a C++17 compiler (`g++`).

```
g++ -O3 -o brute brute.cpp
g++ -O3 -march=native -o guess_min_order guess_min_order.cpp
g++ -O3 -march=native -pthread -o relation_growth relation_growth.cpp
g++ -O3 -march=native -pthread -o r4_module r4_module.cpp
```

| File | Paper | What it does |
|---|---|---|
| `formulas.py` | Lemma 3.1, (3.1), (3.2), Prop. 3.2, Ex. 3.3 | Atom formula for every r, closed forms for r=2,3, brute-force comparison (needs `brute`), long and short recurrences for r=2 |
| `brute.cpp` | Section 3 | Brute-force count of subsets of [n]^k meeting every slice in r points |
| `regular_graphs.py` | Section 2, Remark 2.6 | Checks the relations by counting regular graphs; dim V and dim V_even for d = 3..9 versus N(d) |
| `r3_relations.py` | Theorem 3.4 | Exact check of the relations R1, R2; dim K[a,b]/R = k^2 for k = 2..6 |
| `guess_min_order.cpp` | Remark 3.5, Section 4 | Minimal-order guessing from terms modulo a prime |
| `relation_growth.cpp` | Section 4 | Growth of the space of recurrences (k=3, r=4) |
| `r4_module.cpp` | Section 4 | Relation module for r=4: quotient dimensions 9, 41, 127, 309, 641 |
| `critical_points.py` | Remark 4.2 | Heuristic critical-point counts for r=4 |

The folder `out/` contains the outputs obtained for the paper:

* `out/regular_graphs.txt`: `python3 regular_graphs.py`
* `out/r3_relations.txt`: `python3 r3_relations.py`
* `out/min_orders.txt`: `./guess_min_order` with arguments `2 2 200 6`, `3 2 200 6`, `4 2 200 7`, `5 2 300 7`, `2 3 400 8`, `3 3 900 14`, `2 4 700 14`
* `out/k4r3_min_order.txt`: `./guess_min_order 4 3 1200 20 2147483647 12`
* `out/k5r3_min_order.txt`: `./guess_min_order 5 3 1900 28 2147483647 23`
* `out/k3r4_growth.txt`: `./relation_growth 3 4 5000 4194301 50 60 50 61 45 80 45 81 42 105 42 106 41 110 40 118`
* `out/r4_module.txt`: `CHK=1 ./r4_module` checks for k = 2, 3, 4, then `./r4_module 2 10`, `3 11`, `4 12`, `5 15`; the value 641 for k = 6 comes from `./r4_module 6 17 777123 1.05` (about 4 minutes)
* `out/critical_points.txt`: `python3 critical_points.py`

The modular computations are randomized (a random value of n or t, a fixed prime); the reported dimensions are those that the programs print.

License: MIT.
