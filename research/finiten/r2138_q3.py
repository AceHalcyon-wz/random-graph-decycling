# -*- coding: utf-8 -*-
"""R2138-B: close the Q3 bucket-level Hall OPEN item (five-cell family, width <= 2)."""
import sys
sys.path.insert(0, '.')
from r2136_hall import run

Q3 = (8, [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4),
          (0, 4), (1, 5), (2, 6), (3, 7)])

if __name__ == '__main__':
    triples = [(0, 1, 6), (0, 2, 5), (0, 2, 4)]
    for t in triples:
        run(f'Q3{t}', 8, Q3[1], *t, width=3)
