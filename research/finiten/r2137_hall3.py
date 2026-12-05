# -*- coding: utf-8 -*-
"""R2137 gate extension: per-bucket Hall (five-cell family, width 2) on multigraphs."""
import sys
sys.path.insert(0, '.')
from r2136_hall import run

if __name__ == '__main__':
    cases = {
        'C5+d': (5, [(i, (i + 1) % 5) for i in range(5)] + [(0, 1)], (0, 1, 2)),
        'K4+d': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)] + [(0, 1)], (0, 1, 2)),
        'W4+d': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4), (1, 4)], (0, 1, 2)),
        'C4+2d': (4, [(i, (i + 1) % 4) for i in range(4)] + [(0, 1), (1, 2)], (0, 1, 2)),
        'K33+d': (6, [(a, 3 + b) for a in range(3) for b in range(3)] + [(0, 3)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in cases.items():
        run(nm, n, E, *tr)
