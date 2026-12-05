# -*- coding: utf-8 -*-
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cross_lemma as CL

rep = {}
which = sys.argv[1] if len(sys.argv) > 1 else 'P2'
cases = {
    'P2': ('P2', [(0, 1), (1, 2)], 3),
    'P3': ('P3', [(0, 1), (1, 2), (2, 3)], 4),
    'star3': ('star3', [(0, 1), (0, 2), (0, 3)], 4),
    'tri': ('tri', [(0, 1), (1, 2), (0, 2)], 3),
    'P4': ('P4', [(0, 1), (1, 2), (2, 3), (3, 4)], 5),
}
name, E, n = cases[which]
rep[which] = CL.check(which, E, n, shared=False)
out = os.path.join(HERE, 'cross_lemma_indep_%s.json' % which)
with open(out, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('DONE', which, flush=True)
