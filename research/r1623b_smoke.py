# -*- coding: utf-8 -*-
import sys
sys.path.insert(0,'research')
from r1623b_sectors import run
sys.stdout.reconfigure(encoding='utf-8')
out = run(12, 4, 4, 60, 777)
import json
print(json.dumps({k: out[k] for k in ("EX","ratio","se","EX_s","M","ncomp_anom_mean","pos_anom_mean","ncomp_pfm_mean")}, indent=1))
