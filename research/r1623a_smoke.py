# -*- coding: utf-8 -*-
import sys, time, json
sys.path.insert(0,'research')
from r1623a_beta import scan
sys.stdout.reconfigure(encoding='utf-8')
rows = scan(12, 4, [3,4,5,6,8], 40, 5150)
print(json.dumps(rows, indent=1)[:1200])
