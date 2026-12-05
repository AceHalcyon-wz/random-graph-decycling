# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
def same(p,i,j): return p[i]==p[j]
D1=(0,1,0,1); D2=(0,1,1,0)
NOTX=[p for p in PARTS if not same(p,0,1)]
NOTY=[p for p in PARTS if not same(p,2,3)]
S5=[p for p in PARTS if (not same(p,0,1)) and (not same(p,2,3)) and p not in (D1,D2)]
print("NOTX",len(NOTX),NOTX)
print("NOTY",len(NOTY),NOTY)
print("S5",len(S5),S5)
