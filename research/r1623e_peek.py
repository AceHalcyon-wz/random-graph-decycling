import json, sys
sys.stdout.reconfigure(encoding='utf-8')
for p in ("logs/r1623b_sectors_d4.json","logs/r1623b_sectors_d3.json"):
    try: rows=json.load(open(p,encoding='utf-8'))
    except Exception as e: print(p,"ERR",e); continue
    print("==",p,len(rows))
    for r in rows[:12]:
        print(" n=%2d m=%2d beta=%.3f EX=%8.2f anom_frac=%.3f ncomp_anom=%.2f pos_anom=%.2f ncomp_pfm=%.2f"
              % (r["n"],r["m"],r["beta"],r["EX"],r["anom_frac"],r["ncomp_anom_mean"],r["pos_anom_mean"],r["ncomp_pfm_mean"]))
