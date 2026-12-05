import json
rows=json.load(open("logs/r1623b_sectors_d4.json",encoding="utf-8"))
print(sorted(rows[0].keys()))
print({k:rows[0][k] for k in rows[0] if k not in ("M","EX_s","ratio_s","R_st")})
