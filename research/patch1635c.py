import sys
sys.stdout.reconfigure(encoding="utf-8")
p="research/gen_r1635_text.py"; s=open(p,encoding="utf-8").read()
s=s.replace(r'份额 $65\%$–$73\%$ | 见正文 (i)–(viii) | " + BT', r'份额 $65\%$–$73\%$ | " + BT')
open(p,"w",encoding="utf-8").write(s); print("patched ledger")
