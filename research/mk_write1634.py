import sys
sys.stdout.reconfigure(encoding="utf-8")
s=open("research/write_r1633.py",encoding="utf-8").read()
s=s.replace("write_r1633.py : insert R1633","write_r1634.py : insert R1634")
s=s.replace("research/r1633_text.txt","research/r1634_text.txt")
s=s.replace('"**R1632（"','"**R1633（"')
s=s.replace("| R1632 | (A4)","| R1633 | (A4)")
s=s.replace("| R1632 | 见正文","| R1633 | 见正文")
assert "R1632" not in s and "r1633_text" not in s, [l for l in s.split("\n") if "1632" in l or "r1633_text" in l]
open("research/write_r1634.py","w",encoding="utf-8").write(s)
print("ok")
