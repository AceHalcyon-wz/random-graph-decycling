import sys
sys.stdout.reconfigure(encoding="utf-8")
s=open("research/write_r1635.py",encoding="utf-8").read()
s=s.replace("r1635_text.txt","r1636_text.txt")
s=s.replace("**R1634（","**R1635（").replace("| R1634 | (A4)","| R1635 | (A4)").replace("| R1634 | 见正文","| R1635 | 见正文")
open("research/write_r1636.py","w",encoding="utf-8").write(s)
print("ok")
