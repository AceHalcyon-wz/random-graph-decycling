import sys,re
sys.stdout.reconfigure(encoding="utf-8")
t=open("research/r1634_text.txt",encoding="utf-8").read()
b=t.split("\n@@@\n")[0]
for m in re.finditer(r"\}\}",b):
    print("CTX:", b[max(0,m.start()-90):m.start()+40].replace("\n"," "))
print("---- suspicious evaluated bits ----")
for pat in [r"\^-\d\.\d", r"\{-", r"\$n\^-"]:
    for m in re.finditer(pat,b):
        print(pat, "->", b[max(0,m.start()-60):m.start()+30])
