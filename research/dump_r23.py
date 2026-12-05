import sys
sys.stdout.reconfigure(encoding="utf-8")
b = open("随机图去环数.md","rb").read()
L = b.split(b"\n")
for i in (1120, 1494, 2005):
    s = L[i-1].decode("utf-8")
    print("LINE", i, "len", len(s))
    print(repr(s[:600]))
    print("...")
print("LINE1063 tail:", repr(L[1062].decode("utf-8")[-700:]))
