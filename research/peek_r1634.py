import sys
sys.stdout.reconfigure(encoding="utf-8")
t=open("research/r1634_text.txt",encoding="utf-8").read()
blocks=t.split("\n@@@\n")
print("blocks",len(blocks))
b=blocks[0]
print("CR in body:", b.count("\r"), "ascii-brace pairs:", b.count("{{"), b.count("}}"))
print("\n--- head 700 ---\n"+b[:700])
print("\n--- mid 1200 ---\n"+b[3000:4200])
print("\n--- tail 900 ---\n"+b[-900:])
print("\n--- ledger ---\n"+blocks[1])
print("\n--- appendix ---\n"+blocks[2])
print("\n--- append ---\n"+blocks[3][:300])
