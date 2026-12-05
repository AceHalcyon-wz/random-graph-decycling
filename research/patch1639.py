import sys
p="research/r1639a_swapint.py"
s=open(p,encoding="utf-8").read()
if '\nmain()\n' in s:
    s=s.replace('\nmain()\n','\nif __name__ == "__main__":\n    main()\n')
    open(p,"w",encoding="utf-8").write(s); print("guarded")
else: print("already")
