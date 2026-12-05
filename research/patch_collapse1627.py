
p='research/collapse_r1627.py'
s=open(p,encoding='utf-8').read()
s=s.replace("    used=set(re.findall(r'@([A-Z0-9_]+)@',b))",
            "    b=b.replace('@@BT@@',chr(96))\n    used=set(re.findall(r'@([A-Z0-9_]+)@',b))")
s=s.replace("    b=b.replace('@@BT@@',chr(96))\n    assert '@' not in b","    assert '@' not in b")
open(p,'w',encoding='utf-8').write(s)
print('ok')
