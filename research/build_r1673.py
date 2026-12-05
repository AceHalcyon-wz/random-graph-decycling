# -*- coding: utf-8 -*-
import json,sys
sys.stdout.reconfigure(encoding='utf-8')
d=json.load(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1673_blocks.json',encoding='utf-8'))
BT=chr(96)
blocks=[d[k].replace('%BT%',BT) for k in ('body','ledger','appendix','append')]
body,ledger,appendix,append=blocks
assert body.startswith('**R1673（'), body[:20]
for name,b in zip(('body','ledger','appendix','append'),blocks):
    assert '\n' not in b and '\r' not in b and '\t' not in b, name
    assert '@' not in b, name
    assert b.count('$')%2==0, (name,b.count('$'))
assert ledger.count('|')==4, ledger.count('|')
assert appendix.count('|')==4, appendix.count('|')
assert BT in ledger and BT in appendix and BT not in body and BT not in append
txt='\n@@@\n'.join(blocks)
open(r'D:/Users/15272/Desktop/AI4MATH/research/r1673_text.txt','w',encoding='utf-8',newline='').write(txt)
print('OK lens',[len(b) for b in blocks],'txt',len(txt))
