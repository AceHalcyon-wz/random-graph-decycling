# collapse_r1628.py : draft -> text (tokens substituted)
import json,re,sys
sys.stdout.reconfigure(encoding='utf-8')
tok=json.load(open('logs/r1628_tok2.json'))
draft=open('research/r1628_draft.md',encoding='utf-8').read()
blocks=draft.split('\n@@@\n')
assert len(blocks)==4,len(blocks)
out=[]
for i,b in enumerate(blocks):
    b=b.strip()
    b=re.sub(r'\s*\n\s*',' ',b)
    b=b.replace('@@BT@@',chr(96))
    used=set(re.findall(r'@([A-Z0-9_]+)@',b))
    missing=[t for t in used if t not in tok]
    assert not missing,('missing tokens',i,sorted(missing))
    for t in used: b=b.replace('@'+t+'@',str(tok[t]))
    assert '@' not in b,('leftover @',i,b[max(0,b.find('@')-40):b.find('@')+40])
    assert b.count('$')%2==0,('odd $',i,b.count('$'))
    assert '\n' not in b and '\r' not in b
    out.append(b)
open('research/r1628_text.txt','w',encoding='utf-8').write('\n@@@\n'.join(out))
print('blocks chars:',[len(x) for x in out])
print('total',sum(len(x) for x in out))
print('pipes ledger/appendix:',out[1].count('|'),out[2].count('|'))
