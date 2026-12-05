# -*- coding: utf-8 -*-
import re,sys,json
sys.stdout.reconfigure(encoding='utf-8')
body=open('research/r1699_body.txt',encoding='utf-8').read()
blk=json.load(open('research/r1699_inline.json',encoding='utf-8'))
ledger=blk['ledger'].replace('%BT%',chr(96)); appendix=blk['appendix'].replace('%BT%',chr(96)); append=blk['append']
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s); s=re.sub(r'  +',' ',s); return s.strip()
body=flat(body); ledger=flat(ledger); appendix=flat(appendix); append=flat(append)
for name,s in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    assert '\n' not in s and '\r' not in s, name
    assert '@' not in s, name
    assert s.count('$')%2==0, (name,s.count('$'))
assert body.startswith('**R1699（'), body[:40]
assert ledger.startswith('| R1699 | (A4'), ledger[:30]
assert appendix.startswith('| R1699 | 见正文'), appendix[:30]
assert ledger.count('|')==4, ledger.count('|')
assert appendix.count('|')==4, appendix.count('|')
assert append.startswith('**R1699 推进**'), append[:20]
open('research/r1699_text.txt','w',encoding='utf-8').write('\n@@@\n'.join([body,ledger,appendix,append]))
print('OK body=%d ledger=%d appendix=%d append=%d'%(len(body),len(ledger),len(appendix),len(append)))
