# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=r'''@@BODY@@'''
ledger=r'''@@LEDGER@@'''
appendix=r'''@@APPENDIX@@'''
append=r'''@@APPEND@@'''
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s.strip())
    return s
blocks=[flat(body),flat(ledger),flat(appendix),flat(append)]
names=['body','ledger','appendix','append']
for n,b in zip(names,blocks):
    assert '\n' not in b and '\r' not in b, n
    assert '@' not in b, (n,'at')
    assert '%BT%' not in b or n in ('ledger','appendix'), n
body_,ledger_,appendix_,append_=blocks
assert body_.startswith('**R1667（'), body_[:40]
assert append_.startswith('（R1667'), append_[:40]
assert body_.count('$')%2==0, body_.count('$')
assert ledger_.count('|')==4, ledger_.count('|')
assert appendix_.count('|')==4, appendix_.count('|')
out=('\n'+chr(64)*3+'\n').join(blocks)
out=out.replace('%BT%',chr(96))
open(r'D:/Users/15272/Desktop/AI4MATH/research/r1667_text.txt','w',encoding='utf-8',newline='').write(out)
print('blocks',[len(b) for b in blocks])
print('dollars',[b.count('$') for b in blocks])