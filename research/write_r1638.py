import shutil,time,sys,os
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
TXT=r'D:/Users/15272/Desktop/AI4MATH/research/r1638_text.txt'
raw=open(MD,'rb').read()
blocks=open(TXT,encoding='utf-8').read().split('\n@@@\n')
assert len(blocks)==4, len(blocks)
body,ledger,appendix,append=[b.strip() for b in blocks]
for b in (body,ledger,appendix,append):
    assert b'\r' if False else True
lines=raw.split(b'\n')
def find(prefix):
    p=prefix.encode('utf-8')
    idx=[i for i,l in enumerate(lines) if l.startswith(p)]
    assert len(idx)==1, (prefix,len(idx))
    return idx[0]
i_body=find('**R1637（')
i_led=find('| R1637 | (A4)')
i_app=find('| R1637 | 见正文')
i_hard=find('- **剩余硬步**')
print('anchors',i_body+1,i_led+1,i_app+1,i_hard+1)
cr0=raw.count(b'\r'); lf0=raw.count(b'\n')
ops=[(i_app,appendix),(i_led,ledger),(i_body,body)]
for i,txt in ops:
    lines.insert(i+1, txt.encode('utf-8'))
lines[i_hard]=lines[i_hard]+append.encode('utf-8')
out=b'\n'.join(lines)
assert out.count(b'\r')==cr0, ('CR changed',cr0,out.count(b'\r'))
assert out.count(b'\n')==lf0+3, ('LF',lf0,out.count(b'\n'))
ts=time.strftime('%Y%m%d_%H%M%S')
os.makedirs('logs/backups',exist_ok=True)
shutil.copy2(MD,'logs/backups/随机图去环数.%s.md'%ts)
open(MD,'wb').write(out)
print('WROTE',len(raw),'->',len(out),'backup',ts)
