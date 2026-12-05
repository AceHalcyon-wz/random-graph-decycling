import shutil,time,sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
note=open(r'D:/Users/15272/Desktop/AI4MATH/research/patch_note.txt',encoding='utf-8').read().strip()
b=open(MD,'rb').read()
lines=b.split(b'\n')
idx=[i for i,l in enumerate(lines) if l.startswith('**R1653（'.encode('utf-8'))]
assert len(idx)==1, idx
i=idx[0]
t=lines[i].decode('utf-8')
anchor=' (i) 动机：'
assert t.count(anchor)==1, t.count(anchor)
t2=t.replace(anchor,' '+note+'(i) 动机：',1)
print('old len',len(t),'new len',len(t2),'$ parity old/new',t.count('$'),t2.count('$'))
lines[i]=t2.encode('utf-8')
out=b'\n'.join(lines)
assert out.count(b'\r')==b.count(b'\r') and out.count(b'\n')==b.count(b'\n')
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(MD,'logs/backups/随机图去环数.%s.md'%ts)
open(MD,'wb').write(out)
print('PATCHED',len(b),'->',len(out),'backup',ts)