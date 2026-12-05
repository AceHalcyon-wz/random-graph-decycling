import shutil,sys,time
sys.stdout.reconfigure(encoding='utf-8')
DOC=[p for p in __import__('glob').glob('*.md') if p.startswith('随机图')][0]
raw=open(DOC,'rb').read()
old='**R1629((A4) 四因子相干解剖：'.encode()
new='**R1629（(A4) 四因子相干解剖：'.encode()
assert raw.count(old)==1, raw.count(old)
out=raw.replace(old,new)
assert out.count(b'\r')==raw.count(b'\r') and out.count(b'\n')==raw.count(b'\n')
bak='logs/backups/随机图去环数.%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(DOC,bak)
open(DOC,'wb').write(out)
print('patched',len(raw),'->',len(out),'backup',bak)
