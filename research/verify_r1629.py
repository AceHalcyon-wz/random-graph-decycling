import re,sys,glob
sys.stdout.reconfigure(encoding='utf-8')
doc=[p for p in glob.glob('*.md') if p.startswith('随机图')][0]
raw=open(doc,'rb').read(); L=raw.split(b'\n'); txt=[l.decode('utf-8') for l in L]
print('bytes',len(raw),'lines',len(L),'CR',raw.count(b'\r'))
for i,l in enumerate(txt):
    if l.startswith('**R1629（'):
        print('body at',i+1,'len',len(l)); print('  head:',l[:150]); print('  tail:',l[-150:])
    if l.startswith('| R1629 |'):
        print('table row at',i+1,'len',len(l),'pipes',l.count('|')); print('  ',l[:120],'...',l[-90:])
ids=re.findall(r'^\*\*(R\d+)（','\n'.join(txt),flags=re.M)
print('R ids',len(ids),'unique',len(set(ids)),'max',max(int(x[1:]) for x in ids))
print('R1629 occurrences',raw.count(b'R1629'))
print('@@ residue',raw.count(b'@@'),'AT-token residue',len(re.findall(rb'@[A-Z0-9_]{3,}@',raw)))
print('hardstep len',len(txt[1062]))
print('hardstep tail:',txt[1062][-260:])
