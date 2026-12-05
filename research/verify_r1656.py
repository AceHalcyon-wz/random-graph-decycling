import re,sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read(); lines=raw.split(b'\n')
print('bytes',len(raw),'lines',len(lines),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'))
titles=[]
for l in lines:
    s=l.decode('utf-8')
    if s.startswith('**R'):
        m=re.match(r'^\*\*(R\d+)（',s)
        if m: titles.append((m.group(1),len(s),s.count('$'),s.count('|')))
print('titles',len(titles),'uniq',len(set(t[0] for t in titles)))
print('max',max(t[0] for t in titles))
occ=[i+1 for i,l in enumerate(lines) if b'R1656' in l]
print('R1656 occurrences',len(occ),occ)
for i in occ:
    s=lines[i-1].decode('utf-8'); print(' line',i,'len',len(s),'$',s.count('$'),'pipes',s.count('|'))
print('@@@ residue',raw.count(b'@@@'))
print('body control chars', sum(1 for l in lines if re.search(rb'[\x00-\x08\x0b\x0c\x0e-\x1f]',l)))
print('title list', [t[0] for t in titles][:6])