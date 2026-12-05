
# -*- coding: utf-8 -*-
import io, re, glob, collections
P='随机图去环数.md'
cur=io.open(P,'r',encoding='utf-8',newline='').read()
bks=sorted(glob.glob('logs/backups/随机图去环数.md_pre_tidy3_*.md')) or sorted(glob.glob('logs/backups/随机图去环数.md_pre_tidy4_*.md'))
print('backups',bks[:3])
base=io.open(bks[0],'r',encoding='utf-8',newline='').read() if bks else ''
def rids(s):
    return set(re.findall(r'R\d{3,4}(?:-[A-Za-z]+)*', s))
A=rids(base); B=rids(cur)
lost=sorted(A-B); new=sorted(B-A)
print('base rids',len(A),'cur rids',len(B),'lost',len(lost),'new',len(new))
print('lost sample',lost[:30])
# table column consistency
L=cur.split(chr(10))
bad=[]; header=None; ncol=None
for i,l in enumerate(L):
    if l.startswith('|'):
        n=l.count('|')
        if set(l.replace('|','').replace(' ',''))<=set('-') and l.strip():  # separator
            continue
        if header is None:
            header=n; ncol=n
        elif n!=ncol and i>0:
            prev=L[i-1]
            if prev.startswith('|'): bad.append((i+1,n,ncol,l[:60]))
    else:
        header=None; ncol=None
print('table mismatches',len(bad),bad[:6])
# long lines
longs=[(i+1,len(l)) for i,l in enumerate(L) if len(l)>1200]
print('long>1200',longs[:10])
# references
for pat in ['A.5','分区索引','GAP-60 进展登记','审稿结论（R']:
    print(pat,'count',cur.count(pat))
print('ledger 见正文',cur.count('| 见正文 |'))
