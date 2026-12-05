
# -*- coding: utf-8 -*-
import io, re, shutil, time
P='随机图去环数.md'
bk='logs/backups/随机图去环数.md_pre_tidy_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,bk)
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
log=[]

# 1. odd-$ line
i=1388
assert L[i].count('$')%2==1
old='全-$A$/$全-$B$'
assert L[i].count(old)==1
L[i]=L[i].replace(old,'全-$A$ / 全-$B$')
assert L[i].count('$')%2==0
log.append('1 odd-$ fixed (dollars=%d)'%L[i].count('$'))

# 2. GAP-60 row split + pointer
j=1405; row=L[j]
assert row.startswith('| **GAP-60**') and len(row)==4112 and row.count('|')==6
t=row[2132:]; assert t.startswith('（**R1569-F/G')
newrow=row[:2131].rstrip()+'；逐轮进度见下方「GAP-60 进展登记」 |'
assert newrow.count('|')==4
L[j]=newrow
log.append('2 GAP-60 row %d chars, pipes=%d'%(len(newrow),newrow.count('|')))
bounds=[0, t.find('（**R1569-H 增量**'), t.find('**（R1576 增量）**'), t.find('R1579–R1581 增量'), t.find('R1582-A 增量'), t.find('R1583-A 增量'), len(t)]
assert all(b>=0 for b in bounds), bounds
segs=[t[bounds[k]:bounds[k+1]] for k in range(len(bounds)-1)]
def clean(seg):
    s=seg.strip()
    m=re.match(r'[（(]?\*{0,2}[（(]?\s*(\*{0,2}R[0-9][^：:]{0,24}?增量\*{0,2})\s*[）)]?\*{0,2}\s*[：:]\s*(.*)$', s, re.S)
    if m: lbl=m.group(1).strip().strip('*'); body=m.group(2)
    else: return None, s
    body=body.strip()
    if body.endswith('）。'): body=body[:-2]+'。'
    elif body.endswith('）'): body=body[:-1]
    return lbl, body
bullets=[]
for seg in segs:
    lbl,body=clean(seg)
    if lbl is None: log.append('SEG FALLBACK: '+repr(seg[:60]))
    bullets.append('- **%s**：%s'%(lbl or '未标注', body))
    log.append('   label=%r len_body=%d'%(lbl,len(body)))
k=[i for i,l in enumerate(L) if l.startswith('**（R1569 增量）**')]
assert len(k)==1
k=k[0]
block=['','**GAP-60 进展登记（自 R1569 起；逐轮追加，正文不删，表格行只留指针）**','']
for b in bullets: block.append(b); block.append('')
L[k+1:k+1]=block
log.append('3 progress subsection inserted after line %d (%d bullets)'%(k+1,len(bullets)))

# 3. duplicated prefixes
for rid in ['R1524','R1523','R1522']:
    pat='| %s || %s |'%(rid,rid)
    hits=[i for i,l in enumerate(L) if l.startswith(pat)]
    assert len(hits)==1,(rid,hits)
    L[hits[0]]=L[hits[0]].replace(pat,'| %s |'%rid,1)
    log.append('4 dup prefix fixed: '+rid)

# 4. GAP-44 dedup
hits=[i for i,l in enumerate(L) if l.startswith('| GAP-44 |')]
assert len(hits)==1
r=L[hits[0]]; parts=r.split('| GAP-44 |')
assert len(parts)==3
L[hits[0]]='| GAP-44 |'+parts[2]
log.append('5 GAP-44 dedup: pipes %d->%d'%(r.count('|'),L[hits[0]].count('|')))

# 5. H-bq missing cell
hits=[i for i,l in enumerate(L) if l.startswith('| **H-bq** |')]
assert len(hits)==1 and L[hits[0]].count('|')==3
r=L[hits[0]]
L[hits[0]]=r[:-1]+r'不得把 $\Delta\equiv0$ 当已证引理引用；形状定理路线见 R1580-C（$n\le8$ 已闭合） |'
log.append('6 H-bq cell added, pipes=%d'%L[hits[0]].count('|'))

# 6. appendix D row 3->2 cells
hits=[i for i,l in enumerate(L) if l.startswith('| **R1518-C 的「分量')]
assert len(hits)==1
r=L[hits[0]]; cells=r.split('|')
assert len(cells)==5
L[hits[0]]='|'+cells[1]+'|'+(cells[2].rstrip()+'；**替代**：'+cells[3].strip())+'|'
log.append('7 appendixD row merged, pipes=%d'%L[hits[0]].count('|'))

# 7. raw pipes in math on table rows
def fixmath(frag):
    if '|' not in frag: return frag
    out=re.sub(r'\|([^|$]*?)\|', lambda m:'\\vert '+m.group(1)+'\\vert ', frag)
    if '|' in out: out=out.replace('|','\\vert ')
    return out
cnt=0
for i,l in enumerate(L):
    if not l.startswith('|') or '$' not in l: continue
    parts=l.split('$')
    if len(parts)%2==0: continue
    for pi in range(1,len(parts),2):
        nf=fixmath(parts[pi])
        if nf!=parts[pi]: cnt+=1
        parts[pi]=nf
    nl='$'.join(parts)
    if nl!=l: L[i]=nl
log.append('8 math raw-pipe spans converted: %d'%cnt)
nph=0
for i,l in enumerate(L):
    if '补偿$/|$亏空$|$' in l:
        L[i]=l.replace('补偿$/|$亏空$|$','补偿与亏空之比'); nph+=1
log.append('9 phrase rewrites: %d'%nph)

# 8. ledger rows
BT=chr(96)
hits=[i for i,l in enumerate(L) if l.startswith('| R1583-A |')]
assert len(hits)==1
new=[
 '| R1584-A | R1580-A 分裂恒等式在 $d=5,6$ 的补门（$n=8$、$6$ 图，$6/6$ 零失配）⟹ 只要求 $d-2$ 条虚拟边记账 | '+BT+'COMPUTATIONALLY_VERIFIED｜research/r1584a_split56.py'+BT+' |',
 '| R1585-A | $\\mathrm{corr}:=\\mathrm{TOT}-S_{\\rm both}$ 非形状 no-go（$40$ 个 $d=4$ 样本中 $2$ 反例，$\\mathrm{TOT}$ 不保 $\\Delta$-分量）⟹ 补对重组压残差类路线判死 | '+BT+'COMPUTATIONALLY_VERIFIED｜research/r1585a_corr.py'+BT+' |',
 '| R1586-A | 形状定理多重图基例：$n=4$ 全 $90$、$n=5$ 全 $2850$、$n=6$ 抽 $300$ 多重图零反例 | '+BT+'COMPUTATIONALLY_VERIFIED｜research/r1586a_multibase.py'+BT+' |',
 '| R1587-A | $n=6,m=8$ 穷尽 $6435$ 图形状成立（$3981$ 非平凡）| '+BT+'COMPUTATIONALLY_VERIFIED｜research/r1587a_exh6.py'+BT+' |',
 '| R1588-A | 残差类度记账 $+$ 完整分类：$n=5,6$ 为空、$n=7$ 恰 $12$ 图；形状定理 $n\\le7$ 闭合 | '+BT+'COMPUTATIONALLY_VERIFIED｜research/r1588a_residualcount.py、r1588b_res7.py'+BT+' |',
 '| R1589-A | $n=8$ 残差类恰 $2298$ 图全过（$990$ 非平凡）⟹ 形状定理 $n\\le8$ 闭合 | '+BT+'COMPUTATIONALLY_VERIFIED｜research/r1589a_res8.py'+BT+' |',
]
L[hits[0]+1:hits[0]+1]=new
log.append('10 ledger rows inserted after line %d'%(hits[0]+1))

# 9. A.5 index
n_idx=0
for i,l in enumerate(L):
    if 'R1531–R1583' in l: L[i]=l.replace('R1531–R1583','R1531–R1589'); n_idx+=1
    elif 'R1190–R1583' in l: L[i]=l.replace('R1190–R1583','R1190–R1589'); n_idx+=1
log.append('11 A.5 index updated: %d'%n_idx)

s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
log.append('WRITTEN bytes=%d split=%d'%(len(s.encode('utf-8')),len(L)))
print('\n'.join(log))
