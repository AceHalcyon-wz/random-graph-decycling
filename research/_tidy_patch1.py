
# -*- coding: utf-8 -*-
import io, re, shutil, time
P='随机图去环数.md'
bk='logs/backups/随机图去环数.md_pre_tidy_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,bk)
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
log=[]

# --- 1. odd-$ line 1389 ---
i=1388
assert L[i].count('$')%2==1, L[i].count('$')
old='全-$A$/$全-$B$'
assert L[i].count(old)==1
L[i]=L[i].replace(old,'全-$A$ / 全-$B$')
assert L[i].count('$')%2==0
log.append('odd-$ fixed: line 1389 dollars=%d'%L[i].count('$'))

# --- 2. GAP-60 row split ---
j=1405
row=L[j]
assert row.startswith('| **GAP-60**') and len(row)==4112 and row.count('|')==6
t=row[2132:]
assert t.startswith('（**R1569-F/G')
L[j]=row[:2132]
assert L[j].count('|')==4
log.append('GAP-60 row truncated to %d chars, pipes=%d'%(len(L[j]),L[j].count('|')))

# segments
bounds=[0, t.find('（**R1569-H 增量**'), t.find('**（R1576 增量）**'), t.find('R1579–R1581 增量'), t.find('R1582-A 增量'), t.find('R1583-A 增量'), len(t)]
assert all(b>=0 for b in bounds), bounds
segs=[t[bounds[k]:bounds[k+1]] for k in range(len(bounds)-1)]
def clean(seg):
    s=seg.strip()
    # drop leading bracket/bold noise before id
    s=re.sub(r'^[（(]?\*{0,2}[（(]?\s*','',s)
    # normalise marker: R....增量 ... : body
    m=re.match(r'(R[\w\-–\s]*?增量)\s*[）)]?\*{0,2}\s*[：:]\s*(.*)$', s, re.S)
    if m:
        lbl=m.group(1).strip(); body=m.group(2)
    else:
        lbl='?'; body=s
    body=body.strip()
    if body.endswith('）。'): body=body[:-2]+'。'
    elif body.endswith('）'): body=body[:-1]
    return lbl, body
bullets=[]
for seg in segs:
    lbl,body=clean(seg)
    bullets.append('- **'+lbl+'**：'+body)
    log.append('seg label: '+lbl)
# insert after the note line '**（R1569 增量）**'
k=[i for i,l in enumerate(L) if l.startswith('**（R1569 增量）**')]
assert len(k)==1, k
k=k[0]
block=['','**GAP-60 进展登记（自 R1569 起；逐轮追加，正文不删，表格行只留指针）**','']
for b in bullets:
    block.append(b); block.append('')
L[k+1:k+1]=block
log.append('inserted progress subsection with %d bullets after line %d'%(len(bullets),k+1))

# --- 3. duplicated prefixes ---
for rid in ['R1524','R1523','R1522']:
    pat='| %s || %s |'%(rid,rid)
    hits=[i for i,l in enumerate(L) if l.startswith(pat)]
    assert len(hits)==1,(rid,hits)
    L[hits[0]]=L[hits[0]].replace(pat,'| %s |'%rid,1)
    log.append('dup prefix fixed: '+rid)

# --- 4. GAP-44 duplicated row content ---
marker='| GAP-44 | 删除-收缩逐边归纳 | **uniform 系数级判死**；一般权重值级转 GAP-47'
hits=[i for i,l in enumerate(L) if l.startswith(marker)]
assert len(hits)==1
r=L[hits[0]]
assert (marker+' || '+marker) in r
L[hits[0]]=r.replace(marker+' || '+marker, marker,1)
log.append('GAP-44 dedup: pipes %d -> %d'%(r.count('|'),L[hits[0]].count('|')))

# --- 5. H-bq missing cell ---
hits=[i for i,l in enumerate(L) if l.startswith('| **H-bq** |')]
assert len(hits)==1 and L[hits[0]].count('|')==3
r=L[hits[0]]
L[hits[0]]=r[:-1]+'不得把 $\Delta\equiv0$ 当已证引理引用；形状定理路线见 R1580-C（$n\le8$ 已闭合） |'
log.append('H-bq cell added: pipes=%d'%L[hits[0]].count('|'))

# --- 6. appendix D row 3 cells -> 2 ---
hits=[i for i,l in enumerate(L) if l.startswith('| **R1518-C 的「分量')]
assert len(hits)==1
r=L[hits[0]]
cells=r.split('|')
assert len(cells)==5, len(cells)
new='|'+cells[1]+'|'+(cells[2].rstrip()+'；**替代**：'+cells[3].strip())+'|'
L[hits[0]]=new
log.append('appendixD row merged: pipes %d -> %d'%(r.count('|'),new.count('|')))

# --- 7. raw pipes inside math on table rows ---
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
log.append('math raw-pipe spans converted: %d'%cnt)
# special phrase
for i,l in enumerate(L):
    if '补偿$/|$亏空$|$' in l or '补偿$|$亏空' in l:
        L[i]=l.replace('补偿$/|$亏空$|$','补偿与亏空之比').replace('补偿$|$亏空$|$','补偿与亏空之比')
        log.append('phrase rewritten at line %d'%(i+1))

# --- 8. ledger rows R1584-A..R1589-A ---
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
log.append('ledger rows inserted after %d'%(hits[0]+1))

# --- 9. A.5 index update ---
n_idx=0
for i,l in enumerate(L):
    if 'R1531–R1583' in l:
        L[i]=l.replace('R1531–R1583','R1531–R1589'); n_idx+=1
    elif 'R1190–R1583' in l:
        L[i]=l.replace('R1190–R1583','R1190–R1589'); n_idx+=1
log.append('A.5 index lines updated: %d'%n_idx)

# --- write ---
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
log.append('written bytes=%d split=%d'%(len(s.encode('utf-8')),len(L)))
print('\n'.join(log))
