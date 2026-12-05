import json, re, sys
sys.stdout.reconfigure(encoding='utf-8')
T=json.load(open('logs/r1648_tok.json'))
def fx(x,p=4): return ('%.'+str(p)+'f')%x
v4=T['VALD4']; v3=T['VALD3']; v567=T['VALD567']; nc=T['NULLCORR']; dep=T['DEPTH']
VALD4='$G=%s$，实测／闭式比值：$E$ 层 $%s$–$%s$、$\mathrm{sd}$ 层 $%s$–$%s$（例：$n=24$ 闭式 $%s/%s$ 对实测 $%s/%s$）'%(
  '/'.join(str(x['G']) for x in v4), fx(min(x['rE'] for x in v4)), fx(max(x['rE'] for x in v4)),
  fx(min(x['rSD'] for x in v4)), fx(max(x['rSD'] for x in v4)),
  fx(v4[0]['exactE']), fx(v4[0]['exactSD']), fx(v4[0]['measE']), fx(v4[0]['measSD']))
VALD3='十六个文件（$n=16$–$40$、$G=4$–$1200$）：$E$ 层 $%s$–$%s$、$\mathrm{sd}$ 层 $%s$–$%s$（$G\le4$ 的三个噪声文件落在低端）'%(
  fx(min(x['rE'] for x in v3)), fx(max(x['rE'] for x in v3)), fx(min(x['rSD'] for x in v3)), fx(max(x['rSD'] for x in v3)))
VALD567='$E$ 比值 $%s$，$\mathrm{sd}$ 比值 $%s$'%('/'.join(fx(x['rE']) for x in v567), '/'.join(fx(x['rSD']) for x in v567))
NULLTAB='$\mathrm{corr}(T_3,\mu_e)=%s$（$n/G=%s$；对应抽样底 $1/\sqrt G=%s$）'%(
  '/'.join('%+0.4f'%x['corr'] for x in nc), '/'.join('%d/%d'%(x['n'],x['G']) for x in nc), '/'.join(fx(x['floor'],3) for x in nc))
DEPTHTAB='$d=3$–$12$：$α=%s$；$(\mathbb E X-k)/n=%s$；$\operatorname{Var}X/n=%s$；$c_d=%s$'%(
  '/'.join(fx(x['a'],5) for x in dep), '/'.join(fx(x['Ekn'],5) for x in dep),
  '/'.join(fx(x['Vn'],5) for x in dep), '/'.join(fx(x['cd'],4) for x in dep))
tot=json.load(open('logs/r1649_totals.json'))
EXTRA=''
if 'd4n51' in tot and tot['d4n51']['G']>=16:
    r=tot['d4n51']; w=r['within']
    EXTRA+='（补充：$d=4$、$n=%d$（$G=%d$）图内过滤层系数 $%+0.4f\pm%0.4f$、净层 $%+0.4f$。）'%(r['n'],r['G'],w['p']['b3'][0],w['p']['b3'][1],w['Xpf']['b3tot'][0])
if 'd3n36' in tot and tot['d3n36']['G']>=40:
    r=tot['d3n36']; w=r['within']
    EXTRA+='（$d=3$、$n=%d$（$G=%d$）：图内净层 $%+0.4f$、过滤层 $%+0.4f$。）'%(r['n'],r['G'],w['Xpf']['b3tot'][0],w['p']['b3'][0])
TOK=dict(VALD4=VALD4,VALD3=VALD3,VALD567=VALD567,NULLTAB=NULLTAB,DEPTHTAB=DEPTHTAB,EXTRA=EXTRA)
raw=open('research/r1637_tmpl.txt',encoding='utf-8').read().split('\n@@@\n')
assert len(raw)==4, len(raw)
out=[]
for b in raw:
    b=re.sub(r'\s*\n\s*',' ',b).strip()
    for k,v in TOK.items(): b=b.replace('@'+k+'@',v)
    b=b.replace('@@BT@@',chr(96))
    assert '@' not in b, [w for w in b.split() if '@' in w][:5]
    assert b.count('$')%2==0, (len(out), b.count('$'))
    assert '\r' not in b and '\n' not in b
    out.append(b)
assert out[0].startswith('**R1637（')
for i in (1,2): assert out[i].count('|')==4, (i,out[i].count('|'))
open('research/r1637_text.txt','w',encoding='utf-8').write('\n@@@\n'.join(out))
print('lens',[len(x) for x in out])
print('EXTRA',EXTRA[:120] if EXTRA else '(none)')
print(out[0][:200])
