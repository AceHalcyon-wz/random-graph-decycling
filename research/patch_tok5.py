
# fix token defs: NRANGE*/NRANG3W carry the 'n=' prefix
p='research/r1627_tokens.py'
s=open(p,encoding='utf-8').read()
s=s.replace("T['NRANGE4']='$%d$\u2013$%d$'%(min(k[1] for k in d4),max(k[1] for k in d4))",
            "T['NRANGE4']='$n=%d$\u2013$%d$'%(min(k[1] for k in d4),max(k[1] for k in d4))")
s=s.replace("T['NRANGE3']='$%d$\u2013$%d$'%(min(k[1] for k in d3),max(k[1] for k in d3))",
            "T['NRANGE3']='$n=%d$\u2013$%d$'%(min(k[1] for k in d3),max(k[1] for k in d3))")
s=s.replace("T['NRANG3W']='$%d$\u2013$%d$'%(min(k[1] for k in d3w),max(k[1] for k in d3w))",
            "T['NRANG3W']='$n=%d$\u2013$%d$'%(min(k[1] for k in d3w),max(k[1] for k in d3w))")
open(p,'w',encoding='utf-8').write(s)
# fix draft: drop the "$n=" wrapper before NRANGE4
d='research/r1627_draft.md'
t=open(d,encoding='utf-8').read()
n=t.count('$n=@NRANGE4@')
t=t.replace('$n=@NRANGE4@','@NRANGE4@')
open(d,'w',encoding='utf-8').write(t)
print('draft fix',n)
