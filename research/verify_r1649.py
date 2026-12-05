
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read()
txt=raw.decode('utf-8'); lines=txt.split('\n')
print('bytes',len(raw),'lines(bl)',len(raw.split(b'\n')),'lines(txt)',len(lines),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'))
t=[(i+1,l) for i,l in enumerate(lines) if re.match(r'^\*\*(R\d+)（',l)]
nums=[int(re.match(r'^\*\*(R(\d+))（',l).group(2)) for i,l in t]
print('titles',len(t),'dup',len(nums)-len(set(nums)),'max',max(nums))
print('last3',[(i+1,n) for (i,l),n in zip(t[-3:],nums[-3:])])
hits=[i+1 for i,l in enumerate(lines) if 'R1649' in l]
print('R1649 lines',hits)
for i in hits:
    print('  L%d len=%d dollars=%d pipes=%d'%(i,len(lines[i-1]),lines[i-1].count('$'),lines[i-1].count('|')))
    print('   head:',lines[i-1][:150])
print('residual @@',txt.count('@@'))
print('hardstep len',len([l for l in lines if l.startswith('- **剩余硬步**')][0]))
# control chars in R1649 body
b=[l for l in lines if l.startswith('**R1649（')][0]
bad=[hex(ord(c)) for c in b if ord(c)<32]
print('body control chars',bad[:5], 'count',len(bad))
print('bullet anchors', [(i+1,lines[i][:40]) for i,l in enumerate(lines) if l.startswith('| R1648 | 见正文') or l.startswith('| R1649 | 见正文') or l.startswith('| R1649 | (A4')])
