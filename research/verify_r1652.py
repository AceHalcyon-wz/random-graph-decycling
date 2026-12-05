
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read()
txt=raw.decode('utf-8'); lines=txt.split('\n')
print('bytes',len(raw),'lines(bl)',len(raw.split(b'\n')),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'))
t=[(i+1,l) for i,l in enumerate(lines) if re.match(r'^\*\*(R\d+)（',l)]
nums=[int(re.match(r'^\*\*(R(\d+))（',l).group(2)) for i,l in t]
print('titles',len(t),'dup',len(nums)-len(set(nums)),'max',max(nums),'last3',nums[-3:])
hits=[i+1 for i,l in enumerate(lines) if 'R1652' in l]
print('R1652 lines',hits)
for i in hits:
    print('  L%d len=%d dollars=%d pipes=%d'%(i,len(lines[i-1]),lines[i-1].count('$'),lines[i-1].count('|')))
print('residual @@',txt.count('@@'))
hs=[l for l in lines if l.startswith('- **剩余硬步**')][0]
print('hardstep len',len(hs))
b=[l for l in lines if l.startswith('**R1652（')][0]
bad=[hex(ord(c)) for c in b if ord(c)<32]
print('body control',len(bad))
