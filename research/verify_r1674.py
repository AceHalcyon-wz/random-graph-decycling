# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
txt=raw.decode('utf-8')
print('bytes',len(raw),'LF',raw.count(b'\n'),'CR',raw.count(b'\r'))
print('R1674 count',txt.count('R1674'),'@@@',txt.count('@@@'),'@@',txt.count('@@'))
lines=txt.split('\n')
body=[l for l in lines if l.startswith('**R1674（')]
print('body rows',len(body),'len',len(body[0]) if body else 0,'$',body[0].count('$') if body else 0)
titles=re.findall(r'^\*\*(R\d+)（',txt,re.M)
print('titles',len(titles),'dups',len(titles)-len(set(titles)),'first',titles[0],'last',titles[-1])
led=[l for l in lines if l.startswith('| R1674 | (A4')]
app=[l for l in lines if l.startswith('| R1674 | 见正文')]
print('ledger',len(led),'pipes',led[0].count('|'),'len',len(led[0]))
print('appendix',len(app),'pipes',app[0].count('|'),'len',len(app[0]))
hi=[l for l in lines if l.startswith('- **剩余硬步**')][0]
print('hardstep len',len(hi),'tail',hi[-120:])
ctrl=[(i,ord(c)) for i,c in enumerate(txt) if ord(c)<32 and c not in '\n\r\t']
print('ctrl',len(ctrl))
# order checks
n=len(lines)
print('body line',[i+1 for i,l in enumerate(lines) if l.startswith('**R1674（')])
print('ledger line',[i+1 for i,l in enumerate(lines) if l.startswith('| R1674 | (A4')])
print('appendix line',[i+1 for i,l in enumerate(lines) if l.startswith('| R1674 | 见正文')])
