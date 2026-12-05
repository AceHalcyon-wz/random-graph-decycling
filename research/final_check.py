
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read(); txt=raw.decode('utf-8'); lines=txt.split('\n')
print('bytes',len(raw),'LF',raw.count(b'\n'),'CR',raw.count(b'\r'),'tabs',txt.count('\t'))
print('global $ count',txt.count('$'),'even',txt.count('$')%2==0)
ctrl=[(i,ord(c)) for i,c in enumerate(txt) if ord(c)<32 and c not in '\n\r\t']
print('ctrl',len(ctrl),'@@@',txt.count('@@@'),'@@',txt.count('@@'))
titles=re.findall(r'^\*\*(R\d+)（',txt,re.M)
print('titles',len(titles),'dups',len(titles)-len(set(titles)))
led=[l for l in lines if re.match(r'^\| R\d+ \| \(A4',l)]
app=[l for l in lines if re.match(r'^\| R\d+ \| 见正文',l)]
print('ledger rows',len(led),'appendix rows',len(app))
print('R1674 count',txt.count('R1674'))
print('gov last row starts', [l[:26] for l in lines if l.startswith('| 2026-10-25')])
# 4 key R1674 lines exist
for tag,pat in [('body','**R1674（'),('ledger','| R1674 | (A4'),('appendix','| R1674 | 见正文')]:
    print(tag,[i+1 for i,l in enumerate(lines) if l.startswith(pat)])
print('hardstep len',len([l for l in lines if l.startswith('- **剩余硬步**')][0]))
