
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read(); txt=raw.decode('utf-8'); lines=txt.split('\n')
print('bytes',len(raw),'LF',raw.count(b'\n'),'CR',raw.count(b'\r'),'lines',len(lines))
titles=[(i+1,re.match(r'^\*\*(R\d+)（',l).group(1)) for i,l in enumerate(lines) if re.match(r'^\*\*(R\d+)（',l)]
nums=[int(t[1][1:]) for t in titles]
print('body titles',len(titles),'first',titles[0],'last',titles[-1])
print('descending?',all(nums[i]>nums[i+1] for i in range(len(nums)-1)))
led=[(i+1,re.match(r'^\|\s*(R\d+)\s*\|',l).group(1)) for i,l in enumerate(lines) if re.match(r'^\|\s*R\d+\s*\|\s*\(A4',l)]
app=[(i+1,re.match(r'^\|\s*(R\d+)\s*\|',l).group(1)) for i,l in enumerate(lines) if re.match(r'^\|\s*R\d+\s*\|\s*见正文',l)]
print('ledger rows',len(led),'first',led[0],'last',led[-1])
print('appendix rows',len(app),'first',app[0],'last',app[-1])
ln=set(x[1] for x in led); an=set(x[1] for x in app)
print('led dup',len(led)-len(ln),'app dup',len(app)-len(an))
print('in ledger not appendix',sorted(ln-an)[:10],len(ln-an))
print('in appendix not ledger',sorted(an-ln)[:10],len(an-ln))
# check R1674 presence in all four places
for tag,pat in [('body','**R1674（'),('ledger','| R1674 | (A4'),('appendix','| R1674 | 见正文')]:
    print(tag,[i+1 for i,l in enumerate(lines) if l.startswith(pat)])
print('R1675 mention',txt.count('R1675'))
# control chars
ctrl=[(i,ord(c)) for i,c in enumerate(txt) if ord(c)<32 and c not in '\n\r\t']
print('ctrl',len(ctrl))
# section headers count
secs=[l for l in lines if l.startswith('## ')]
print('sections',len(secs))
