
p='research/r1627_draft.md'
s=open(p,encoding='utf-8').read()
before=s.count('「静态编码 $+$ 动态过滤」')
s=s.replace('「静态编码 $+$ 动态过滤」','「静态编码」与「动态过滤」')
open(p,'w',encoding='utf-8').write(s)
print('replaced',before)
for i,b in enumerate(s.split('\n@@@\n')):
    print('block',i,'chars',len(b.strip()),'dollars',b.count('$'))
