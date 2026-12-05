
import sys
sys.stdout.reconfigure(encoding='utf-8')
draft=open('research/r1627_draft.md',encoding='utf-8').read()
b=draft.split('\n@@@\n')[0]
parts=b.split('$')
print('parts',len(parts))
for i in range(1,len(parts),2):
    seg=parts[i]
    if len(seg)>45 or '，' in seg or '（' in seg or '。' in seg:
        print('--- math seg',i,'len',len(seg),':',seg[:160],'|| prev:',parts[i-1][-60:])
