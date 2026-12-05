
import json,re,sys
sys.stdout.reconfigure(encoding='utf-8')
tok=json.load(open('logs/r1627_tok.json'))['T']
draft=open('research/r1627_draft.md',encoding='utf-8').read()
b=draft.split('\n@@@\n')[0].strip()
b=re.sub(r'\s*\n\s*',' ',b)
b=b.replace('@@BT@@',chr(96))
used=set(re.findall(r'@([A-Z0-9_]+)@',b))
for t in used: b=b.replace('@'+t+'@',str(tok[t]))
parts=b.split('$')
print('parts',len(parts),'dollars',b.count('$'))
bad=0
for i in range(1,len(parts),2):
    seg=parts[i]
    if len(seg)>45 or '，' in seg or '（' in seg or '。' in seg or '；' in seg:
        print('--- seg',i,'len',len(seg),':',seg[:120],'|| prev tail:',parts[i-1][-40:])
        bad+=1
        if bad>8: break
