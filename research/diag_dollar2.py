
import sys
sys.stdout.reconfigure(encoding='utf-8')
draft=open('research/r1627_draft.md',encoding='utf-8').read()
for bi,b in enumerate(draft.split('\n@@@\n')):
    if b.count('$')%2==0: continue
    print('block',bi,'odd dollars',b.count('$'))
    lo,hi=0,len(b)
    while hi-lo>1:
        mid=(lo+hi)//2
        if b[lo:mid].count('$')%2==1:
            hi=mid
        else:
            lo=mid
    print('stray $ at char',lo)
    print('context:',repr(b[max(0,lo-120):lo+120]))
