import sys
sys.stdout.reconfigure(encoding='utf-8')
t=open('research/r1637_text.txt',encoding='utf-8').read().split('\n@@@\n')
b=t[0]
import re
for key in ('(ii) **','(iii) **','(iv) **'):
    i=b.find(key); print('---',key);
    print(b[i:i+900].replace(chr(10),' '))
print('=== ledger'); print(t[1]); print('=== appendix'); print(t[2]); print('=== append'); print(t[3])
