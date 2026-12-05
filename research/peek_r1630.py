import sys,io
sys.stdout.reconfigure(encoding='utf-8')
b=open('research/r1630_text.txt',encoding='utf-8').read().split('\n@@@\n')[0]
i=b.index('加权幂律'); print('[FITS]',b[i-80:i+520]); print()
j=b.index('(v) 隐藏变量'); print('[V]',b[j:j+1450]); print()
k=b.index('(vii)'); print('[VII]',b[k:k+900])