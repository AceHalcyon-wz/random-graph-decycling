import sys
sys.stdout.reconfigure(encoding='utf-8')
L=open('随机图去环数.md','rb').read().split(b'\n')
for i,l in enumerate(L):
    t=l.decode('utf-8')
    j=0
    while True:
        j=t.find('0.1991',j)
        if j<0: break
        print('line %d: ...%s...'%(i+1,t[max(0,j-180):j+120]))
        print()
        j+=6
