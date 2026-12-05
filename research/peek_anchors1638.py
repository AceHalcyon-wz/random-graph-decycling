import io
sys=__import__('sys')
raw=open('随机图去环数.md','rb').read()
lines=raw.split(b'\n')
def show(i):
    t=lines[i-1].decode('utf-8')
    print(i,len(t));print(t[:600]);print('---')
for i in (1520,1521,1522,2045,2046,2047): show(i)
