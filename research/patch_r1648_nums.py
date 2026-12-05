
import sys
sys.stdout.reconfigure(encoding='utf-8')
P='随机图去环数.md'
raw=open(P,'rb').read(); L=raw.decode('utf-8').split('\n')
n0=len(raw); cr0=raw.count(b'\r'); lf0=raw.count(b'\n')
B=chr(92)
reps=[
 ('0.287679','0.287682'),
 ('1.1875'+B+'pm0.0136','1.1887'+B+'pm0.0139'),
 ('1.2630'+B+'pm0.0092','1.2636'+B+'pm0.0083'),
]
for old,new in reps:
    tot=sum(l.count(old) for l in L)
    print('repl %r -> %r : %d occ'%(old,new,tot))
    assert tot>0, old
    L=[l.replace(old,new) for l in L]
out='\n'.join(L).encode('utf-8')
assert out.count(b'\r')==cr0 and out.count(b'\n')==lf0
for i in (1062,1134,1144,1543):
    assert L[i].count('$')%2==0, (i,L[i].count('$'))
open(P,'wb').write(out)
print('patched bytes %d -> %d ; CR %d ; LF %d'%(n0,len(out),out.count(b'\r'),out.count(b'\n')))
