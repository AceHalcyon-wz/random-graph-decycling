
import io
src=open('research/r1626g_mode.py',encoding='utf-8').read()
assert 'def run(n, G, seed, swaps=800, outjson=None, nrand=200):' in src
src=src.replace('def run(n, G, seed, swaps=800, outjson=None, nrand=200):',
                'def run(n, G, seed, d=4, swaps=800, outjson=None, nrand=200):')
assert 'rng=Rng(seed); k=2*n//3; m=n-k' in src
src=src.replace('rng=Rng(seed); k=2*n//3; m=n-k','rng=Rng(seed); k=d*n//(2*d-2); m=n-k')
assert 'e=sample_dregular(n,4,rng,swaps)' in src
src=src.replace('e=sample_dregular(n,4,rng,swaps)','e=sample_dregular(n,d,rng,swaps)')
old_main=src[src.index("if __name__=='__main__':"):]
new_main='''if __name__=='__main__':
    n=int(sys.argv[1]); G=int(sys.argv[2]); seed=int(sys.argv[3])
    out=sys.argv[4] if len(sys.argv)>4 else 'logs/r1626g_n%d.json'%n
    d=int(sys.argv[5]) if len(sys.argv)>5 else 4
    run(n,G,seed,d=d,outjson=out)
'''
src=src.replace(old_main,new_main)
open('research/r1627b_mode_d.py','w',encoding='utf-8').write(src)
print('written', len(src))
