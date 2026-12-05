# patch_r1627cpf.py : fix the weighted/unweighted mismatch in R1627
import shutil,sys,time
sys.stdout.reconfigure(encoding='utf-8')
DOC='随机图去环数.md'
raw=open(DOC,'rb').read()
old1="$14$ 点加权 $C_{\mathrm{pf}}=0.1991\pm0.0018$（$\chi^2=42.2/13$），分窗 $n\le39$：0.2001（10 点）对 $n\ge42$：0.1965（4 点）".encode()
new1="$14$ 点加权 $C_{\mathrm{pf}}=0.2033\pm0.0018$（$\chi^2=42.2/13$；未加权均值 $0.1991$），分窗 $n\le39$：$0.2042\pm0.0019$（10 点）对 $n\ge42$：$0.1961\pm0.0054$（4 点）".encode()
old2="$C_{\mathrm{pf}}=0.1991\pm0.0018$，$14$ 点 $\chi^2=42.2/13$".encode()
new2="$C_{\mathrm{pf}}=0.2033\pm0.0018$，$14$ 点 $\chi^2=42.2/13$（未加权均值 $0.1991$）".encode()
print('hits',raw.count(old1),raw.count(old2))
assert raw.count(old1)==1 and raw.count(old2)==1
out=raw.replace(old1,new1).replace(old2,new2)
assert out.count(b'\r')==raw.count(b'\r')
assert out.count(b'\n')==raw.count(b'\n')
assert b'\r' not in new1 and b'\r' not in new2
stamp=time.strftime('%Y%m%d_%H%M%S')
bak='logs/backups/随机图去环数.%s.md'%stamp
shutil.copy2(DOC,bak)
open(DOC,'wb').write(out)
print('patched, bytes %d -> %d, backup %s'%(len(raw),len(out),bak))
