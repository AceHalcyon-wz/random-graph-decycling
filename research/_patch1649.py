
import sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/gen_r1649.py'
L=open(p,encoding='utf-8').read().split('\n')
BT=chr(96)
i_led=[i for i,l in enumerate(L) if l.startswith("ledger=(r'''")][0]
i_app=[i for i,l in enumerate(L) if l.startswith("appendix=(r'''")][0]
assert i_led<i_app
ledger=("ledger=(r'''| R1649 | (A4) 简单化因子的显式闭式：Bayes 分解 $R_n=\\mathbb P(\\mathrm{simple}\\mid\\mathrm{noBB})/\\mathbb P(\\mathrm{simple})$ 给 $R_\\infty=\\exp(\\lambda_{\\mathrm{CM}}-\\lambda_{\\mathrm{cond}})$，其中 $\\lambda_{\\mathrm{CM}}\\to(d^2-1)/4$、$\\lambda_{\\mathrm{cond}}$ 由条件测度三条精确边际 $r_s,r_{aa},r_{ab}$（来自 $Z(N,s)=\\frac{(N-s)!}{(N-2s)!}(N-2s-1)!!$）展开成 self/AA/AB 三项闭式；得 $R_\\infty(4)=e^{3/16}=1.206230$、$R_\\infty(3)=e^{2/9}=1.248849$，与实测 $R_n$（$1.18874$/$1.26361$）在 $1\\sigma$ 内一致且有限 $n$ 残差随 $n$ 收小；$d\\ge5$ 起 $\\lambda_{\\mathrm{cond}}>\\lambda_{\\mathrm{CM}}$ 导致 **$R_\\infty<1$**（$d=5$ 为 $e^{-0.24}=0.786628$、$d=6$ 为 $0.329193$）——可检验的符号预言 | "+BT+"COMPUTATIONALLY_VERIFIED"+BT+" ｜ research/r1720_Rinf.py、research/r1721_Rclosed.py |''')")
appendix=("appendix=(r'''| R1649 | 见正文（简单化因子闭式 + 条件测度边际比 + $d\\ge5$ 符号翻转预言） | "+BT+"COMPUTATIONALLY_VERIFIED"+BT+" ｜ research/r1720_Rinf.py、research/r1721_Rclosed.py |''')")
L[i_led]=ledger; L[i_app]=appendix
open(p,'w',encoding='utf-8').write('\n'.join(L))
print('patched lines',i_led+1,i_app+1)
