
import sys,shutil,time
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read(); cr0=raw.count(b'\r'); lf0=raw.count(b'\n')
row=(r'| 2026-10-25 轮次推进 + 整理（本轮） | ① 新增 R1618–R1674（57 条）全部落盘：正文标题、§9.5 台账、附录 A、硬步追加各一处，脚本与日志在 research/ 与 logs/（每轮至少一条机器可复核新陈述）；'
     r'② 本轮落盘 R1674（PF 二阶矩协方差核解剖：$\sum_sN_s\equiv X^{2}$ 的 no-go 引理、四通道 $8$–$10$ 倍相消、核心耗竭 $p_{\mathrm{core}}=0.61\pm0.02$、高统计复核 $C=0.2141\pm0.0030$ 含 $\chi^{2}=4.72/6$）；'
     r'③ 校正 R1674 两处表述（core 通道为空的原因改为 $n=12,15$；$w_k=1/\binom nk=8.0\times10^{-10}$ 于 $n=36$）；'
     r'④ 硬步首项加「R1674 修正：pf 族须改为带符号相消版」标注；'
     r'⑤ 结构审计：正文标题 $90$ 个零重复、§9.5 台账 $58$ 条（R1595–R1674）零重复、附录 A $128$ 条（R1036–R1674）零重复，二者差集 $70$ 条为历史轮次（预期）；占位符与控制字符 $0$、CR 与美元符奇偶不变、LF 2488；'
     r'⑥ 既有 $6$ 处表格列数误报（数学内裸竖线）未改。 |')
assert row.count('|')==3, row.count('|')
assert row.count('$')%2==0, row.count('$')
assert '\n' not in row and '\r' not in row
R=row.encode('utf-8')
lines=raw.split(b'\n')
# append after last non-empty line
k=max(i for i,l in enumerate(lines) if l.strip())
assert lines[k].startswith('| 2026-10-23 压缩整理'.encode('utf-8')), lines[k][:40]
lines.insert(k+1,R)
out=b'\n'.join(lines)
assert out.count(b'\r')==cr0, out.count(b'\r')
assert out.count(b'\n')==lf0+1, (lf0,out.count(b'\n'))
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(MD,'logs/backups/随机图去环数.%s.md'%ts)
open(MD,'wb').write(out)
print('appended',len(raw),'->',len(out),'LF',out.count(b'\n'),'CR',out.count(b'\r'),ts)
