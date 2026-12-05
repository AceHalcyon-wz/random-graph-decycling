
import io
hp='D:/Users/15272/Desktop/AI4MATH/research/HANDOFF.md'
s=io.open(hp,encoding='utf-8').read()
print('HANDOFF bytes',len(s.encode('utf-8')),'lines',s.count(chr(10))+1)
print('--- head ---')
print(chr(10).join(s.split(chr(10))[:8]))
# append pointer to freeze manifest
fp='D:/Users/15272/Desktop/AI4MATH/logs/FREEZE_20261025_1632.md'
t=io.open(fp,encoding='utf-8').read()
if 'HANDOFF' not in t:
    add=chr(10)+'- 交接笔记（给下一个 agent）：research/HANDOFF.md（第 171 轮，2026-10-25，含 (A) 引理精确陈述、(B) 归约、锚点与流水线）'+chr(10)+'- 旧交接归档：logs/backups/HANDOFF_old_20261025.md'+chr(10)
    io.open(fp,'w',encoding='utf-8',newline='').write(t+add)
    print('freeze manifest updated, new len',len(t+add))
else:
    print('already referenced')
