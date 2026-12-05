import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_fix_r1977.md'

PAIRS = [
    (r'$D_2=Z_{X/eg}Z_{X/f}-Z_{X/g}Z_{X/ef}$（$X/g$ 上的配对差）',
     r"$D_2=Z_{X/eg}Z_{X/f}-Z_{X/g}Z_{X/ef}$（$X+g$ 上的交换型括号 $h'(eg)h'(f)-h'(g)h'(ef)$，$h'(Y):=Z_{(X+g)/Y}$）"),
    (r'故第二壳不能拆成两条独立负相关；$(BL)$ 的正性必须来自 $D_1+D_2$ 的相消',
     r'故第二壳不能由这两条括号各自非负推出；$(BL)$ 的正性必须来自 $D_1+D_2$ 的相消'),
    (r'$D_1/D_2$ 两条独立负相关拆分判否（R1977-A）',
     r'$D_1/D_2$ 两条自然括号各自非负判否（R1977-A）'),
    (r'判死“$\tau$ 拆成两条独立负相关”的自然路线',
     r'判死“$\tau$ 的两条自然括号各自非负”的路线'),
]


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    for old, new in PAIRS:
        assert t.count(old) == 1, old
        t = t.replace(old, new)
    assert t.count('|') == 0
    assert t.count('$$') % 2 == 0
    L = t.count('\n') + 1
    B = len(t.encode('utf-8'))
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('lines %d -> %d delta %d' % (old_lines, L, L - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, B, B - old_bytes))


if __name__ == '__main__':
    main()
