# -*- coding: utf-8 -*-
"""In-place correction of R2331-A(iv)/(v), 0.0, 10.5, 11.2, 11.6 after the
abstract-cone certificate was found to be an F=empty implementation artefact.
The corrected certificate is the eight-term decomposition plus three finite
positive-coefficient comparisons (R2331-A(iv)).
"""
import io
import os
import shutil

ROOT = r'D:\Users\15272\Desktop\AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
BACKUP = os.path.join(ROOT, 'logs', 'backups', '随机图去环数_pre_r2331_fix.md')

OLD_IV = r'''**R2331-A(iv)（混合项的双边缘全正展开；PROOF_CANDIDATE）**：对 $H$ 恰有两条非终端边，$D_{h,g}=\mathrm{polar}(v((H-g)-h),v((H/g)/h))+\mathrm{polar}(v((H/g)-h),v((H-g)/h))$。在抽象六聚合量 $(G,a,b,c,w,s)$ 与全部星重数、$t$ 上展开：共享端点情形 $679$ 个单项、最小系数 $1$、零负项（两分项各有 $24$ 与 $8$ 个负单项）；不共享情形 $10\,309$ 个单项、最小系数 $2$、零负项（两分项各有 $366$ 与 $104$ 个负单项）。故两分项的高阶负项在 $D$ 中精确相消，且因六聚合量对任意 $F$ 系数非负，$D_{h,g}\succeq_{\rm coeff}0$ 在这两类基例上由有限精确整数比较给出。门：`D_hg_probe.py`/`D_hg_four.py` 与同名 JSON；`D_hg_brute.py`/JSON 用全 $2^m$ 森林枚举在 $40$ 例（两类各半）上验证递推 $C_h=C_h(H-g)+t^2C_h(H/g)+tD$ 零残差、$C_h\succeq0$ 与 $D\succeq0$ 各 $40/40$、共享类因子公式 $20/20$ 零残差。'''
NEW_IV = r'''**R2331-A(iv)（混合项的八项分解证书；PROVED-证书）**：对 $H$ 恰有两条非终端边且 $h,g$ 共享端点，$D_{h,g}=\mathrm{polar}(v((H-g)-h),v((H/g)/h))+\mathrm{polar}(v((H/g)-h),v((H-g)/h))$。在抽象六聚合量上展开恰与 R2331-A(i) 同型：$$D_{h,g}=A'G^2+B'Gc+\Lambda'[ab+ac+bc+c^2-G(w+s)],$$其中 $Gw$ 与 $Gs$ 的系数同为 $-\Lambda'$，$ab,ac,bc,c^2$ 的系数同为 $\Lambda'$，$\Lambda'$ 为 $388$ 项全正多项式（min $2$）。配 R2331-A(ii) 得 $D_{h,g}=A'G^2+B'Gc+\Lambda' c^2-\Lambda'\sum_f\varepsilon_fP_f^2\succeq_{\rm coeff}A'G^2+(B'-\Lambda')Gc+\Lambda' c^2\succeq_{\rm coeff}0$；三张有限证书为 $A'$（$679$ 项 min $1$）、$B'-\Lambda'$（$578$ 项 min $2$）、$\Lambda'$（$388$ 项 min $2$），全部零负项。故 $D_{h,g}\succeq_{\rm coeff}0$ 对任意公共基类因子族 $F$ 与任意 $(\mu,\nu,\rho)$ 无条件成立；抽象六聚合量锥上的直接展开有 $776$ 个负单项（共 $3\,800$ 项），其正性必须靠 $F$ 的逐因子恒等式 $W_f=\varepsilon_f(g_f-1)$ 与 $g_f\gamma_f\succeq\varepsilon_f$ 消去，这是编码税症状 (S3) 的精确载体。门：`D_hg_probe.py`（卷积起点已改为抽象 $F$）、`D_certificate.py`/JSON，八项同型零残差、$240$ 组随机 $F$ 上恒等式与下界零违例；`D_hg_brute.py`/JSON 的全 $2^m$ 森林枚举在 $40$ 例上验证递推 $C_h=C_h(H-g)+t^2C_h(H/g)+tD$ 零残差、$C_h\succeq0$ 与 $D\succeq0$ 各 $40/40$、共享类因子公式 $20/20$ 零残差。'''

OLD_V = r'''**R2331-A(v)（残余缺口的精确形式；GAP）**：(iv) 只覆盖 $H$ 恰有两条非终端边；$H$ 含第三条非终端边 $k$ 时 $D_{h,g}(H)$ 的四个图仍含 $k$，按 R2329-A(i) 再展开给出三阶交叉项 $E_{h,g,k}$，其一般正性未证。$\mathcal K$ 仍为 `CONDITIONAL`，唯一承重件现为「各阶交叉项在抽象因子坐标下的全正系数展开」；P1a 未达成，$(U)$ 未动。禁止把 (iii) 或 (iv) 读作 $\mathcal K$ 已闭合；$A,B-\Lambda$ 与 (iv) 的两张展开是有限精确整数比较，证书已落盘。'''
NEW_V = r'''**R2331-A(v)（残余缺口的精确形式；GAP）**：(iv) 覆盖 $h,g$ 共享端点且 $H$ 恰有两条非终端边；不共享端点情形的八项同型性与三张证书、平行非终端边（收缩 $g$ 后 $h$ 变自环，$45$ 例精确门给 $C_h\succeq0$ 但 $D$ 递推须另立口径）、以及 $H$ 含第三条非终端边 $k$ 时的三阶交叉项 $E_{h,g,k}$（路径、三角形、星形三拓扑各 $44$--$45$ 例精确门零负例）均未给纸面证书。$\mathcal K$ 仍为 `CONDITIONAL`，唯一承重件现为「各阶交叉项的八项分解与 $B'-\Lambda'\succeq_{\rm coeff}0$ 型证书」；P1a 未达成，$(U)$ 未动。禁止把 (iii) 或 (iv) 读作 $\mathcal K$ 已闭合；三张证书为有限精确整数比较，已落盘。'''

OLD_LATEST_TAIL = ('为有限精确证书，经独立复核支持。混合项 $D_{h,g}$ 在两条非终端边的两类基例上给 '
                   '$679$ 与 $10\\,309$ 项全正展开。')
NEW_LATEST_TAIL = ('为有限精确证书，经独立复核支持。混合项 $D_{h,g}$ 在共享端点的双边缘基例上与 $C_h$ 同型，'
                   '由 $A\'$、$B\'-\\Lambda\'$、$\\Lambda\'$ 三张有限证书（$679/578/388$ 项全正）无条件闭合；'
                   '抽象锥直接展开的 $776$ 个负单项由逐因子恒等式消去。')

OLD_CONCL = ('结论：单边基例由 `OPEN` 升 `PROVED`；$\\mathcal K$ 仍 `CONDITIONAL`，唯一承重件改为'
             '「各阶删除--收缩交叉项在抽象因子坐标下的全正系数展开」（三阶及以上未证）；'
             'P1a 未达成；$(U)$ 未动。')
NEW_CONCL = ('结论：单边基例由 `OPEN` 升 `PROVED`，共享端点双边缘混合项同步闭合；$\\mathcal K$ 仍 '
             '`CONDITIONAL`，唯一承重件为「不相邻边、平行边与各阶交叉项的八项分解证书」；'
             'P1a 未达成；$(U)$ 未动。')

OLD_NEXT = ('下一步（唯一）：① 证三阶交叉项 $E_{h,g,k}$ 的全正展开并补平行非终端边拓扑（两轮内）；'
            '② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；③ 低优先：$(U)$ 的 F24 余项定号、'
            'Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。')
NEW_NEXT = ('下一步（唯一）：① 把八项分解证书推广到不相邻非终端边，再攻三阶交叉项 '
            '$E_{h,g,k}$ 与平行边拓扑（两轮内）；② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；'
            '③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。')

OLD_QUEUE_HEAD = ('当前队首（2026-11-06，R2331-A 后）：① 把 R2331-A(iv) 的因子卷积证书推广到三阶及以上'
                  '删除--收缩交叉项 $E_{h,g,k}$，并补平行非终端边 $h,g$ 的拓扑（两轮内）；')
NEW_QUEUE_HEAD = ('当前队首（2026-11-06，R2331-A 后）：① 把 R2331-A(iv) 的八项分解证书推广到不相邻'
                  '非终端边与三阶及以上交叉项 $E_{h,g,k}$，并补平行非终端边 $h,g$ 的拓扑（两轮内）；')

OLD_REVIEW_1 = ('档次：把 $\\mathcal K$ 的归纳基例从有限门升为无条件定理，并给出混合项在双边缘基例上的'
                '有限精确证书与「两分项负项精确相消」的显式载体，属证明完成级增量；')
NEW_REVIEW_1 = ('档次：把 $\\mathcal K$ 的归纳基例从有限门升为无条件定理，并给出混合项与基例同型的'
                '八项分解证书（抽象锥的 $776$ 个负单项由逐因子恒等式消去），属证明完成级增量；')

OLD_REVIEW_2 = ('⑤ (iv) 的两张展开只覆盖两条非终端边，禁止外推；⑥ 平行非终端边 $h,g$ 未被 (iv) 覆盖，须单独判定。')
NEW_REVIEW_2 = ('⑤ (iv) 只覆盖共享端点的两条非终端边，禁止外推；⑥ 平行非终端边 $h,g$ 未被 (iv) 覆盖，'
                '收缩后 $h$ 变自环使 $D$ 递推须另立口径；⑦ 首版抽象锥全正结论是 $F=\\varnothing$ 的'
                '卷积起点实现伪影，已由同轮原位修正并写入 §11.2。')

OLD_PROBE_3 = ('(3) loop series 与高阶项精确相消（概率，最不像）——圈换非终端边回路、修正换 $t$ 幂、树图换基类；'
               '合法，(iv) 的 $679$ 与 $10\\,309$ 项全正正是该形态，两分项 $24/8$ 与 $366/104$ 个负单项在求和中精确相消。')
NEW_PROBE_3 = ('(3) loop series 与高阶项精确相消（概率，最不像）——圈换非终端边回路、修正换 $t$ 幂、树图换基类；'
               '合法，(iv) 的八项分解中 $Gw,Gs$ 的 $776$ 个负单项与 $ab,ac,bc,c^2$ 的正项在 '
               '$W_f=\\varepsilon_f(g_f-1)$ 下精确相消，给出 $A\',B\'-\\Lambda\',\\Lambda\'$ 三张全正证书。')

OLD_RETRACTION_ANCHOR = ('撤回（R2331-A）：R2330-A(v) 与 §0.0 的「单边基例仍为 `OPEN`」作废，')
NEW_RETRACTION_LINE = ('勘误（R2331-A(iv)）：首版以「空因子族」为卷积起点报出 $679$ 与 $10\\,309$ 项抽象锥全正展开，'
                       '属实现口径伪影（加入抽象公共因子族 $F$ 后分别有 $776$ 与 $8\\,192$ 个负单项）；'
                       '正确证书是 R2331-A(iv) 的八项分解加三张有限正系数比较，已同轮原位改正，'
                       '`D_hg_probe.py`/`D_hg_four.py` 的卷积起点已修。\n')


def rep(s, old, new, label):
    n = s.count(old)
    assert n == 1, '%s: %d occurrences' % (label, n)
    print(label, 'OK', flush=True)
    return s.replace(old, new, 1)


def main():
    shutil.copy2(DOC, BACKUP)
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        txt = f.read()
    before_lines, before_bytes = txt.count('\n'), len(txt.encode('utf-8'))
    txt = rep(txt, OLD_IV, NEW_IV, 'R(iv)')
    txt = rep(txt, OLD_V, NEW_V, 'R(v)')
    txt = rep(txt, OLD_LATEST_TAIL, NEW_LATEST_TAIL, '0.0 latest tail')
    txt = rep(txt, OLD_CONCL, NEW_CONCL, '0.0 conclusion')
    txt = rep(txt, OLD_NEXT, NEW_NEXT, '0.0 next')
    txt = rep(txt, OLD_QUEUE_HEAD, NEW_QUEUE_HEAD, '10.5 queue')
    txt = rep(txt, OLD_REVIEW_1, NEW_REVIEW_1, '11.6 review 1')
    txt = rep(txt, OLD_REVIEW_2, NEW_REVIEW_2, '11.6 review 2')
    txt = rep(txt, OLD_PROBE_3, NEW_PROBE_3, '11.6 probe 3')
    txt = rep(txt, OLD_RETRACTION_ANCHOR,
              NEW_RETRACTION_LINE + OLD_RETRACTION_ANCHOR, '11.2 correction')
    dl = txt.count('\n') - before_lines
    db = len(txt.encode('utf-8')) - before_bytes
    old_diff = '(Δ行 +13, ΔB +8281)'
    new_diff = '(Δ行 +%d, ΔB +%d)' % (13+dl, 8281+db)
    txt = rep(txt, old_diff, new_diff, 'diff line')
    with io.open(DOC, 'w', encoding='utf-8', newline='') as f:
        f.write(txt)
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        chk = f.read()
    print('VERIFY lines=%d bytes=%d pipes=%d odd_dollars=%d CR=%d' % (
        chk.count('\n'), len(chk.encode('utf-8')),
        sum(1 for l in chk.split('\n') if '|' in l),
        sum(1 for l in chk.split('\n') if l.count('$') % 2),
        chk.count('\r')))
    print('FINAL DIFF', new_diff)


if __name__ == '__main__':
    main()
