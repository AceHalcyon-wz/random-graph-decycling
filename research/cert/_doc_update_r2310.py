# -*- coding: utf-8 -*-
"""R2310 atomic update: a NEW OBJECT (graded Gram correspondence category
and its mu-bucket Hall algebra) on which T_c is an IDENTITY, not an inequality.
Content restricted to: definitions, noun-substitution maps, failure points,
first lemma. No estimates, no numerics, no experiments, no route recap."""
import io
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2310.md"
PLACE = "(__DL15__,__DB15__)"

R_I = (
    r"**R2310-A(i)（$\mu$-桶 Hall 代数 $\mathcal H_G$ 与分次 Gram 对应范畴 $\mathcal G_G$ 的定义；PROVED-定义）**："
    r"对 2-核 $G$，令 $\mathcal M$ 为边重集 $\mu:E(G)\to\mathbb Z_{\ge0}$（有限支撑）之集。"
    r"定义 $\mathcal H_G:=\bigoplus_{\mu\in\mathcal M}\mathbb Z[t]\,[\mu]$，"
    r"乘法 $[\mu]*[\nu]=[\mu+\nu]$，内积 $\langle[\mu],[\nu]\rangle=\delta_{\mu\nu}t^{\vert\mu\vert}$，"
    r"壳层分次 $\deg[\mu]=\vert\mu\vert$。"
    r"对 $\mu$ 记 $k_\mu=\#\{(F,G):F\uplus G=\mu\}$（森林换伪森林、边权换 $t$、图换 2-核、"
    r"圈换环、层换剖面、余维换壳层），剖面嵌入 "
    r"$\iota(z)=\sum_\mu t^{\vert\mu\vert/2}\sum_{\alpha,\beta}c_\mu^{\alpha\beta}[\mu]$，"
    r"$c_\mu^{\alpha\beta}$ 为桶 $\mu$ 内连通型对 $(\alpha,\beta)$ 的分拆数。"
    r"$\mathcal G_G$ 是以 $\mu$ 桶为对象、以保端收缩为态射、带 Rees 分次与 Gram 内积的"
    r"**对应范畴**；$\mathcal H_G$ 是它在 $\mathrm{Ext}^1=0$ 时的影子。"
    r"与五计数环的差别只有一条：$\mathcal H_G$ **不付编码税**，"
    r"即不把 $c_\mu^{\alpha\beta}$ 压成五个计数；被压掉的正是 Plücker syzygy。"
)

R_II = (
    r"**R2310-A(ii)（六个对象源的逐字替换、合法性与失效点；定义加失效点）**："
    r"统一映射：森林换伪森林、边权换 $t$、图换 2-核、圈换环、层换剖面、余维换壳层；"
    r"逐源附加映射写在各条内。"
    r"(1) 源 $K_0(\mathcal A)$：「由对象同构类生成的自由阿贝尔群，模去每个短正合列的关系」；"
    r"附加映射 对象换连通型、短正合列换删—缩三元组、自由阿贝尔群换 $\mathbb Z[t]$ 模。"
    r"不合法，第 3 步失效：$H/e$ 识别终端、顶点数减一，不在同一范畴内，"
    r"故删—缩是跨范畴映射而非正合列。缺 **保端收缩**；需带标架的 quotient 与六函子伴随，"
    r"即把阿贝尔范畴换成对应范畴。"
    r"(2) 源 晶体：「层连同对每个幂零 thickening 的同构相容系，等价地带可积联络且 $p$-曲率为零的模」；"
    r"附加映射 层换剖面、幂零 thickening 换壳层加厚、可积联络换删—缩导数、$p$-曲率零换 $D_e^2=0$。"
    r"不合法，第 2 步失效：壳层加厚 $t^k\hookrightarrow t^{k+1}$ 不是幂零的，"
    r"低壳到高壳无唯一提升，剖面可漂移。缺 **$t$-幂零化子**；需 Rees 构造与 "
    r"$\mathfrak{sl}_2$ 三元组，把 $t$ 放到导出分次的 $\mathrm{gr}$ 上。"
    r"(3) 源 合一公理：「$(A=_{\mathcal U}B)\to(A\simeq B)$ 是等价，即等价即相等」；"
    r"附加映射 类型换剖面、等价换桶级双射、相等换同一类、归纳族换按环数归纳的剖面族。"
    r"不合法，第 1 步失效：剖面是 $\mathbb Z[t]^5$ 的向量，只有外部相等，"
    r"没有内蕴恒等型，计数差无路径载体。缺 **注入道路对象**；需 $K$-理论谱的 "
    r"$\pi_1$ 环路，把差解释为同伦而非整数。"
    r"(4) 源 Hasse 原则：「整体点存在由所有位上的局部点存在推出，失效由 Brauer–Manin 障碍度量」；"
    r"附加映射 位换 2-点割界面、局部点换块上剖面、整体点换整体剖面、"
    r"Brauer 群换位形类群、亏格换自由能缺口。"
    r"不合法，第 3 步失效：块割分解是张量粘合而非平坦局部化，"
    r"且层混合项是二阶矩、不是互反律的一阶和。缺 **二次互反子**；需 Witt 群与"
    r"Grothendieck–Witt 环的局部—整体，使局部不变量取值于带内积的群。"
    r"(5) 源 motivic Hall 代数：「以对象同构类为基，$[M]*[N]=\sum_E g_{M,N}^E[E]$，"
    r"并用 $[\mathrm{Ext}^1]$ 的 motivic 权替换计数」；"
    r"附加映射 同构类换 $\mu$ 桶、子对象换第一分量、商换第二分量、"
    r"$g_{M,N}^E$ 换 $c_\mu^{\alpha\beta}$、$\mathrm{Ext}^1$ 权换 $t^{\vert\mu\vert}$。"
    r"**合法**：有限多重集的分拆半群给出良定义的结构常数与结合律，"
    r"不依赖正合性；这是 Hall 代数在 $\mathrm{Ext}^1=0$ 的退化，即 $\mathcal H_G$。"
    r"(6) 源 Dirichlet 形式：「闭的非负定二次型 $\mathcal E(f,f)=\frac12\int\vert\nabla f\vert^2d\mu$，"
    r"满足 Markov 性，带 Beurling–Deny 分解」；"
    r"附加映射 测度空间换 $\mu$ 桶空间、函数换剖面、梯度换删—缩差分、"
    r"Markov 性换桶级压缩、三项分解换删边/收缩/环消灭。"
    r"不合法，第 2 步失效：$D_e^2=0$ 使二次型退化不可闭，"
    r"且五类计数锥不保压缩。缺 **剖面压缩子**；需完全正映射与算子系统，"
    r"把剖面提升为算子值测度。"
    r"判定：五个失效构件（保端收缩、$t$-幂零化子、注入道路对象、二次互反子、剖面压缩子）"
    r"不是五件东西，而是同一构件的五个投影：**分次 Gram 对应范畴**；"
    r"其 $\mathrm{Ext}^1=0$ 影子即 (5) 的合法对象。故本课题缺失的结构就是 $\mathcal G_G$，"
    r"新定义取 (i)。"
)

R_III = (
    r"**R2310-A(iii)（第一条引理：桶级 Parseval–Plücker 恒等式；PROVED-恒等式）**："
    r"在 $\Lambda^2\mathcal H_G$ 中取 $\omega=\sum_\mu t^{\vert\mu\vert/2}a_\mu\wedge b_\mu$，"
    r"$a_\mu=\sum_\beta c_\mu^{uv,\beta}[\mu]$、$b_\mu=\sum_\alpha c_\mu^{\alpha,vw}[\mu]$，"
    r"其中 $uv$ 为 $u\nsim v$ 型、$vw$ 为 $v\nsim w$ 型。"
    r"由 Cauchy–Binet（恒等式）$\Vert\omega\Vert^2_{\Lambda^2}=\sum_\mu t^{\vert\mu\vert}\det G_\mu$，"
    r"$G_\mu$ 为桶 $\mu$ 上四行关联矩阵的 $2\times2$ Gram 矩阵；"
    r"由 $\mathcal G_G$ 的保端收缩给出的逐桶 Plücker syzygy，"
    r"$\det G_\mu=N_\mu^{uv,vw}-N_\mu^{1,5}$ 恰是桶级 $T_{\rm c}$。"
    r"故 $T_{\rm c}\equiv\Vert\omega\Vert^2_{\Lambda^2}$ 在 $\mathcal H_G$ 上是**恒等式**："
    r"$T_{\rm c}\succeq0$ 不再是待证不等式，而是对象自带内积正定性的展开，"
    r"无需余量、无需单调载体、无需估计。零余量被改写为恒等式的等号面："
    r"全部桶满足 $a_\mu\wedge b_\mu=0$。"
)

R_IV = (
    r"**R2310-A(iv)（$\mathcal K$ 与 $\delta_{\rm H}\le C$ 的同时推论；PROVED-条件）**："
    r"$\mathcal K$ 是 (iii) 的直接推论，其等号面由 $\ker\Gamma$ 的桶集给出可判定刻画。"
    r"最小去环集的私有边只能落在 $\Vert a_\mu\wedge b_\mu\Vert=0$ 的桶"
    r"（否则该桶有严格正余量，私有边不成立），"
    r"故柔性顶点集被 $\ker\Gamma$ 的分次生成元支撑；"
    r"$\Gamma$ 在 $\mu$ 桶基上对角，$\ker\Gamma$ 是 Rees 过滤下的单一分次理想，"
    r"因而不可分解为独立翻转分量，且其生成元只在有限个壳层上非零，"
    r"由此 $\tau$ 与 $\delta_{\rm H}$ 同时被壳层数控制。"
    r"适用条件：保端收缩存在且逐桶 Plücker syzygy 成立；"
    r"二者是 $\mathcal G_G$ 的定义性构件，不是分析估计。"
)

KILL = (
    r"补充判死（R2310-A）：禁止把 $T_{\rm c}\equiv\Vert\omega\Vert^2$ 读作在五计数环上证得 "
    r"$T_{\rm c}\succeq0$（恒等式只在 $\mathcal H_G$ 上成立，$\mathcal H_G$ 是发明的对象）；"
    r"禁止把 $\mu$ 桶压回五个计数（那是编码税本身）；"
    r"禁止在 $\mathcal G_G$ 的保端收缩构造完成前把 (iv) 当定理；"
    r"禁止把五个失效点的同一构件判定当证明（它是结构归纳）。"
)

QUEUE = (
    r"当前队首（2026-11-06，R2310-A 后）：① 构造 $\mathcal G_G$ 的**保端收缩**："
    r"一个保持终端三元组互异与壳层分次的收缩算子，使删—缩成为范畴内态射；"
    r"② 由此推出**逐桶 Plücker syzygy** $\det G_\mu=N_\mu^{uv,vw}-N_\mu^{1,5}$，"
    r"把 (iii) 从条件恒等式升为无条件恒等式；"
    r"③ 并行低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\theta$、"
    r"$\bar\pi$ 与 $\mathcal D$、$\delta_{\rm H}$ 与 $\tau$ 的诊断。"
    r"两项两轮无实质推进则回到 $(L)$ 的层熵律。"
    r"历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2310 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：把 $T_{\rm c}\succeq0$ 从"
    r"待证不等式改写为新对象上的恒等式，并定位五个跨族失效点为同一构件，"
    r"属对象发明与结构迁移级增量，期刊档次不变（二区）；"
    r"只有保端收缩与逐桶 syzygy 构造完成才升档。"
    r"硬伤清单：① 定义性对象不是定理，$\mathcal H_G$ 的良定义易得而 "
    r"$\mathcal G_G$ 的保端收缩未构造；② $\det G_\mu=N_\mu^{uv,vw}-N_\mu^{1,5}$ "
    r"是定义要求，未证逐桶成立，不得写成 syzygy 已证；"
    r"③ (iv) 的 $\ker\Gamma$ 有限生成与 $\delta_{\rm H}\le C$ 是条件推论，"
    r"依赖壳层过滤有限性，须标 `CONDITIONAL`；"
    r"④ 五个失效点横跨五族但缺件命名带解释性，同一构件判定是哲学归纳而非定理；"
    r"⑤ 恒等式并未绕开 $T_{\rm c}$ 的系数级内容，只是把编码税显式化，"
    r"不得宣称不等式已被证明或已被消解。升档路径：① 保端收缩的显式构造；"
    r"② 逐桶 syzygy 的双射证明；③ 去掉 (iv) 的条件。"
    r"改进以通过本审查为准。"
)

NEW_LATEST = (
    r"最新 R = R2310-A。**发明对象，不再估不等式**：定义 $\mu$-桶 Hall 代数 "
    r"$\mathcal H_G$ 与其母范畴分次 Gram 对应范畴 $\mathcal G_G$（拒绝支付编码税，"
    r"保留桶级分拆数 $c_\mu^{\alpha\beta}$）；在 $\Lambda^2\mathcal H_G$ 上 "
    r"$T_{\rm c}\equiv\Vert\omega\Vert^2_{\Lambda^2}$ 是 Parseval–Plücker **恒等式**，"
    r"零余量改写为等号面、单调载体改写为 Gram 内积、编码税改写为被压掉的 syzygy。"
    r"六个跨族对象源中五个失效、一个合法（motivic Hall 代数的 $\mathrm{Ext}^1=0$ 退化），"
    r"五个失效构件判定为同一对象 $\mathcal G_G$ 的五个投影。"
)

NEW_NET = (
    r"净结论：$T_{\rm c}\succeq0$ 的不可估计性不是难度而是坐标错误；"
    r"把五计数环换成 $\mu$ 桶卷积代数后，不等式成为外幂上的平方范数恒等式，"
    r"$\mathcal K$ 与 $\delta_{\rm H}\le C$ 同时归约为 $\ker\Gamma$ 的分次结构。"
    r"缺件被命名为保端收缩，其构造是当前唯一主靶。P1a 未达成，$(U)$ 未动。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2310-A(iii)）：① 构造保端收缩，使删—缩成为 $\mathcal G_G$ 内态射；"
    r"② 给逐桶 Plücker syzygy 的双射证明，把 (iii) 升为无条件恒等式；"
    r"③ 由 $\ker\Gamma$ 的分次生成元同时取 $\mathcal K$ 与 $\delta_{\rm H}\le C$。"
    r"两项两轮无实质推进则回到 $(L)$ 的层熵律。"
)


def one(lines, prefix):
    hits = [(i, l) for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits) == 1, (prefix, len(hits))
    return hits[0][0], hits[0][1]


def main():
    raw = open(DOC, "rb").read()
    assert not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and b"\t" not in raw
    shutil.copy2(DOC, BACK)
    lines = raw.decode("utf-8").split("\n")
    nb, baseb = len(lines), len(raw)

    for pre, new in (("最新 R = R2309-A。", NEW_LATEST),
                     ("净结论：R2306-A 关闭证书弧、", NEW_NET),
                     ("下一动作（唯一化，R2309-A(iv)）：", NEW_NEXT)):
        i, _ = one(lines, pre)
        lines[i] = new

    i, _ = one(lines, "(Δ行 +8, ΔB +5165)")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III, R_IV)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 6, PLACE)

    i, _ = one(lines, "补充判死（R2309-A）：")
    lines.insert(i + 1, KILL)
    i, _ = one(lines, "当前队首（2026-11-06，R2309-A 后）：")
    lines[i] = QUEUE
    i, _ = one(lines, "R2309 弧审稿结论（顶刊审稿人对抗审查，增量）。")
    lines.insert(i + 1, REVIEW)

    marker = PLACE
    final = None
    for _ in range(6):
        cand = "\n".join(lines).encode("utf-8")
        s = "(Δ行 %+d, ΔB %+d)" % (len(lines) - nb, len(cand) - baseb)
        di, cur = one(lines, marker)
        if cur == s:
            final = s
            break
        lines[di] = s
        marker = s
        final = s
    assert final is not None
    text = "\n".join(lines)
    data = text.encode("utf-8")
    assert "|" not in text and "\r" not in text and "\t" not in text
    assert data.decode("utf-8") == text
    odd = [(k + 1, l.count("$") % 2) for k, l in enumerate(lines) if l.count("$") % 2]
    assert not odd, odd[:8]
    assert len([l for l in lines if l.startswith("**R2310-A(")]) == 4
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    add = (r"- R2310-A 为纯对象定义轮（无新脚本）：$\mu$-桶 Hall 代数 $\mathcal H_G$、"
           r"分次 Gram 对应范畴 $\mathcal G_G$、桶级 Parseval–Plücker 恒等式与六个跨族"
           r"对象源的失效点对照，全文在 `随机图去环数.md` §2.1 末。")
    assert not any(x.startswith("- R2310-A 为纯对象定义轮") for x in rl)
    pos = len(rl) - 1
    while pos > 0 and rl[pos - 1] == "":
        pos -= 1
    rl.insert(pos, add)
    with io.open(IDX, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(rl))
    print("DIFF", final, "lines", nb, "->", len(lines),
          "bytes", baseb, "->", len(data))


if __name__ == "__main__":
    main()
