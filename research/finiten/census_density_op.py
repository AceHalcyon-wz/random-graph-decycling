# -*- coding: utf-8 -*-
"""R789: 无原子密度口径 census 算子（连续采样）—— 下界侧 P1a 唯一活口的决定性实验

背景（R772-R788）：粒子实现的 census 谱总有"浮点天花板原子"（max-拷贝逐位复制，D-34/R734-A）
⟹ 任何粒子口径都测不出物理 ρ（R777 定理：支撑最大值处有原子 ⟹ ρ≡1）。R779/R788 判定
"数值路线关闭、只能解析"。但那是因为口径都是"粒子/格子对原子的表示"。本脚本另辟口径：

  状态 = 约化测度 ν = law of δ⁺（零温形状递归只经正部依赖输入，见 delta_popdyn_lyapunov）
  表示 = (a, pmf)：a = P(δ≤0)（0 原子质量），pmf = (0,X] 上分段常数密度的逐格质量
  迭代 = ν ↦ T(ν) **每次从密度连续重抽**（max 从 kF^{k-1}f 抽，非拷贝已有粒子）⟹ 无原子人为制造
  谱   = T[b,j] = E[Σ_i J_i 1[parent_i∈box j] 1[out∈box b]] / P(out∈box b)（连续采样，无 tie）

J 权重（真双侧导数的连续口径）：
  vals_i>0 : J_i = 1[i=argmax] − 1[S>1]
  vals_i=0 : J_i = 1[D_{-i}=0] − 1[D_{-i}>0]·1[S_{-i}>1]   （正部 0→ε 的右导数）

用法: python research/finiten/census_density_op.py [c] [M] [nsamp] [iters] [seed]
落盘: decycling_results/finiten/census_density_op.json
"""
import sys
import json

import numpy as np

sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path  # noqa: E402


def sample_state(rng, n, a, edges, pmf):
    """从状态 (a, pmf) 连续抽 n 个 δ⁺ 值：以概率 a 取 0，否则从分段常数密度抽（格内均匀）。"""
    is_atom = rng.random(n) < a
    vals = np.zeros(n)
    nd = int((~is_atom).sum())
    if nd > 0 and pmf.sum() > 0:
        cdf = np.cumsum(pmf)
        tot = cdf[-1]
        u = rng.random(nd) * tot
        idx = np.searchsorted(cdf, u, side='right')
        idx = np.minimum(idx, len(pmf) - 1)
        lo = edges[idx]
        hi = edges[idx + 1]
        vals[~is_atom] = lo + rng.random(nd) * (hi - lo)
    return vals


def draw_config(rng, c, n, a, edges, pmf):
    """抽 n 个父节点，每个有 Poisson(c) 个 iid 输入。返回 (vals, starts, K)。"""
    K = rng.poisson(c, n)
    ntot = int(K.sum())
    starts = np.zeros(n, dtype=np.int64)
    np.cumsum(K[:-1], out=starts[1:])
    vals = sample_state(rng, ntot, a, edges, pmf)
    return vals, starts, K


def seg_max(vals, K, starts, n):
    out = np.zeros(n)
    nz = np.flatnonzero(K)
    if nz.size:
        out[nz] = np.maximum.reduceat(vals, starts[nz])
    return out


def seg_sum(vals, K, starts, n):
    out = np.zeros(n)
    nz = np.flatnonzero(K)
    if nz.size:
        out[nz] = np.add.reduceat(vals, starts[nz])
    return out


def step(vals, starts, K, n):
    """δ' 的正部：dp = (D − (S−1)⁺)⁺。"""
    D = seg_max(vals, K, starts, n)
    S = seg_sum(vals, K, starts, n)
    return np.maximum(D - np.maximum(S - 1.0, 0.0), 0.0)


def iterate(c, M, X, nsamp, iters, a0, pmf0, seed=0, tail=60, tol=2e-5):
    """从初值 (a0,pmf0) 迭代 ν ↦ T(ν)，返回收敛诊断。"""
    rng = np.random.default_rng(seed)
    edges = np.linspace(0.0, X, M + 1)
    a, pmf = float(a0), np.array(pmf0, dtype=float)
    pmf = pmf / pmf.sum() * (1 - a)
    hist = []
    for it in range(iters):
        vals, starts, K = draw_config(rng, c, nsamp, a, edges, pmf)
        dp = step(vals, starts, K, nsamp)
        a_new = float(np.mean(dp <= 0.0))
        b0 = np.clip(np.searchsorted(edges, dp, side='right') - 1, 0, M - 1)
        pos = dp > 0
        cnt = np.bincount(b0[pos], minlength=M).astype(float)
        s = cnt.sum()
        pmf_new = cnt / s * (1 - a_new) if s > 0 else pmf
        # TV 距离（粗：格质量 L1/2）
        tv = 0.5 * (np.abs(pmf_new - pmf).sum() + abs(a_new - a))
        a, pmf = a_new, pmf_new
        if it >= iters - tail:
            hist.append(tv)
    return a, pmf, edges, float(np.mean(hist)), tv


def build_operator(c, M, X, a, pmf, nsamp, seed=0, reps=3, edges=None):
    """连续采样构建 census 矩阵 T[b,j]（无 tie）。"""
    rng = np.random.default_rng(seed)
    if edges is None:
        edges = np.linspace(0.0, X, M + 1)
    T = np.zeros((M, M))
    den = np.zeros(M)
    diag_num = np.zeros(M)      # 恒等支（α=1）落格 b 的计数
    leak_num = np.zeros(M)      # 泄漏支（S>1）落格 b 的计数
    pS1 = []
    toprow = None
    for _ in range(reps):
        vals, starts, K = draw_config(rng, c, nsamp, a, edges, pmf)
        D = seg_max(vals, K, starts, nsamp)
        S = seg_sum(vals, K, starts, nsamp)
        dp = np.maximum(D - np.maximum(S - 1.0, 0.0), 0.0)
        Drep = np.repeat(D, K)
        Srep = np.repeat(S, K)
        is_pos = vals > 0
        alive = np.repeat(K > 0, K)
        is_max = is_pos & (vals >= Drep) & alive
        cnt_max = seg_sum(is_max.astype(float), K, starts, nsamp)
        w = is_max.astype(float) / np.maximum(np.repeat(cnt_max, K), 1.0)
        shift = (Srep > 1.0).astype(float)
        J = np.where(is_pos, w - shift, 0.0)
        atom = ~is_pos
        if atom.any():
            Dm = Drep
            Sm = Srep
            J_atom = (Dm == 0).astype(float) - ((Dm > 0) & (Sm > 1.0)).astype(float)
            J = np.where(atom, J_atom, J)
        par_box = np.clip(np.searchsorted(edges, vals, side='right') - 1, 0, M - 1)
        out_box = np.clip(np.searchsorted(edges, dp, side='right') - 1, 0, M - 1)
        b_out = np.repeat(out_box, K)
        idx = b_out * M + par_box
        keep = np.abs(J) > 0
        np.add.at(T.ravel(), idx[keep], J[keep])
        den += np.bincount(b_out, minlength=M)
        # 恒等支 / 泄漏支计数（按输出格）
        ident = np.repeat((is_max & (Srep <= 1.0)).astype(float), 1)
        ident_cnt = seg_sum((is_max & (Srep <= 1.0)).astype(float), K, starts, nsamp)
        diag_num += np.bincount(out_box, weights=ident_cnt, minlength=M)
        leak_cnt = seg_sum((alive & (Srep > 1.0)).astype(float), K, starts, nsamp)
        leak_num += np.bincount(out_box, weights=leak_cnt, minlength=M)
        pS1.append(float(np.mean(S <= 1.0)))
    pS1m = float(np.mean(pS1))
    T = T.reshape(M, M)
    T = T / np.maximum(den[:, None], 1.0)
    ev = np.linalg.eigvals(T)
    order = np.argsort(-np.abs(ev))
    ev = ev[order]
    ev1 = ev[0]
    # 顶本征向量形状（取实部）
    w1, v1 = np.linalg.eig(T)
    k = int(np.argmax(np.abs(w1)))
    g = np.real(v1[:, k])
    g = g / max(np.abs(g).max(), 1e-12)
    # 分位摘要：顶向量在哪些格最大（前 8 大 |g| 的格号）
    top_boxes = list(np.argsort(-np.abs(g))[:8])
    extra = {
        'P_S_le_1': round(pS1m, 5),
        'diag_share_by_box_head': [round(float(x), 5) for x in (diag_num / np.maximum(den, 1))[:3]],
        'diag_share_by_box_tail': [round(float(x), 5) for x in (diag_num / np.maximum(den, 1))[-4:]],
        'leak_share_by_box_tail': [round(float(x), 5) for x in (leak_num / np.maximum(den, 1))[-4:]],
        'top_eigvec_boxes': [int(b) for b in top_boxes],
        'top_eigvec_values': [round(float(g[b]), 4) for b in top_boxes],
        'row_sums_tail': [round(float(T[b].sum()), 5) for b in range(M - 4, M)],
    }
    return T, ev, extra


def run(c, M, nsamp, iters, seed=0, X=0.5):
    edges = np.linspace(0.0, X, M + 1)
    res = {'c': c, 'M': M, 'nsamp': nsamp, 'iters': iters, 'X': X}
    inits = {
        'uniform_a02': (0.2, np.ones(M)),
        'near0_a05': (0.5, np.exp(-np.linspace(0, 6, M))),
        'nearX_a01': (0.01, np.exp(-np.linspace(0, 6, M)[::-1])),
        'twoatom_a03': (0.3, np.exp(-((np.linspace(0, X, M) - 0.45) ** 2) / 0.002)),
    }
    res['inits'] = {}
    conv = {}
    for name, (a0, pmf0) in inits.items():
        a, pmf, edges, tvav, tvlast = iterate(c, M, X, nsamp, iters, a0, pmf0, seed=seed)
        conv[name] = (a, pmf, tvav)
        mean = float(np.sum((edges[:-1] + edges[1:]) / 2 * pmf) / max(pmf.sum(), 1e-12))
        q = np.cumsum(pmf) / max(pmf.sum(), 1e-12)
        qs = {f'q{int(100*t)}': float(edges[np.searchsorted(q, t)]) for t in (0.05, 0.5, 0.95, 0.99)}
        res['inits'][name] = {
            'atom_mass': round(a, 5),
            'pos_mass': round(float(pmf.sum()), 5),
            'cond_mean': round(mean, 5),
            'quantiles': {k: round(v, 5) for k, v in qs.items()},
            'tv_tail_mean': float(f'{tvav:.2e}'),
            'tv_last': float(f'{tvlast:.2e}'),
        }
        print(f'  init={name:12s} a={a:.4f} m_f={pmf.sum():.4f} mean={mean:.4f} '
              f'tv_tail={tvav:.1e}', flush=True)
    # 唯一性判据：四初值收敛态两两 TV 距离
    names = list(inits)
    tvmat = {}
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            ai, pi, _ = conv[names[i]]
            aj, pj, _ = conv[names[j]]
            tvmat[f'{names[i]}|{names[j]}'] = round(
                0.5 * (np.abs(pi - pj).sum() + abs(ai - aj)), 5)
    res['init_pairwise_tv'] = tvmat
    print('  pairwise TV:', tvmat, flush=True)
    # 取两个极端初值的收敛态建算子
    out = {}
    for name in ('uniform_a02', 'near0_a05'):
        a, pmf, _ = conv[name]
        T, ev, extra = build_operator(c, M, X, a, pmf, nsamp, seed=seed + 7, reps=4, edges=edges)
        rho = float(np.max(np.abs(ev)))
        out[name] = {
            'rho': round(rho, 5),
            'top6_abs': [round(float(abs(z)), 5) for z in ev[:6]],
            'top6_real': [round(float(z.real), 5) for z in ev[:6]],
            'eig1_is_real_positive': bool(abs(ev[0].imag) < 1e-9 and ev[0].real > 0),
            **extra,
        }
        print(f'  op[{name}] rho={rho:.5f} top={out[name]["top6_abs"]}', flush=True)
    res['operator'] = out
    # 保存收敛密度（供后续解析工作使用）
    a, pmf, _ = conv['uniform_a02']
    res['density'] = {'atom_mass': a, 'pmf': [round(float(x), 8) for x in pmf]}
    return res


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 120000
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 300
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    res = run(c, M, nsamp, iters, seed=seed)
    p = out_path('finiten', 'census_density_op.json')
    with open(p, 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res['operator'], indent=1))
    print('saved', p)


if __name__ == '__main__':
    main()
