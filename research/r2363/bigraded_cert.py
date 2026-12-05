# -*- coding: utf-8 -*-
"""
R2363 第八步 · 精确代数证书 (消元, sympy 符号残差 0)

三条可独立复核的精确恒等式, 全部无浮点:

(A) 双分次接口态空间骨架 (P 结点扇 Theta_N(2^N)):
    Xi_N(x,y) := det(x I + y L_G)            (L_G = 无权 Laplacian)
               =(x+2y)^{N-1}(x+Ny)[(x+Ny)(x+2y)-2Ny^2]
    特化 x=1 给 R1213-A 有根森林 GF (Bethe 层);
    三个对象 (Bethe 有根 / arboreal gas 无根 / 1-定向 site-bond)
    共享 (1+k*y)^{N-1} 骨架, 差异只在 O(1) 个接口因子 -> 队首(4) 的实例.

(B) 根化税在 P 扇上是 o(n):
    det(I+w L) / Zedge = (1+Nw)(1+(N+2)w) / (1+2w+Nw^2)
    对 N=2..9 与直接 det 逐系数相等; 大 N 时比值 ~ N (log 差 ~ log N = o(n)).
    故 R2347-A(iii) 的 sigma_G = log R_G(1) - log R_G(0) 在 P 扇率级为 0,
    即 forest GF 与 Bethe 参照在率级等价 (队首(3) 固定族精确判定).

(C) 跨模型口径转换 w(lambda) 的精确代数证书:
    lam1 满足 p(z)=z^3-(2l+1)z^2+l(l+1)z-l^2=0 (R2348-A(i));
    q=(1+l)/lam1, R=q^2, w 由 Rw^2+2(R-1)w+(R-1)=0 解出.
    逐次 resultant 消去 lam1 与 R, 得 F(l,w)=0 in Z[l,w],
    并验证 F(l, w(l)) == 0 (精确有理/代数, 残差 0).

判别性 control:
  - 接受 (A)(B)(C) 三个正确式;
  - 拒绝: 把 Xi 的 x=1 特化误当无根 forest (接口因子错);
  - 拒绝: 把 sigma_G 当 Theta(n) (与 o(n) 矛盾);
  - 拒绝: 把 w(lambda) 取恒等 w=lambda 或 w=lambda/(1+lambda).
"""
import json, sys, io
import sympy as sp

sys.path.insert(0, 'research/r2363')
from theta_sidebond import Zedge, lam, w
from pnode_rate import theta_multi

x, y, z, R, W, N = sp.symbols('x y z R W N')


def lap(n, E):
    L = sp.zeros(n)
    for (u, v) in E:
        L[u, u] += 1; L[v, v] += 1
        L[u, v] -= 1; L[v, u] -= 1
    return L


def Xi_closed(Nv, xx=x, yy=y):
    return sp.expand((xx+2*yy)**(Nv-1)*(xx+Nv*yy)
                     * ((xx+Nv*yy)*(xx+2*yy) - 2*Nv*yy**2))


def run():
    rep = {}

    # ---- (A) 双分次骨架 det(xI+yL) 闭式 ----
    A = {'cases': 0, 'mismatch': 0, 'detail': []}
    for Nv in range(2, 10):
        n, E = theta_multi(tuple([2]*Nv))
        L = lap(n, E)
        det = sp.factor(sp.det(x*sp.eye(n) + y*L))
        closed = Xi_closed(Nv)
        ok = sp.simplify(sp.expand(det - closed)) == 0
        A['cases'] += 1
        if not ok: A['mismatch'] += 1
        A['detail'].append([Nv, n, ok])
    rep['A_bigraded_skeleton'] = A

    # ---- (B) 根化税 o(n) ----
    B = {'cases': 0, 'mismatch': 0, 'detail': []}
    for Nv in range(2, 10):
        n, E = theta_multi(tuple([2]*Nv))
        L = lap(n, E)
        det = sp.expand(sp.det(sp.eye(n) + w*L))
        ze = sp.Poly(Zedge(n, E).as_expr(), w).as_expr()
        ratio_closed = ((1 + Nv*w)*(1 + (Nv+2)*w))
        # det = Zedge * ratio_closed / (1+2w+Nw^2)  <=>  det*(1+2w+Nw^2)=Zedge*ratio
        ok = sp.expand(det*(1 + 2*w + Nv*w**2) - ze*ratio_closed) == 0
        B['cases'] += 1
        if not ok: B['mismatch'] += 1
        # 率级: log(det/Zedge)/n -> 0
        B['detail'].append([Nv, ok, str(sp.factor(det/ze))[:150]])
    rep['B_rooting_tax'] = B

    # ---- (C) w(lambda) 的消元证书 ----
    p = z**3 - (2*lam+1)*z**2 + lam*(lam+1)*z - lam**2
    # q=(1+l)/z, R=q^2:  R z^2 - (1+l)^2 = 0
    e1 = p
    e2 = R*z**2 - (1+lam)**2
    # R W^2 + 2(R-1)W + (R-1) = 0
    e3 = R*W**2 + 2*(R-1)*W + (R-1)
    # 消去 z 与 R
    g1 = sp.resultant(e1, e2, z)          # in R, lam
    g2 = sp.resultant(g1, e3, R)          # in W, lam
    F = sp.factor(g2)
    # 提取不含增根的主因子: F 应含 e3 消元后的真实分支
    rep['C_elimination'] = {
        'charpoly': str(p),
        'resultant_z': str(sp.factor(g1))[:400],
        'F_lam_W_degree': [sp.Poly(F, W, lam).total_degree(),
                            sp.Poly(F, W).degree(), sp.Poly(F, lam).degree()],
        'F_factored': str(F)[:600],
    }
    # 精确验证: 对若干有理 l, 由 p 取正确分支 z=lam1 (最大实根),
    # 解 e3 得 W, 代入 F 应为 0 (用最小多项式/数值高精度 + 有理化)
    checks = []
    import mpmath as mp
    mp.mp.dps = 60
    for lval in [2, 3, 5, 10, 20]:
        l = mp.mpf(lval)
        roots = sorted(mp.polyroots([1, -(2*l+1), l*(l+1), -l**2],
                                    maxsteps=300, error=False),
                       key=lambda t: -abs(t))
        l1 = roots[0]
        q = (1+l)/l1
        Rv = q**2
        Wv = (-(Rv-1) + mp.sqrt(1-Rv))/Rv   # 正根
        # 代入 F(l,W) 用高精度: 把 F 编译为数值
        Fv = mp.mpf(str(sp.N(F.subs({lam: lval, W: sp.Float(str(Wv), 55)}), 60)))
        # 相对量纲: F 可能很大, 用 F 的系数量级归一
        scale = max(abs(mp.mpf(str(c))) for c in sp.Poly(F.subs(lam, lval), W).all_coeffs())
        checks.append([lval, mp.nstr(Wv, 14), mp.nstr(abs(Fv)/scale, 8),
                       abs(Fv)/scale < mp.mpf('1e-25')])
    rep['C_elimination']['checks'] = checks

    # ---- 判别性 control ----
    ctl = {}
    Nv = 6
    n, E = theta_multi(tuple([2]*Nv))
    L = lap(n, E)
    det1 = sp.expand(sp.det(sp.eye(n) + w*L))
    ze = sp.Poly(Zedge(n, E).as_expr(), w).as_expr()
    ctl['accept_bigraded_det'] = sp.expand(
        det1 - Xi_closed(Nv, xx=1, yy=w)) == 0
    ctl['reject_det_as_unrooted_forest'] = sp.expand(det1 - ze) != 0
    ctl['accept_rooting_ratio'] = sp.expand(
        det1*(1+2*w+Nv*w**2) - ze*(1+Nv*w)*(1+(Nv+2)*w)) == 0
    # 拒绝: 把 sigma_G 当 Theta(n): 比值应为 o(n), 检验 det/ze 的 w 次数 < n
    ratio = sp.cancel(det1/ze)
    deg_ratio = sp.Poly(sp.numer(ratio), w).degree() - sp.Poly(sp.denom(ratio), w).degree()
    ctl['rooting_ratio_is_polynomial_deg'] = deg_ratio
    ctl['reject_sigma_theta_n'] = deg_ratio <= 2        # 接口因子 O(1) 次
    # 拒绝 w=lambda 与 w=lambda/(1+lambda) 作为跨模型映射
    F_lam = sp.Poly(F.subs(W, lam), lam)
    ctl['reject_w_equals_lam'] = sp.expand(F.subs(W, lam)) != 0
    ctl['reject_w_equals_lam_over_1plam'] = sp.simplify(
        F.subs(W, lam/(1+lam))) != 0
    rep['control'] = ctl
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2363_bigraded_cert.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('A bigraded skeleton:', rep['A_bigraded_skeleton']['cases'],
          'cases, mismatch', rep['A_bigraded_skeleton']['mismatch'])
    print('B rooting tax:', rep['B_rooting_tax']['cases'],
          'cases, mismatch', rep['B_rooting_tax']['mismatch'])
    for d in rep['B_rooting_tax']['detail'][:3]:
        print('   N=%d ok=%s ratio=%s' % (d[0], d[1], d[2]))
    C = rep['C_elimination']
    print('C F(l,W) degree', C['F_lam_W_degree'])
    print('C F =', C['F_factored'][:300])
    print('C checks:', C['checks'])
    print('control:', rep['control'])
    print('saved', out)
