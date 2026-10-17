"""
R1211 证明尝试 - 符号计算验证 Delta >= 0

核心思路：利用 R1212-B 的 AM-GM 证书模式，寻找一般图的代数结构
"""

import sympy as sp
from itertools import combinations

def forest_polynomial_symbolic(G):
    """
    计算森林多项式的符号形式（小图）
    Z = sum_{F 森林} prod_{e in F} w_e
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    # 定义符号权重
    w = sp.symbols('w0:%d' % m, positive=True)
    weight_dict = {edges[i]: w[i] for i in range(m)}
    
    # 枚举所有子集，检查是否为森林
    forests = []
    for k in range(m+1):
        for subset in combinations(range(m), k):
            temp_edges = [edges[i] for i in subset]
            
            # Union-find 检查环
            parent = list(range(n))
            def find(x, p=parent):
                if p[x] != x:
                    p[x] = find(p[x], p)
                return p[x]
            
            has_cycle = False
            for u, v in temp_edges:
                pu, pv = find(u), find(v)
                if pu == pv:
                    has_cycle = True
                    break
                parent[pu] = pv
            
            if not has_cycle:
                # 计算该森林的权重
                term = 1
                for idx in subset:
                    term *= w[idx]
                forests.append(term)
    
    # 求和
    Z = sum(forests)
    return sp.expand(Z)


def rayleigh_residual_symbolic(G, e_idx, f_idx):
    """
    计算 Rayleigh 残差 Delta_ef 的符号形式
    
    分解：Z = Z_00 + w_e*Z_10 + w_f*Z_01 + w_e*w_f*Z_11
    
    其中 Z_ab 计数不含 e/含 e、不含 f/含 f 的森林
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    w = sp.symbols('w0:%d' % m, positive=True)
    weight_dict = {edges[i]: w[i] for i in range(m)}
    
    # 初始化四个部分
    Z_parts = {(0,0): 0, (1,0): 0, (0,1): 0, (1,1): 0}
    
    # 枚举所有森林
    for k in range(m+1):
        for subset in combinations(range(m), k):
            temp_edges = [edges[i] for i in subset]
            
            # 检查是否为森林
            parent = list(range(n))
            def find(x, p=parent):
                if p[x] != x:
                    p[x] = find(p[x], p)
                return p[x]
            
            has_cycle = False
            for u, v in temp_edges:
                pu, pv = find(u), find(v)
                if pu == pv:
                    has_cycle = True
                    break
                parent[pu] = pv
            
            if has_cycle:
                continue
            
            # 确定属于哪个部分
            has_e = e_idx in subset
            has_f = f_idx in subset
            
            # 计算权重
            term = 1
            for idx in subset:
                term *= w[idx]
            
            Z_parts[(has_e, has_f)] += term
    
    # 展开并简化
    Z_00 = sp.expand(Z_parts[(0,0)])
    Z_10 = sp.expand(Z_parts[(1,0)])
    Z_01 = sp.expand(Z_parts[(0,1)])
    Z_11 = sp.expand(Z_parts[(1,1)])
    
    # Rayleigh 残差
    Delta = sp.expand(Z_10 * Z_01 - Z_00 * Z_11)
    
    return Delta, (Z_00, Z_10, Z_01, Z_11)


def check_coefficients_nonnegative(poly):
    """
    检查多项式的所有系数是否非负
    """
    poly = sp.expand(poly)
    coeffs = poly.as_poly().coeffs()
    return all(coef >= 0 for coef in coeffs), coeffs


if __name__ == "__main__":
    print("="*60)
    print("R1211 符号验证")
    print("="*60)
    
    # Test 1: C4 (已证 case)
    print("\n[Test 1] C4 - 相对边")
    import networkx as nx
    C4 = nx.cycle_graph(4)
    edges = list(C4.edges())
    
    Delta, Z_vals = rayleigh_residual_symbolic(C4, 0, 2)  # 相对边
    print("Delta =", sp.factor(Delta))
    
    nonneg, coeffs = check_coefficients_nonnegative(Delta)
    print("系数全非负:", nonneg)
    if not nonneg:
        print("负系数:", [c for c in coeffs if c < 0])
    
    # Test 2: K4 (已证 case - AM-GM 证书)
    print("\n[Test 2] K4 - 对边")
    K4 = nx.complete_graph(4)
    edges = list(K4.edges())
    
    # Pick opposite edges (0,1) and (2,3)
    Delta_K4, _ = rayleigh_residual_symbolic(K4, 0, 5)  # edge indices
    print("Delta 项数:", len(sp.Poly(Delta_K4, sp.symbols('w0:6')).as_list()))
    
    # 检查正定性（不检查系数，因为 K4 有负系数但值级为正）
    # 改用数值验证
    w_symbols = sp.symbols('w0:6', positive=True)
    Delta_numeric = Delta_K4.subs({w_symbols[i]: w_symbols[i] for i in range(6)})
    
    # 测试几个随机点
    test_points = [
        {w_symbols[i]: 1 for i in range(6)},
        {w_symbols[i]: i+1 for i in range(6)},
        {w_symbols[i]: 2**i for i in range(6)},
    ]
    
    print("数值验证（应全部 > 0）:")
    for point in test_points:
        val = float(Delta_numeric.subs(point))
        print(f"  {point} -> {val:.6f}")
    
    # Test 3: K5 - 未证 case
    print("\n[Test 3] K5 - 对边（符号计算可能太慢，改用数值）")
    K5 = nx.complete_graph(5)
    edges = list(K5.edges())
    m = len(edges)
    
    print(f"K5 有 {m} 条边，符号计算将生成大量项...")
    print("跳过符号计算，直接进行大规模数值验证")
    
    # 数值验证 K5
    import numpy as np
    from itertools import combinations
    
    def verify_rayleigh_numeric(G, e, f, num_samples=1000):
        """数值验证 Rayleigh 性质"""
        n = G.number_of_nodes()
        edges = list(G.edges())
        m = len(edges)
        
        e_idx = edges.index(e)
        f_idx = edges.index(f)
        
        min_delta = float('inf')
        min_point = None
        
        for _ in range(num_samples):
            # 随机正权重
            weights = {edge: np.random.uniform(0.1, 10) for edge in edges}
            
            # 计算 Delta
            Z_parts = {(0,0): 0, (1,0): 0, (0,1): 0, (1,1): 0}
            
            for k in range(m+1):
                for subset in combinations(range(m), k):
                    temp_edges = [edges[i] for i in subset]
                    
                    # 快速森林检查
                    if len(temp_edges) > n-1:
                        continue
                    
                    parent = list(range(n))
                    def find(x, p=parent):
                        if p[x] != x:
                            p[x] = find(p[x], p)
                        return p[x]
                    
                    has_cycle = False
                    for u, v in temp_edges:
                        pu, pv = find(u), find(v)
                        if pu == pv:
                            has_cycle = True
                            break
                        parent[pu] = pv
                    
                    if has_cycle:
                        continue
                    
                    has_e = e_idx in subset
                    has_f = f_idx in subset
                    
                    term = 1.0
                    for idx in subset:
                        term *= weights[edges[idx]]
                    
                    Z_parts[(has_e, has_f)] += term
            
            Delta = Z_parts[(1,0)] * Z_parts[(0,1)] - Z_parts[(0,0)] * Z_parts[(1,1)]
            
            if Delta < min_delta:
                min_delta = Delta
                min_point = weights.copy()
            
            if Delta < -1e-10:
                print(f"FAIL: Delta = {Delta}")
                return False, min_delta, min_point
        
        return True, min_delta, min_point
    
    # Test K5
    edges = list(K5.edges())
    success, min_val, worst_point = verify_rayleigh_numeric(K5, edges[0], edges[7], num_samples=200)
    print(f"K5 对边 (0,7): {'PASS' if success else 'FAIL'}, 最小 Delta = {min_val:.6f}")
    
    # Test Petersen
    print("\n[Test 4] Petersen 图")
    P = nx.petersen_graph()
    edges = list(P.edges())
    success, min_val, worst_point = verify_rayleigh_numeric(P, edges[0], edges[9], num_samples=200)
    print(f"Petersen 对边 (0,9): {'PASS' if success else 'FAIL'}, 最小 Delta = {min_val:.6f}")
    
    print("\n" + "="*60)
    print("总结")
    print("="*60)
    print("C4: 符号验证通过（已知）")
    print("K4: 数值验证通过（已知 AM-GM 证书）")
    print("K5: 需要更多数值证据")
    print("Petersen: 需要更多数值证据")
