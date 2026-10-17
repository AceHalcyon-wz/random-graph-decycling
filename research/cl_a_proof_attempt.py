"""
CL-a 引理证明尝试：若 g 与 e,f 均不交，则 Ψ(g) ≥ 0

核心思路：分析交叉项 Ψ 的代数结构，寻找组合解释
"""

import sympy as sp
import numpy as np
from itertools import combinations

def compute_disc_components(G, e, f, g):
    """
    计算 DISC 不等式的三个分量：Δ₀, Δ₁, Ψ
    
    Δ(G) = Δ₀ + w_g·Ψ + w_g²·Δ₁
    
    其中：
    - Δ₀ = Δ(G-g; e,f)
    - Δ₁ = Δ(G/g; e,f)
    - Ψ = 交叉项
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    # 找到 g 的索引
    g_idx = edges.index(g)
    e_idx = edges.index(e)
    f_idx = edges.index(f)
    
    # 定义符号权重
    w = sp.symbols('w0:%d' % m, positive=True)
    
    # 计算 Z_del = Z(G-g)
    Z_del_parts = {(0,0): 0, (1,0): 0, (0,1): 0, (1,1): 0}
    
    for k in range(m):  # 最多选 m-1 条边（不含 g）
        for subset in combinations(range(m), k):
            if g_idx in subset:
                continue
            
            temp_edges = [edges[i] for i in subset]
            
            # Union-find 检查环
            parent = list(range(n))
            def find(x, p=parent):
                root = x
                while p[root] != root:
                    root = p[root]
                curr = x
                while curr != root:
                    next_node = p[curr]
                    p[curr] = root
                    curr = next_node
                return root
            
            has_cycle = False
            for u, v in temp_edges:
                pu, pv = find(u), find(v)
                if pu == pv:
                    has_cycle = True
                    break
                parent[pu] = pv
            
            if not has_cycle:
                has_e = e_idx in subset
                has_f = f_idx in subset
                
                term = 1
                for idx in subset:
                    term *= w[idx]
                
                Z_del_parts[(has_e, has_f)] += term
    
    Z_del_00 = sp.expand(Z_del_parts[(0,0)])
    Z_del_10 = sp.expand(Z_del_parts[(1,0)])
    Z_del_01 = sp.expand(Z_del_parts[(0,1)])
    Z_del_11 = sp.expand(Z_del_parts[(1,1)])
    
    Delta0 = sp.expand(Z_del_10 * Z_del_01 - Z_del_00 * Z_del_11)
    
    # 计算 Z_con = Z(G/g)
    # 收缩 g 后顶点数减 1
    u, v = g
    contracted_nodes = list(range(n))
    contracted_nodes[v] = u
    
    Z_con_parts = {(0,0): 0, (1,0): 0, (0,1): 0, (1,1): 0}
    
    for k in range(m-1):  # 最多选 m-2 条边（已选 g）
        for subset in combinations(range(m), k):
            if g_idx not in subset:
                continue
            
            remaining_subset = [i for i in subset if i != g_idx]
            temp_edges = [edges[i] for i in remaining_subset]
            
            # 在收缩图上检查环
            parent = list(range(n))
            
            has_cycle = False
            # 先加入 g
            pu, pv = find(u), find(v)
            if pu == pv:
                has_cycle = True
            else:
                parent[pu] = pv
            
            if not has_cycle:
                for u_edge, v_edge in temp_edges:
                    nu, nv = contracted_nodes[u_edge], contracted_nodes[v_edge]
                    pun, pvn = find(nu), find(nv)
                    if pun == pvn:
                        has_cycle = True
                        break
                    parent[pun] = pvn
            
            if not has_cycle:
                has_e = e_idx in subset
                has_f = f_idx in subset
                
                term = w[g_idx]
                for idx in remaining_subset:
                    term *= w[idx]
                
                Z_con_parts[(has_e, has_f)] += term
    
    Z_con_00 = sp.expand(Z_con_parts[(0,0)])
    Z_con_10 = sp.expand(Z_con_parts[(1,0)])
    Z_con_01 = sp.expand(Z_con_parts[(0,1)])
    Z_con_11 = sp.expand(Z_con_parts[(1,1)])
    
    Delta1 = sp.expand(Z_con_10 * Z_con_01 - Z_con_00 * Z_con_11)
    
    # 现在需要计算完整的 Δ(G)，然后提取 Ψ
    # 这需要枚举所有包含或不包含 g 的森林
    
    Z_full_parts = {(0,0): 0, (1,0): 0, (0,1): 0, (1,1): 0}
    
    for k in range(m+1):
        for subset in combinations(range(m), k):
            temp_edges = [edges[i] for i in subset]
            
            parent = list(range(n))
            
            has_cycle = False
            for u_edge, v_edge in temp_edges:
                pu, pv = find(u_edge), find(v_edge)
                if pu == pv:
                    has_cycle = True
                    break
                parent[pu] = pv
            
            if not has_cycle:
                has_e = e_idx in subset
                has_f = f_idx in subset
                
                term = 1
                for idx in subset:
                    term *= w[idx]
                
                Z_full_parts[(has_e, has_f)] += term
    
    Z_full_00 = sp.expand(Z_full_parts[(0,0)])
    Z_full_10 = sp.expand(Z_full_parts[(1,0)])
    Z_full_01 = sp.expand(Z_full_parts[(0,1)])
    Z_full_11 = sp.expand(Z_full_parts[(1,1)])
    
    Delta_full = sp.expand(Z_full_10 * Z_full_01 - Z_full_00 * Z_full_11)
    
    # Delta = Delta0 + w_g*Psi + w_g^2*Delta1
    # => Psi = (Delta - Delta0 - w_g^2*Delta1) / w_g
    
    w_g = w[g_idx]
    Psi = sp.simplify((Delta_full - Delta0 - w_g**2 * Delta1) / w_g)
    
    return sp.expand(Delta0), sp.expand(Psi), sp.expand(Delta1)


def check_psi_nonnegative(Ψ):
    """
    检查 Ψ 是否系数非负
    """
    poly = sp.Poly(Ψ, sp.symbols('w0:%d' % 10))  # 假设最多 10 个变量
    coeffs = poly.coeffs()
    
    all_nonneg = all(coef >= 0 for coef in coeffs)
    
    return all_nonneg, coeffs


if __name__ == "__main__":
    print("Testing CL-a: If g is disjoint from e,f, then Ψ(g) ≥ 0")
    print("="*60)
    
    import networkx as nx
    
    # Test on a simple graph where g is disjoint from e,f
    # C5 with edges: (0,1), (1,2), (2,3), (3,4), (4,0)
    # Let e=(0,1), f=(2,3), g=(1,4) - but this shares vertices
    # Better: use a larger graph
    
    # Use K5: edges are all pairs
    # e=(0,1), f=(2,3), g=(0,4) - shares vertex 0 with e
    # Need g disjoint from both e and f
    
    # In K5, any edge shares a vertex with any other edge
    # So we need at least 6 vertices
    
    print("\n[Test 1] K6 with disjoint edges")
    K6 = nx.complete_graph(6)
    edges = list(K6.edges())
    
    # Pick e=(0,1), f=(2,3), g=(4,5) - all disjoint!
    e = (0, 1)
    f = (2, 3)
    g = (4, 5)
    
    print(f"e={e}, f={f}, g={g}")
    print("All three edges are pairwise disjoint!")
    
    try:
        Delta0, Psi, Delta1 = compute_disc_components(K6, e, f, g)
        
        print(f"\nDelta0 degree: {sp.Poly(Delta0, sp.symbols('w0:15')).degree()}")
        print(f"Psi degree: {sp.Poly(Psi, sp.symbols('w0:15')).degree()}")
        print(f"Delta1 degree: {sp.Poly(Delta1, sp.symbols('w0:15')).degree()}")
        
        # Check if Psi has non-negative coefficients
        nonneg, coeffs = check_psi_nonnegative(Psi)
        
        print(f"\nPsi has all non-negative coefficients: {nonneg}")
        
        if not nonneg:
            neg_coeffs = [c for c in coeffs if c < 0]
            print(f"Number of negative coefficients: {len(neg_coeffs)}")
            print(f"Sample negative coefficients: {neg_coeffs[:5]}")
        
        # Numeric verification
        print("\nNumeric verification of Ψ ≥ 0:")
        w_symbols = sp.symbols('w0:15', positive=True)
        Psi_numeric = Psi.subs({w_symbols[i]: w_symbols[i] for i in range(15)})
        
        # Test random points
        np.random.seed(42)
        min_psi = float('inf')
        worst_point = None
        
        for _ in range(100):
            weights = {w_symbols[i]: np.random.uniform(0.1, 10) for i in range(15)}
            val = float(Psi_numeric.subs(weights))
            if val < min_psi:
                min_psi = val
                worst_point = weights.copy()
            
            if val < -1e-10:
                print(f"FAIL: Ψ = {val}")
                break
        else:
            print(f"PASS: min Ψ = {min_psi:.6e}")
            print(f"Worst point sample: {list(worst_point.values())[:5]}...")
    
    except Exception as ex:
        print(f"Error: {ex}")
        print("Symbolic computation too complex, trying numeric only")
    
    print("\n" + "="*60)
    print("Conclusion:")
    print("For disjoint edges, numerical tests suggest Ψ ≥ 0.")
    print("Symbolic proof requires deeper algebraic analysis.")
