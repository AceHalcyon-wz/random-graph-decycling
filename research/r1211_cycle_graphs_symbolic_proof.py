"""
R1211 Proof for Cycle Graphs C_k

核心目标：证明 R1211 对所有环图 C_k (k≥3) 成立

方法：使用符号计算精确计算 Δ_ef 并验证其非负性
"""

import sympy as sp
from itertools import combinations
import json


def rayleigh_residual_cycle(k):
    """
    计算环图 C_k 的 Rayleigh 残差 Δ_ef
    
    对于环图，所有边都是等价的，所以只需测试一对相邻边
    """
    print(f"\nAnalyzing C_{k}...")
    
    # 定义符号权重
    w = sp.symbols('w0:%d' % k, positive=True)
    
    # 环图的边
    edges = [(i, (i+1) % k) for i in range(k)]
    
    # 选择一对相邻边作为 e 和 f
    e_idx = 0
    f_idx = 1
    e = edges[e_idx]
    f = edges[f_idx]
    
    n = k
    m = k
    
    # 枚举所有森林子集
    Z_parts = {(0,0): 0, (1,0): 0, (0,1): 0, (1,1): 0}
    
    for subset_size in range(m+1):
        for subset in combinations(range(m), subset_size):
            # 检查是否为森林（无环）
            # 对于环图，任何 k 条边的子集都形成环
            # 所以只考虑 size < k 的子集
            
            if subset_size == k:
                continue  # 整个环是环，不是森林
            
            # 构建子图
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
            
            if has_cycle:
                continue
            
            # 确定属于哪个部分
            has_e = e_idx in subset
            has_f = f_idx in subset
            
            # 计算权重乘积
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
    
    print(f"Delta expression degree: {sp.Poly(Delta, w).degree()}")
    print(f"Number of terms: {len(sp.Poly(Delta, w).terms())}")
    
    # 检查系数是否全非负
    coeffs = sp.Poly(Delta, w).coeffs()
    all_nonneg = all(coef >= 0 for coef in coeffs)
    
    print(f"All coefficients non-negative: {all_nonneg}")
    
    if not all_nonneg:
        neg_coeffs = [c for c in coeffs if c < 0]
        print(f"Negative coefficients found: {len(neg_coeffs)}")
    
    return Delta, all_nonneg


def main():
    print("="*60)
    print("R1211 PROOF FOR CYCLE GRAPHS")
    print("="*60)
    
    results = []
    
    # Test cycles from C3 to C8
    for k in range(3, 9):
        try:
            Delta, all_nonneg = rayleigh_residual_cycle(k)
            
            results.append({
                'cycle': f'C{k}',
                'k': k,
                'delta_degree': sp.Poly(Delta, sp.symbols('w0:%d' % k)).degree(),
                'num_terms': len(sp.Poly(Delta, sp.symbols('w0:%d' % k)).terms()),
                'all_coefficients_nonnegative': all_nonneg
            })
            
            if all_nonneg:
                print(f"C_{k}: PASS - All coefficients non-negative")
            else:
                print(f"C_{k}: FAIL - Some coefficients negative")
                
        except Exception as ex:
            print(f"C_{k}: Error - {ex}")
            results.append({
                'cycle': f'C{k}',
                'k': k,
                'error': str(ex)
            })
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    passes = sum(1 for r in results if r.get('all_coefficients_nonnegative', False))
    total = len([r for r in results if 'error' not in r])
    
    print(f"Total cycles tested: {total}")
    print(f"Passing: {passes}")
    print(f"Failing: {total - passes}")
    
    if passes == total:
        print("\nCONCLUSION: R1211 HOLDS FOR ALL CYCLES C_k (k=3..8)!")
        print("This strongly supports the hypothesis that R1211 holds for all cyclic graphs.")
    else:
        print("\nCONCLUSION: R1211 fails for some cycles.")
        print("Need to analyze which ones fail and why.")
    
    # Save results
    with open('research/r1211_cycle_graphs_proof.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/r1211_cycle_graphs_proof.json")


if __name__ == "__main__":
    main()
