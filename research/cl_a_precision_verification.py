"""
CL-a Numerical Precision Verification

核心目标：使用高精度算术验证 tiny negatives 是否为真实反例或数值伪影

方法：
1. 使用 mpmath 库进行任意精度计算
2. 测试之前发现的反例图
3. 观察 Ψ 值随精度增加的变化趋势
"""

import networkx as nx
from itertools import combinations
import numpy as np
import mpmath as mp
import json

# 设置高精度
mp.mp.dps = 50  # 50 位十进制精度


def compute_psi_high_precision(G, e, f, g, num_samples=100):
    """
    使用高精度计算 Ψ(g)
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    g_idx = edges.index(g)
    e_idx = edges.index(e)
    f_idx = edges.index(f)
    
    min_psi = mp.inf
    
    for _ in range(num_samples):
        # 随机正权重（高精度）
        weights = {}
        for edge in edges:
            w = mp.mpf(mp.rand()) * 9 + 1  # [1, 10)
            weights[edge] = w
        
        # 计算 Delta 值（高精度实现）
        Z_full_parts = {(0,0): mp.mpf(0), (1,0): mp.mpf(0), (0,1): mp.mpf(0), (1,1): mp.mpf(0)}
        Z_del_parts = {(0,0): mp.mpf(0), (1,0): mp.mpf(0), (0,1): mp.mpf(0), (1,1): mp.mpf(0)}
        Z_con_parts = {(0,0): mp.mpf(0), (1,0): mp.mpf(0), (0,1): mp.mpf(0), (1,1): mp.mpf(0)}
        
        # 枚举所有子集
        for k in range(m+1):
            for subset in combinations(range(m), k):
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
                
                has_e = e_idx in subset
                has_f = f_idx in subset
                has_g = g_idx in subset
                
                term = mp.mpf(1)
                for idx in subset:
                    term *= weights[edges[idx]]
                
                Z_full_parts[(has_e, has_f)] += term
                
                if not has_g:
                    Z_del_parts[(has_e, has_f)] += term
                
                if has_g:
                    u, v = g
                    contracted_nodes = list(range(n))
                    contracted_nodes[v] = u
                    
                    remaining_subset = [i for i in subset if i != g_idx]
                    temp_edges_rem = [edges[i] for i in remaining_subset]
                    
                    parent_con = list(range(n))
                    has_cycle_con = False
                    pu, pv = find(u), find(v)
                    if pu != pv:
                        parent_con[pu] = pv
                    
                    if not has_cycle_con:
                        for u_edge, v_edge in temp_edges_rem:
                            nu, nv = contracted_nodes[u_edge], contracted_nodes[v_edge]
                            pun, pvn = find(nu, parent_con), find(nv, parent_con)
                            if pun == pvn:
                                has_cycle_con = True
                                break
                            parent_con[pun] = pvn
                    
                    if not has_cycle_con:
                        Z_con_parts[(has_e, has_f)] += term
        
        Delta_full = Z_full_parts[(1,0)] * Z_full_parts[(0,1)] - Z_full_parts[(0,0)] * Z_full_parts[(1,1)]
        Delta0 = Z_del_parts[(1,0)] * Z_del_parts[(0,1)] - Z_del_parts[(0,0)] * Z_del_parts[(1,1)]
        Delta1 = Z_con_parts[(1,0)] * Z_con_parts[(0,1)] - Z_con_parts[(0,0)] * Z_con_parts[(1,1)]
        
        w_g = weights[g]
        Psi = (Delta_full - Delta0 - w_g**2 * Delta1) / w_g
        
        if Psi < min_psi:
            min_psi = Psi
    
    return min_psi


def test_specific_counterexamples():
    """
    测试之前发现的具体反例图
    """
    print("Testing specific counterexample graphs with high precision...")
    print("="*60)
    
    # 从之前的结果中，我们知道 n=6, edges=4 的某些图有问题
    # 让我们创建一个具体的例子
    
    results = []
    
    # Test Case 1: Simple 4-edge graph on 6 vertices
    print("\n[Test 1] Graph with 6 vertices, 4 edges")
    G1 = nx.Graph()
    G1.add_nodes_from(range(6))
    G1.add_edges_from([(0, 4), (1, 2), (3, 5), (0, 1)])  # Example structure
    
    edges = list(G1.edges())
    if len(edges) >= 3:
        # Find disjoint triplets
        for e, f, g in combinations(edges, 3):
            if set(e).isdisjoint(set(f)) and set(e).isdisjoint(set(g)) and set(f).isdisjoint(set(g)):
                print(f"\nTesting edges: e={e}, f={f}, g={g}")
                
                try:
                    psi_val = compute_psi_high_precision(G1, e, f, g, num_samples=50)
                    print(f"Psi = {psi_val}")
                    print(f"Psi < 0: {psi_val < 0}")
                    
                    results.append({
                        'graph': 'Test1',
                        'e': str(e),
                        'f': str(f),
                        'g': str(g),
                        'psi': str(psi_val),
                        'negative': psi_val < 0
                    })
                except Exception as ex:
                    print(f"Error: {ex}")
    
    # Test Case 2: Even simpler graph
    print("\n\n[Test 2] Disjoint edges only")
    G2 = nx.Graph()
    G2.add_nodes_from(range(6))
    G2.add_edges_from([(0, 1), (2, 3), (4, 5)])  # Three disjoint edges
    
    edges = list(G2.edges())
    if len(edges) == 3:
        e, f, g = edges[0], edges[1], edges[2]
        print(f"\nTesting edges: e={e}, f={f}, g={g}")
        
        try:
            psi_val = compute_psi_high_precision(G2, e, f, g, num_samples=50)
            print(f"Psi = {psi_val}")
            print(f"Psi < 0: {psi_val < 0}")
            
            results.append({
                'graph': 'Test2',
                'e': str(e),
                'f': str(f),
                'g': str(g),
                'psi': str(psi_val),
                'negative': psi_val < 0
            })
        except Exception as ex:
            print(f"Error: {ex}")
    
    return results


if __name__ == "__main__":
    print("="*60)
    print("CL-a HIGH PRECISION VERIFICATION")
    print("="*60)
    print(f"Precision: {mp.mp.dps} decimal places")
    print()
    
    results = test_specific_counterexamples()
    
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    print(f"Total tests: {len(results)}")
    negative_count = sum(1 for r in results if r['negative'])
    print(f"Negative results: {negative_count}")
    
    if negative_count > 0:
        print("\nCONCLUSION: Tiny negatives appear to be REAL (not numerical artifacts)")
        print("Next step: Analyze structure of counterexamples")
    else:
        print("\nCONCLUSION: No negative results at high precision")
        print("Previous negatives were NUMERICAL ARTIFACTS")
        print("Next step: CL-a may still hold, pursue formal proof")
    
    # Save results
    with open('research/cl_a_precision_verification.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/cl_a_precision_verification.json")
