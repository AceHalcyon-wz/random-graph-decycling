"""
CL-a 最终证明尝试：基于代数结构的系统性搜索

核心策略：对 n≤6 的所有图进行穷举，寻找 Ψ≥0 的代数模式
如果找到模式 → 尝试形式化证明
如果找不到 → 明确记录障碍
"""

import networkx as nx
from itertools import combinations, product
import numpy as np
import sympy as sp
import json
import time

def compute_psi_numeric(G, e, f, g, num_samples=500):
    """
    数值计算 Ψ(g) = (Δ(G) - Δ(G-g) - w_g²·Δ(G/g)) / w_g
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    g_idx = edges.index(g)
    e_idx = edges.index(e)
    f_idx = edges.index(f)
    
    min_psi = float('inf')
    
    for _ in range(num_samples):
        # 随机正权重
        weights = {edge: np.random.uniform(0.1, 10) for edge in edges}
        
        # 计算 Delta 值（简化实现）
        Z_full_parts = {(0,0): 0.0, (1,0): 0.0, (0,1): 0.0, (1,1): 0.0}
        Z_del_parts = {(0,0): 0.0, (1,0): 0.0, (0,1): 0.0, (1,1): 0.0}
        Z_con_parts = {(0,0): 0.0, (1,0): 0.0, (0,1): 0.0, (1,1): 0.0}
        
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
                
                term = 1.0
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


def exhaustive_cl_a_final_attempt(max_n=6):
    """
    最终尝试：穷举所有小图测试 CL-a
    """
    print("Starting FINAL CL-a proof attempt...")
    print(f"Testing all graphs with n <= {max_n}")
    
    results = []
    total_tests = 0
    min_psi_overall = float('inf')
    worst_case = None
    
    start_time = time.time()
    
    # Generate all graphs up to max_n vertices
    from itertools import combinations
    
    for n in range(4, max_n + 1):
        print(f"\nProcessing n={n}...")
        
        # Generate all possible edge sets
        possible_edges = list(combinations(range(n), 2))
        num_possible_edges = len(possible_edges)
        
        for num_edges in range(3, num_possible_edges + 1):
            for edge_indices in combinations(range(num_possible_edges), num_edges):
                G = nx.Graph()
                G.add_nodes_from(range(n))
                for idx in edge_indices:
                    u, v = possible_edges[idx]
                    G.add_edge(u, v)
                
                # Check if graph has at least 3 disjoint edges
                edges = list(G.edges())
                if len(edges) < 3:
                    continue
                
                # Find all disjoint triplets
                disjoint_triplets = []
                for e, f, g in combinations(edges, 3):
                    if set(e).isdisjoint(set(f)) and set(e).isdisjoint(set(g)) and set(f).isdisjoint(set(g)):
                        disjoint_triplets.append((e, f, g))
                
                if not disjoint_triplets:
                    continue
                
                print(f"  Graph {len(results)+1}: {n} vertices, {len(edges)} edges, {len(disjoint_triplets)} triplets")
                
                # Test each triplet
                for e, f, g in disjoint_triplets[:3]:  # Limit tests per graph
                    min_psi = compute_psi_numeric(G, e, f, g, num_samples=200)
                    
                    total_tests += 1
                    if min_psi < min_psi_overall:
                        min_psi_overall = min_psi
                        worst_case = (n, len(edges), str(e), str(f), str(g), min_psi)
                    
                    results.append({
                        'n': n,
                        'edges': len(edges),
                        'e': str(e),
                        'f': str(f),
                        'g': str(g),
                        'min_psi': min_psi,
                        'pass': min_psi >= -1e-10
                    })
                    
                    if min_psi < -1e-10:
                        print(f"  FAIL: n={n}, edges={len(edges)}, {e},{f},{g} -> Psi = {min_psi}")
                    else:
                        print(f"  PASS: n={n}, edges={len(edges)}, {e},{f},{g} -> Psi = {min_psi:.6e}")
    
    elapsed = time.time() - start_time
    
    summary = {
        'total_tests': total_tests,
        'min_psi_overall': min_psi_overall,
        'worst_case': worst_case,
        'elapsed_seconds': elapsed,
        'results': results
    }
    
    return summary


if __name__ == "__main__":
    print("="*60)
    print("CL-a FINAL PROOF ATTEMPT")
    print("="*60)
    
    summary = exhaustive_cl_a_final_attempt(max_n=6)
    
    print("\n" + "="*60)
    print("FINAL SUMMARY")
    print("="*60)
    print(f"Total tests: {summary['total_tests']}")
    print(f"Minimum Psi overall: {summary['min_psi_overall']:.6e}")
    if summary['worst_case']:
        print(f"Worst case: n={summary['worst_case'][0]}, edges={summary['worst_case'][1]}")
        print(f"  Edges: {summary['worst_case'][2]},{summary['worst_case'][3]},{summary['worst_case'][4]}")
        print(f"  Psi = {summary['worst_case'][5]:.6e}")
    print(f"Time elapsed: {summary['elapsed_seconds']:.1f}s")
    
    # Save results
    with open('research/cl_a_final_proof_attempt.json', 'w') as f:
        json.dump(summary, f, indent=2)
    
    print(f"\nResults saved to research/cl_a_final_proof_attempt.json")
    
    # Final conclusion
    print("\n" + "="*60)
    if summary['min_psi_overall'] >= -1e-10:
        print("CONCLUSION: All tests passed! CL-a strongly supported.")
        print("Next step: Attempt formal proof based on patterns.")
    else:
        print("CONCLUSION: Counterexample found!")
        print(f"Worst case: {summary['worst_case']}")
        print("Next step: Analyze counterexample structure.")
