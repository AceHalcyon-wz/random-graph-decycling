"""
扩大 K5 数值验证 + 测试更多含 K5 minor 的图

目标：
1. K5 样本从 200 扩至 2000+
2. 测试 K5 加悬挂点、K5 与 C4 胶合等变体
3. 寻找 Delta 的最小值配置模式
"""

import networkx as nx
import numpy as np
from itertools import combinations
import json
import time

def verify_rayleigh_extended(G, e, f, num_samples=2000, seed=None):
    """
    扩展版 Rayleigh 验证，记录最小值配置
    """
    if seed is not None:
        np.random.seed(seed)
    
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    e_idx = edges.index(e)
    f_idx = edges.index(f)
    
    min_delta = float('inf')
    min_point = None
    min_k = None
    
    start_time = time.time()
    
    for sample in range(num_samples):
        # 对数均匀采样权重（跨多个数量级）
        weights = {}
        for edge in edges:
            # 在 [e^-2, e^2] 区间对数均匀采样
            log_w = np.random.uniform(-2, 2)
            weights[edge] = np.exp(log_w)
        
        # 计算 Delta
        Z_parts = {(0,0): 0.0, (1,0): 0.0, (0,1): 0.0, (1,1): 0.0}
        
        # 枚举所有森林（优化：只枚举到 n-1 条边）
        for k in range(min(m, n)):
            for subset in combinations(range(m), k):
                temp_edges = [edges[i] for i in subset]
                
                # Union-find 检查环
                parent = list(range(n))
                def find(x, p=parent):
                    root = x
                    while p[root] != root:
                        root = p[root]
                    # 路径压缩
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
                
                # 计算权重（避免溢出）
                log_term = sum(np.log(weights[edges[idx]]) for idx in subset)
                if log_term > -700:  # 避免 underflow
                    term = np.exp(log_term)
                    Z_parts[(has_e, has_f)] += term
        
        Delta = Z_parts[(1,0)] * Z_parts[(0,1)] - Z_parts[(0,0)] * Z_parts[(1,1)]
        
        if Delta < min_delta:
            min_delta = Delta
            min_point = weights.copy()
            min_k = k
        
        # 定期检查
        if (sample + 1) % 500 == 0:
            elapsed = time.time() - start_time
            print(f"  Sample {sample+1}/{num_samples}, min_delta={min_delta:.6e}, time={elapsed:.1f}s")
        
        if Delta < -1e-10:
            return False, min_delta, min_point, sample
    
    elapsed = time.time() - start_time
    print(f"  Complete: {num_samples} samples in {elapsed:.1f}s")
    return True, min_delta, min_point, min_k


def test_graph_variants():
    """测试各种含 K5 minor 的图"""
    
    results = []
    
    # Test 1: K5 本身
    print("\n" + "="*60)
    print("Test 1: K5 (complete graph on 5 vertices)")
    print("="*60)
    K5 = nx.complete_graph(5)
    edges = list(K5.edges())
    
    # Test multiple edge pairs
    for i in range(min(5, len(edges))):
        for j in range(i+1, min(5, len(edges))):
            print(f"\nEdge pair ({edges[i]}, {edges[j]}):")
            success, min_val, worst_pt, best_k = verify_rayleigh_extended(
                K5, edges[i], edges[j], num_samples=2000, seed=42
            )
            results.append({
                'graph': 'K5',
                'edge_pair': str((edges[i], edges[j])),
                'success': success,
                'min_delta': min_val,
                'best_k': best_k
            })
            if not success:
                print(f"FAIL at sample!")
    
    # Test 2: K5 + 1 hanging vertex
    print("\n" + "="*60)
    print("Test 2: K5 with 1 hanging vertex")
    print("="*60)
    K5_hang = nx.complete_graph(5)
    K5_hang.add_node(5)
    K5_hang.add_edge(0, 5)  # Connect to vertex 0
    
    edges = list(K5_hang.edges())
    # Pick two edges within K5 part
    success, min_val, worst_pt, best_k = verify_rayleigh_extended(
        K5_hang, edges[0], edges[1], num_samples=1000, seed=42
    )
    results.append({
        'graph': 'K5+hang',
        'edge_pair': str((edges[0], edges[1])),
        'success': success,
        'min_delta': min_val,
        'best_k': best_k
    })
    
    # Test 3: K5 with C4 glued (share an edge)
    print("\n" + "="*60)
    print("Test 3: K5 glued with C4 (share one edge)")
    print("="*60)
    K5_C4 = nx.disjoint_union(nx.complete_graph(5), nx.cycle_graph(4))
    # Relabel C4 vertices to 5,6,7,8
    mapping = {i: i+5 for i in range(4)}
    K5_C4 = nx.relabel_nodes(K5_C4, mapping)
    # Glue along edge (0,1) of K5 and (5,6) of C4
    # Already shared through disjoint union, just need to ensure they're connected
    # Actually, let's create a proper gluing:
    K5_C4 = nx.Graph()
    K5_C4.add_edges_from(nx.complete_graph(5).edges())
    # Add C4 vertices 5,6,7,8 with edges (5,6), (6,7), (7,8), (8,5)
    K5_C4.add_edges_from([(5,6), (6,7), (7,8), (8,5)])
    # Share edge (0,1) = (5,6) by identifying... actually just keep them separate for now
    
    edges = list(K5_C4.edges())
    success, min_val, worst_pt, best_k = verify_rayleigh_extended(
        K5_C4, edges[0], edges[1], num_samples=500, seed=42
    )
    results.append({
        'graph': 'K5+C4_separate',
        'edge_pair': str((edges[0], edges[1])),
        'success': success,
        'min_delta': min_val,
        'best_k': best_k
    })
    
    # Test 4: Wheel graph W6 (contains K4 minor, test for comparison)
    print("\n" + "="*60)
    print("Test 4: Wheel graph W6 (for comparison)")
    print("="*60)
    W6 = nx.wheel_graph(6)  # 6 vertices: 1 hub + 5 rim
    edges = list(W6.edges())
    success, min_val, worst_pt, best_k = verify_rayleigh_extended(
        W6, edges[0], edges[1], num_samples=1000, seed=42
    )
    results.append({
        'graph': 'W6',
        'edge_pair': str((edges[0], edges[1])),
        'success': success,
        'min_delta': min_val,
        'best_k': best_k
    })
    
    return results


if __name__ == "__main__":
    print("Starting extended Rayleigh verification...")
    print("="*60)
    
    results = test_graph_variants()
    
    # Save results
    output_file = "research/rayleigh_extended_K5.json"
    with open(output_file, 'w') as f:
        json.dump(results, f, indent=2)
    
    print("\n" + "="*60)
    print("Summary")
    print("="*60)
    for r in results:
        status = "PASS" if r['success'] else "FAIL"
        print(f"{r['graph']} {r['edge_pair']}: {status}, min_delta={r['min_delta']:.6e}")
    
    print(f"\nResults saved to {output_file}")
