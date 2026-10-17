"""
Counterexample Structure Analysis

核心目标：分析 CL-a 反例的图结构特征，理解为什么这些图违反不等式

方法：
1. 详细分析反例图的拓扑结构
2. 识别共同特征
3. 尝试构造更一般的反例族
4. 测试 R1211 本身是否也失败
"""

import networkx as nx
from itertools import combinations
import numpy as np
import json

def analyze_graph_structure(G):
    """
    分析图的结构特征
    """
    n = G.number_of_nodes()
    m = G.number_of_edges()
    
    # 基本统计
    degrees = [d for _, d in G.degree()]
    degree_dist = {}
    for d in degrees:
        degree_dist[d] = degree_dist.get(d, 0) + 1
    
    avg_degree = 2*m/n
    
    # 连通性
    num_components = nx.number_connected_components(G)
    
    # 环结构
    cycles = list(nx.cycle_basis(G)) if num_components == 1 else []
    
    # 最大团
    cliques = list(nx.find_cliques(G))
    max_clique_size = max(len(c) for c in cliques) if cliques else 0
    
    # 边密度
    density = nx.density(G)
    
    return {
        'n': n,
        'm': m,
        'avg_degree': avg_degree,
        'num_components': num_components,
        'max_clique_size': max_clique_size,
        'density': density,
        'degree_distribution': degree_dist,
        'num_cycles': len(cycles)
    }


def test_rayleigh_property_directly(G, e, f, num_samples=1000):
    """
    直接测试 R1211 (Rayleigh property) 而不是通过 CL-a
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    e_idx = edges.index(e)
    f_idx = edges.index(f)
    
    min_delta = float('inf')
    
    for _ in range(num_samples):
        weights = {edge: np.random.uniform(0.1, 10) for edge in edges}
        
        Z_parts = {(0,0): 0.0, (1,0): 0.0, (0,1): 0.0, (1,1): 0.0}
        
        for k in range(m+1):
            for subset in combinations(range(m), k):
                temp_edges = [edges[i] for i in subset]
                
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
                
                term = 1.0
                for idx in subset:
                    term *= weights[edges[idx]]
                
                Z_parts[(has_e, has_f)] += term
        
        Delta = Z_parts[(1,0)] * Z_parts[(0,1)] - Z_parts[(0,0)] * Z_parts[(1,1)]
        
        if Delta < min_delta:
            min_delta = Delta
    
    return min_delta


def main():
    print("="*60)
    print("COUNTEREXAMPLE STRUCTURE ANALYSIS")
    print("="*60)
    
    results = []
    
    # Test Case 1: The counterexample from high-precision test
    print("\n[Test 1] First counterexample (6 vertices, 4 edges)")
    G1 = nx.Graph()
    G1.add_nodes_from(range(6))
    G1.add_edges_from([(0, 4), (1, 2), (3, 5)])  # Three disjoint edges
    
    structure1 = analyze_graph_structure(G1)
    print(f"Structure: {structure1}")
    
    # Test R1211 directly
    edges = list(G1.edges())
    if len(edges) >= 2:
        e, f = edges[0], edges[1]
        delta_val = test_rayleigh_property_directly(G1, e, f, num_samples=500)
        print(f"\nR1211 test for edges {e}, {f}:")
        print(f"Delta = {delta_val:.6e}")
        print(f"Delta < 0: {delta_val < 0}")
        
        results.append({
            'test': 'Test1',
            'graph_structure': structure1,
            'edges': str((e, f)),
            'delta': delta_val,
            'fails_R1211': delta_val < 0
        })
    
    # Test Case 2: Even simpler - just two disjoint edges
    print("\n\n[Test 2] Minimal counterexample (4 vertices, 2 edges)")
    G2 = nx.Graph()
    G2.add_nodes_from(range(4))
    G2.add_edges_from([(0, 1), (2, 3)])  # Two disjoint edges
    
    structure2 = analyze_graph_structure(G2)
    print(f"Structure: {structure2}")
    
    edges = list(G2.edges())
    e, f = edges[0], edges[1]
    delta_val = test_rayleigh_property_directly(G2, e, f, num_samples=500)
    print(f"\nR1211 test for edges {e}, {f}:")
    print(f"Delta = {delta_val:.6e}")
    print(f"Delta < 0: {delta_val < 0}")
    
    results.append({
        'test': 'Test2',
        'graph_structure': structure2,
        'edges': str((e, f)),
        'delta': delta_val,
        'fails_R1211': delta_val < 0
    })
    
    # Test Case 3: K4 (known to satisfy R1211 via AM-GM)
    print("\n\n[Test 3] K4 (should satisfy R1211)")
    G3 = nx.complete_graph(4)
    
    structure3 = analyze_graph_structure(G3)
    print(f"Structure: {structure3}")
    
    edges = list(G3.edges())
    e, f = edges[0], edges[1]
    delta_val = test_rayleigh_property_directly(G3, e, f, num_samples=500)
    print(f"\nR1211 test for edges {e}, {f}:")
    print(f"Delta = {delta_val:.6e}")
    print(f"Delta < 0: {delta_val < 0}")
    
    results.append({
        'test': 'Test3_K4',
        'graph_structure': structure3,
        'edges': str((e, f)),
        'delta': delta_val,
        'fails_R1211': delta_val < 0
    })
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    for r in results:
        status = "FAILS" if r['fails_R1211'] else "PASSES"
        print(f"{r['test']}: {status} R1211 (Delta = {r['delta']:.6e})")
    
    fails_count = sum(1 for r in results if r['fails_R1211'])
    print(f"\nTotal failures: {fails_count}/{len(results)}")
    
    if fails_count > 0:
        print("\nCONCLUSION: R1211 itself has counterexamples!")
        print("The Rayleigh property is NOT universal.")
    else:
        print("\nCONCLUSION: R1211 holds even when CL-a fails")
        print("The failure is specific to the CL-a approach, not R1211 itself")
    
    # Save results
    with open('research/counterexample_analysis.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/counterexample_analysis.json")


if __name__ == "__main__":
    main()
