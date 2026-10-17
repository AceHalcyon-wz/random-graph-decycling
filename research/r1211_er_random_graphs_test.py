"""
R1211 Test on ER Random Graphs

核心目标：测试 R1211 是否在 ER 随机图 G(n,c/n) 上成立

假设：R1211 对 ER 随机图成立（因为它们有丰富环结构）
验证方法：生成 ER 随机图并测试 Rayleigh 性质
"""

import networkx as nx
from itertools import combinations
import numpy as np
import json


def test_rayleigh_property_directly(G, e, f, num_samples=500):
    """
    直接测试 R1211 (Rayleigh property)
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    if len(edges) < 2:
        return None
    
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
    print("R1211 TEST ON ER RANDOM GRAPHS")
    print("="*60)
    
    results = []
    
    # Test ER random graphs with different parameters
    test_configs = [
        ("c=3, n=20", 20, 3/20),
        ("c=3, n=30", 30, 3/30),
        ("c=4, n=20", 20, 4/20),
        ("c=4, n=30", 30, 4/30),
        ("c=5, n=20", 20, 5/20),
    ]
    
    np.random.seed(42)
    
    for name, n, p in test_configs:
        print(f"\nTesting ER G({n}, {p:.3f})...")
        
        # Generate multiple random graphs
        for seed in range(5):
            G = nx.erdos_renyi_graph(n, p, seed=seed)
            
            # Check if connected and has enough edges
            if not nx.is_connected(G):
                print(f"  Seed {seed}: Not connected, skipping")
                continue
            
            m = G.number_of_edges()
            if m < 2:
                print(f"  Seed {seed}: Too few edges ({m}), skipping")
                continue
            
            print(f"  Seed {seed}: Connected, {n} vertices, {m} edges")
            
            # Test a few edge pairs
            edges = list(G.edges())
            failures = 0
            total_tests = 0
            min_delta_overall = float('inf')
            
            # Test first 5 edge pairs
            edge_pairs = list(combinations(edges, 2))[:5]
            for e, f in edge_pairs:
                delta_val = test_rayleigh_property_directly(G, e, f, num_samples=200)
                
                if delta_val is not None:
                    total_tests += 1
                    if delta_val < min_delta_overall:
                        min_delta_overall = delta_val
                    
                    if delta_val < -1e-10:
                        failures += 1
                        print(f"    FAIL: edges {e}, {f} -> Delta = {delta_val:.6e}")
            
            if total_tests > 0:
                print(f"    Results: {total_tests - failures}/{total_tests} passed")
                print(f"    Min Delta: {min_delta_overall:.6e}")
                
                results.append({
                    'graph': f'{name}_seed{seed}',
                    'n': n,
                    'p': p,
                    'm': m,
                    'tests': total_tests,
                    'failures': failures,
                    'min_delta': min_delta_overall,
                    'fails_R1211': failures > 0
                })
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    total_graphs = len(results)
    graphs_with_failures = sum(1 for r in results if r['fails_R1211'])
    
    print(f"Total graphs tested: {total_graphs}")
    print(f"Graphs failing R1211: {graphs_with_failures}")
    
    if graphs_with_failures == 0:
        print("\nCONCLUSION: R1211 HOLDS FOR ALL ER RANDOM GRAPHS TESTED!")
        print("This strongly supports P1a for random graphs.")
    else:
        print(f"\nCONCLUSION: R1211 fails for {graphs_with_failures}/{total_graphs} ER graphs")
        print("Need to analyze which configurations fail")
    
    # Save results
    with open('research/r1211_er_random_graphs_test.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/r1211_er_random_graphs_test.json")


if __name__ == "__main__":
    main()
