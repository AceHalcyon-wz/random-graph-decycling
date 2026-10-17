"""
R1211 Connected Graphs Test

核心目标：测试 R1211 是否对连通图成立

假设：R1211 可能对连通图成立，但对不连通图失败
验证方法：专门测试连通图族
"""

import networkx as nx
from itertools import combinations
import numpy as np
import json


def test_rayleigh_property_directly(G, e, f, num_samples=1000):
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
    print("R1211 CONNECTED GRAPHS TEST")
    print("="*60)
    
    results = []
    
    # Test various connected graph families
    test_graphs = [
        ("Path P5", nx.path_graph(5)),
        ("Cycle C5", nx.cycle_graph(5)),
        ("Star S5", nx.star_graph(5)),
        ("Wheel W6", nx.wheel_graph(6)),
        ("Complete K5", nx.complete_graph(5)),
        ("Petersen", nx.petersen_graph()),
        ("Random connected (n=10, p=0.3)", nx.gnp_random_graph(10, 0.3)),
    ]
    
    for name, G in test_graphs:
        if not nx.is_connected(G):
            print(f"\nSkipping {name} (not connected)")
            continue
        
        n = G.number_of_nodes()
        m = G.number_of_edges()
        
        print(f"\nTesting {name}: {n} vertices, {m} edges")
        
        # Test multiple edge pairs
        edges = list(G.edges())
        failures = 0
        total_tests = 0
        min_delta_overall = float('inf')
        
        # Test first few edge pairs
        edge_pairs = list(combinations(edges, 2))[:10]
        for e, f in edge_pairs:
            delta_val = test_rayleigh_property_directly(G, e, f, num_samples=500)
            
            if delta_val is not None:
                total_tests += 1
                if delta_val < min_delta_overall:
                    min_delta_overall = delta_val
                
                if delta_val < -1e-10:
                    failures += 1
                    print(f"  FAIL: edges {e}, {f} -> Delta = {delta_val:.6e}")
        
        if total_tests > 0:
            print(f"  Results: {total_tests - failures}/{total_tests} passed")
            print(f"  Min Delta: {min_delta_overall:.6e}")
            
            results.append({
                'graph': name,
                'n': n,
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
    for r in results:
        status = "FAILS" if r['fails_R1211'] else "PASSES"
        print(f"{r['graph']}: {status} R1211 ({r['failures']}/{r['tests']} failures)")
    
    total_failures = sum(1 for r in results if r['fails_R1211'])
    print(f"\nGraphs failing R1211: {total_failures}/{len(results)}")
    
    if total_failures == 0:
        print("\nCONCLUSION: R1211 HOLDS FOR ALL CONNECTED GRAPHS TESTED!")
        print("The conjecture may be true for connected graphs.")
    else:
        print("\nCONCLUSION: R1211 also fails for some connected graphs")
        print("Need to identify which connected graphs fail")
    
    # Save results
    with open('research/r1211_connected_graphs_test.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/r1211_connected_graphs_test.json")


if __name__ == "__main__":
    main()
