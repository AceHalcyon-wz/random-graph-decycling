"""
Failing Graph Edge Pair Analysis

核心目标：在 C4+edge(4,0) 中测试所有边对，找出哪些失败哪些成功

方法：
1. 创建 C4+edge(4,0) 图
2. 测试所有可能的边对
3. 分析失败和成功的模式
"""

import networkx as nx
from itertools import combinations
import numpy as np
import json


def test_all_edge_pairs(G, num_samples=500):
    """
    测试图中所有边对的 R1211 性质
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    print(f"\nTesting graph with {n} vertices, {m} edges")
    print(f"Edges: {edges}")
    print(f"Degrees: {dict(G.degree())}\n")
    
    results = []
    
    # Test all edge pairs
    for e_idx, f_idx in combinations(range(m), 2):
        e = edges[e_idx]
        f = edges[f_idx]
        
        min_delta = float('inf')
        max_delta = float('-inf')
        all_pass = True
        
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
            if Delta > max_delta:
                max_delta = Delta
            
            if Delta < -1e-10:
                all_pass = False
        
        status = "PASS" if all_pass else "FAIL"
        print(f"Edge pair {e}, {f}: {status}, Delta ∈ [{min_delta:.6e}, {max_delta:.6e}]")
        
        results.append({
            'edge_pair': f"{e},{f}",
            'all_pass': all_pass,
            'min_delta': min_delta,
            'max_delta': max_delta
        })
    
    return results


def main():
    print("="*60)
    print("FAILING GRAPH EDGE PAIR ANALYSIS")
    print("="*60)
    
    # Create C4 + edge(4,0) - the failing graph
    print("\nCreating C4 + edge(4,0)...")
    G = nx.cycle_graph(4)
    G.add_node(4)
    G.add_edge(4, 0)
    
    print(f"Graph created:")
    print(f"  Nodes: {list(G.nodes())}")
    print(f"  Edges: {list(G.edges())}")
    print(f"  Degrees: {dict(G.degree())}")
    print(f"  Cyclomatic number: {G.number_of_edges() - G.number_of_nodes() + 1}")
    
    # Test all edge pairs
    results = test_all_edge_pairs(G, num_samples=300)
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    passes = sum(1 for r in results if r['all_pass'])
    failures = sum(1 for r in results if not r['all_pass'])
    
    print(f"\nTotal edge pairs tested: {len(results)}")
    print(f"Passing: {passes}")
    print(f"Failing: {failures}")
    
    if failures > 0:
        print("\nFailing edge pairs:")
        for r in results:
            if not r['all_pass']:
                print(f"  {r['edge_pair']}: min_delta={r['min_delta']:.6e}")
    
    # Save results
    with open('research/failing_graph_edge_analysis.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/failing_graph_edge_analysis.json")


if __name__ == "__main__":
    main()
