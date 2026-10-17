"""
R1211 Edge Addition Preservation Test

核心目标：测试 R1211 在边添加操作下是否保持成立

策略：
1. 从已知满足 R1211 的图（如 C4）出发
2. 逐条添加边
3. 测试每步后 R1211 是否仍成立
4. 识别破坏 R1211 的边添加模式
"""

import networkx as nx
from itertools import combinations
import numpy as np
import json


def test_rayleigh_property(G, num_samples=500):
    """
    测试图的 R1211 性质
    返回：(all_pass, min_delta, failing_edges)
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    if m < 2:
        return True, float('inf'), []
    
    all_pass = True
    min_delta = float('inf')
    failing_edges = []
    
    # 测试所有边对
    for e_idx, f_idx in combinations(range(m), 2):
        e = edges[e_idx]
        f = edges[f_idx]
        
        min_delta_ef = float('inf')
        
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
            
            if Delta < min_delta_ef:
                min_delta_ef = Delta
            
            if Delta < -1e-10:
                all_pass = False
        
        if min_delta_ef < min_delta:
            min_delta = min_delta_ef
        
        if not all_pass and min_delta_ef < -1e-10:
            failing_edges.append((e, f, min_delta_ef))
    
    return all_pass, min_delta, failing_edges


def main():
    print("="*60)
    print("R1211 EDGE ADDITION PRESERVATION TEST")
    print("="*60)
    
    results = []
    
    # Start with C4 (known to satisfy R1211)
    print("\n[Test 1] Base case: C4")
    G = nx.cycle_graph(4)
    all_pass, min_delta, failing = test_rayleigh_property(G, num_samples=300)
    print(f"C4: PASS={all_pass}, min_delta={min_delta:.6e}")
    
    results.append({
        'graph': 'C4',
        'n': 4,
        'm': 4,
        'all_pass': all_pass,
        'min_delta': min_delta,
        'failing_edges': [str(e) for e in failing]
    })
    
    # Add edges one by one
    print("\n[Test 2-6] Add edges to C4 incrementally")
    
    base_nodes = list(range(4))
    additional_nodes = [4, 5, 6, 7]
    
    for add_idx, new_node in enumerate(additional_nodes):
        G_new = G.copy()
        
        # Try adding edges from new node to existing nodes
        for target in base_nodes[:min(2, len(base_nodes))]:  # Add up to 2 edges
            G_new.add_node(new_node)
            G_new.add_edge(new_node, target)
            
            n = G_new.number_of_nodes()
            m = G_new.number_of_edges()
            
            all_pass, min_delta, failing = test_rayleigh_property(G_new, num_samples=200)
            
            status = "PASS" if all_pass else "FAIL"
            print(f"  Step {add_idx+1}: C4 + edge ({new_node},{target}) -> {status}, min_delta={min_delta:.6e}")
            
            results.append({
                'graph': f'C4+{new_node}-{target}',
                'n': n,
                'm': m,
                'all_pass': all_pass,
                'min_delta': min_delta,
                'failing_edges': [str(e) for e in failing]
            })
            
            G = G_new  # Continue from this graph
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    passes = sum(1 for r in results if r['all_pass'])
    total = len(results)
    
    print(f"Total tests: {total}")
    print(f"Passing: {passes}")
    print(f"Failing: {total - passes}")
    
    if passes == total:
        print("\nCONCLUSION: R1211 appears preserved under tested edge additions!")
        print("This supports the hypothesis that R1211 holds for all cyclic graphs.")
    else:
        print("\nCONCLUSION: Some edge additions break R1211.")
        print("Need to analyze which patterns cause failure.")
    
    # Save results
    with open('research/r1211_edge_addition_test.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/r1211_edge_addition_test.json")


if __name__ == "__main__":
    main()
