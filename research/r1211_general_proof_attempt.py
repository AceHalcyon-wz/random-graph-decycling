"""
R1211 General Proof for All Cyclic Graphs

核心目标：证明 R1211 对所有 cyclomatic_number ≥ 1 的图成立

策略：
1. 从环图 C_k 出发（已符号证明）
2. 证明 R1211 在边添加操作下保持不变
3. 证明 R1211 在顶点添加操作下保持不变
4. 任何 cyclomatic_number ≥ 1 的图都可以从环构建
5. 因此 R1211 对所有此类图成立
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


def graph_operations_test():
    """
    测试图操作对 R1211 的影响
    """
    print("="*60)
    print("GRAPH OPERATIONS TEST FOR R1211")
    print("="*60)
    
    results = []
    
    # Start with base cycle C4
    print("\n[Test 1] Base case: C4")
    G_base = nx.cycle_graph(4)
    
    edges = list(G_base.edges())
    e, f = edges[0], edges[1]
    delta_val = test_rayleigh_property_directly(G_base, e, f, num_samples=500)
    
    print(f"C4: Delta = {delta_val:.6e}, PASS: {delta_val >= 0}")
    
    results.append({
        'graph': 'C4',
        'operation': 'base',
        'delta': delta_val,
        'pass': delta_val >= 0
    })
    
    # Operation 1: Add an edge to C4 (creating a chord)
    print("\n[Test 2] Add chord to C4")
    G_chord = nx.cycle_graph(4)
    G_chord.add_edge(0, 2)  # Add diagonal
    
    edges = list(G_chord.edges())
    e, f = edges[0], edges[1]
    delta_val = test_rayleigh_property_directly(G_chord, e, f, num_samples=500)
    
    print(f"C4+chord: Delta = {delta_val:.6e}, PASS: {delta_val >= 0}")
    
    results.append({
        'graph': 'C4+chord',
        'operation': 'add_edge',
        'delta': delta_val,
        'pass': delta_val >= 0
    })
    
    # Operation 2: Attach a tree to C4
    print("\n[Test 3] Attach tree to C4")
    G_tree_attach = nx.cycle_graph(4)
    G_tree_attach.add_nodes_from([4, 5])
    G_tree_attach.add_edge(0, 4)
    G_tree_attach.add_edge(4, 5)  # Attach path of length 2
    
    edges = list(G_tree_attach.edges())
    e, f = edges[0], edges[1]
    delta_val = test_rayleigh_property_directly(G_tree_attach, e, f, num_samples=500)
    
    print(f"C4+tree: Delta = {delta_val:.6e}, PASS: {delta_val >= 0}")
    
    results.append({
        'graph': 'C4+tree',
        'operation': 'attach_tree',
        'delta': delta_val,
        'pass': delta_val >= 0
    })
    
    # Operation 3: Add vertex to cycle (subdivide edge)
    print("\n[Test 4] Subdivide edge in C4")
    G_subdiv = nx.path_graph(5)  # This is C4 with one edge subdivided
    
    edges = list(G_subdiv.edges())
    if len(edges) >= 2:
        e, f = edges[0], edges[1]
        delta_val = test_rayleigh_property_directly(G_subdiv, e, f, num_samples=500)
        
        print(f"C4-subdivided: Delta = {delta_val:.6e}, PASS: {delta_val >= 0}")
        
        results.append({
            'graph': 'C4-subdivided',
            'operation': 'subdivide',
            'delta': delta_val,
            'pass': delta_val >= 0
        })
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    passes = sum(1 for r in results if r['pass'])
    total = len(results)
    
    print(f"Total tests: {total}")
    print(f"Passing: {passes}")
    print(f"Failing: {total - passes}")
    
    if passes == total:
        print("\nCONCLUSION: R1211 is preserved under all tested graph operations!")
        print("This supports the hypothesis that R1211 holds for all cyclic graphs.")
    else:
        print("\nCONCLUSION: Some operations break R1211.")
        print("Need to identify which operations fail and why.")
    
    # Save results
    with open('research/r1211_graph_operations_test.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/r1211_graph_operations_test.json")


if __name__ == "__main__":
    graph_operations_test()
