"""
Bridge Edge Hypothesis Verification

核心目标：验证假设"R1211 holds iff graph has no bridge edges"

方法：
1. 测试 C4+edge(4,1) - 检查是否有桥边
2. 如果无桥边且通过 R1211 → 支持假设
3. 如果有桥边但通过 R1211 → 反驳假设
4. 系统测试更多图验证模式
"""

import networkx as nx
from itertools import combinations
import numpy as np
import json


def find_bridges(G):
    """
    找出图中的所有桥边
    """
    return list(nx.bridges(G))


def test_rayleigh_property_for_all_edges(G, num_samples=500):
    """
    测试图中所有边对的 R1211 性质，返回整体是否通过
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    if m < 2:
        return True, float('inf'), []
    
    all_pass = True
    min_delta = float('inf')
    failing_pairs = []
    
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
            failing_pairs.append((e, f, min_delta_ef))
    
    return all_pass, min_delta, failing_pairs


def main():
    print("="*60)
    print("BRIDGE EDGE HYPOTHESIS VERIFICATION")
    print("="*60)
    
    results = []
    
    # Test Case 1: C4 + edge(4,1)
    print("\n[Test 1] C4 + edge(4,1)")
    G1 = nx.cycle_graph(4)
    G1.add_node(4)
    G1.add_edge(4, 1)
    
    bridges1 = find_bridges(G1)
    all_pass1, min_delta1, failing1 = test_rayleigh_property_for_all_edges(G1, num_samples=300)
    
    print(f"  Bridges: {bridges1}")
    print(f"  R1211: {'PASS' if all_pass1 else 'FAIL'}")
    print(f"  Min Delta: {min_delta1:.6e}")
    
    results.append({
        'graph': 'C4+edge(4,1)',
        'has_bridges': len(bridges1) > 0,
        'bridge_edges': [str(b) for b in bridges1],
        'r1211_pass': all_pass1,
        'min_delta': min_delta1
    })
    
    # Test Case 2: C4 + edge(4,0) - known failing
    print("\n[Test 2] C4 + edge(4,0) - Known Failing Case")
    G2 = nx.cycle_graph(4)
    G2.add_node(4)
    G2.add_edge(4, 0)
    
    bridges2 = find_bridges(G2)
    all_pass2, min_delta2, failing2 = test_rayleigh_property_for_all_edges(G2, num_samples=300)
    
    print(f"  Bridges: {bridges2}")
    print(f"  R1211: {'PASS' if all_pass2 else 'FAIL'}")
    print(f"  Min Delta: {min_delta2:.6e}")
    
    results.append({
        'graph': 'C4+edge(4,0)',
        'has_bridges': len(bridges2) > 0,
        'bridge_edges': [str(b) for b in bridges2],
        'r1211_pass': all_pass2,
        'min_delta': min_delta2
    })
    
    # Test Case 3: K5 - should have no bridges and pass
    print("\n[Test 3] K5 - Complete graph (no bridges expected)")
    G3 = nx.complete_graph(5)
    
    bridges3 = find_bridges(G3)
    all_pass3, min_delta3, failing3 = test_rayleigh_property_for_all_edges(G3, num_samples=200)
    
    print(f"  Bridges: {bridges3}")
    print(f"  R1211: {'PASS' if all_pass3 else 'FAIL'}")
    print(f"  Min Delta: {min_delta3:.6e}")
    
    results.append({
        'graph': 'K5',
        'has_bridges': len(bridges3) > 0,
        'bridge_edges': [str(b) for b in bridges3],
        'r1211_pass': all_pass3,
        'min_delta': min_delta3
    })
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    for r in results:
        status = "✓ PASS" if r['r1211_pass'] else "✗ FAIL"
        bridges_str = "Yes" if r['has_bridges'] else "No"
        print(f"{r['graph']}: Has bridges={bridges_str}, R1211={status}")
    
    # Check hypothesis
    print("\n" + "="*60)
    print("HYPOTHESIS CHECK")
    print("="*60)
    
    hypothesis_holds = True
    for r in results:
        has_bridges = r['has_bridges']
        r1211_pass = r['r1211_pass']
        
        # Hypothesis: R1211 holds iff no bridges
        if has_bridges and r1211_pass:
            print(f"✗ CONTRADICTION: {r['graph']} has bridges but R1211 passes!")
            hypothesis_holds = False
        elif not has_bridges and not r1211_pass:
            print(f"✗ CONTRADICTION: {r['graph']} has no bridges but R1211 fails!")
            hypothesis_holds = False
    
    if hypothesis_holds:
        print("\n✓ HYPOTHESIS SUPPORTED: All cases consistent with 'R1211 holds iff no bridges'")
    else:
        print("\n✗ HYPOTHESIS REJECTED: Found contradictions")
    
    # Save results
    with open('research/bridge_hypothesis_verification.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/bridge_hypothesis_verification.json")


if __name__ == "__main__":
    main()
