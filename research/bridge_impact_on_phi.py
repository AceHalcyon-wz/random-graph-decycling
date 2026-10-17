"""
Bridge Impact on Decycling Number Analysis

核心目标：分析桥边对去环数φ(G)的影响

方法：
1. 比较带桥图和不带桥图的φ(G)
2. 量化桥边对φ(G)的贡献
3. 建立φ(G)与桥边数量的关系
"""

import networkx as nx
import numpy as np
from itertools import combinations
import json


def compute_phi_greedy(G):
    """
    使用贪心算法计算去环数的近似值
    注意：这是近似值，不是精确值
    """
    H = G.copy()
    phi = 0
    
    while True:
        # Find all cycles
        try:
            cycles = list(nx.cycle_basis(H))
        except:
            break
        
        if not cycles:
            break
        
        # Remove one vertex from each cycle (greedy)
        removed = False
        for cycle in cycles:
            v = cycle[0]  # Remove first vertex in cycle
            H.remove_node(v)
            phi += 1
            removed = True
            break
        
        if not removed:
            break
    
    return phi


def analyze_bridge_impact():
    """
    分析不同结构图中桥边对φ(G)的影响
    """
    print("="*60)
    print("BRIDGE IMPACT ON DECYLING NUMBER")
    print("="*60)
    
    results = []
    
    # Test Case 1: Pure cycle (no bridges)
    print("\n[Test 1] C5 - No bridges")
    G1 = nx.cycle_graph(5)
    bridges1 = list(nx.bridges(G1))
    phi1 = compute_phi_greedy(G1)
    
    print(f"  Nodes: {G1.number_of_nodes()}, Edges: {G1.number_of_edges()}")
    print(f"  Bridges: {len(bridges1)}")
    print(f"  φ(G) ≈ {phi1}")
    
    results.append({
        'graph': 'C5',
        'has_bridges': len(bridges1) > 0,
        'num_bridges': len(bridges1),
        'phi': phi1
    })
    
    # Test Case 2: Cycle with tail (has bridge)
    print("\n[Test 2] C4 + tail - Has 1 bridge")
    G2 = nx.cycle_graph(4)
    G2.add_node(4)
    G2.add_edge(0, 4)
    bridges2 = list(nx.bridges(G2))
    phi2 = compute_phi_greedy(G2)
    
    print(f"  Nodes: {G2.number_of_nodes()}, Edges: {G2.number_of_edges()}")
    print(f"  Bridges: {bridges2}")
    print(f"  φ(G) ≈ {phi2}")
    
    results.append({
        'graph': 'C4+tail',
        'has_bridges': len(bridges2) > 0,
        'num_bridges': len(bridges2),
        'phi': phi2
    })
    
    # Test Case 3: K5 (no bridges)
    print("\n[Test 3] K5 - No bridges")
    G3 = nx.complete_graph(5)
    bridges3 = list(nx.bridges(G3))
    phi3 = compute_phi_greedy(G3)
    
    print(f"  Nodes: {G3.number_of_nodes()}, Edges: {G3.number_of_edges()}")
    print(f"  Bridges: {len(bridges3)}")
    print(f"  φ(G) ≈ {phi3}")
    
    results.append({
        'graph': 'K5',
        'has_bridges': len(bridges3) > 0,
        'num_bridges': len(bridges3),
        'phi': phi3
    })
    
    # Test Case 4: Path graph (all edges are bridges)
    print("\n[Test 4] P5 - All edges are bridges")
    G4 = nx.path_graph(5)
    bridges4 = list(nx.bridges(G4))
    phi4 = compute_phi_greedy(G4)
    
    print(f"  Nodes: {G4.number_of_nodes()}, Edges: {G4.number_of_edges()}")
    print(f"  Bridges: {len(bridges4)} (all edges)")
    print(f"  φ(G) ≈ {phi4}")
    
    results.append({
        'graph': 'P5',
        'has_bridges': len(bridges4) > 0,
        'num_bridges': len(bridges4),
        'phi': phi4
    })
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    for r in results:
        print(f"{r['graph']}: bridges={r['num_bridges']}, φ≈{r['phi']}")
    
    # Key observation
    print("\n" + "="*60)
    print("KEY OBSERVATION")
    print("="*60)
    
    print("\nComparing C5 (no bridges, φ=1) vs C4+tail (1 bridge, φ=?):")
    print("The question is: Does adding a bridge increase φ(G)?")
    print("If yes, then bridges contribute to the decycling number.")
    print("If no, then bridges don't matter for φ(G).")
    
    # Save results
    with open('research/bridge_impact_analysis.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/bridge_impact_analysis.json")


if __name__ == "__main__":
    analyze_bridge_impact()
