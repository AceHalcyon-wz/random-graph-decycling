"""
Edge Addition Failure Analysis

核心目标：分析为什么某些边添加失败而另一些成功

方法：
1. 详细比较失败和成功的案例
2. 识别结构差异
3. 找出导致失败的关键特征
"""

import networkx as nx
from itertools import combinations
import numpy as np
import json


def analyze_failure_pattern():
    """
    分析边添加失败的模式
    """
    print("="*60)
    print("EDGE ADDITION FAILURE ANALYSIS")
    print("="*60)
    
    # Create C4
    G_c4 = nx.cycle_graph(4)
    print("\n[C4 base graph]")
    print(f"  Edges: {list(G_c4.edges())}")
    print(f"  Degrees: {dict(G_c4.degree())}")
    
    # Test adding edge to node 0 vs node 1
    print("\n[Test 1] Add edge (4,0) - FAILS")
    G_fail = G_c4.copy()
    G_fail.add_node(4)
    G_fail.add_edge(4, 0)
    print(f"  New degrees: {dict(G_fail.degree())}")
    print(f"  Node 0 now has degree: {G_fail.degree(0)}")
    print(f"  Node 4 has degree: {G_fail.degree(4)}")
    
    print("\n[Test 2] Add edge (4,1) - PASSES")
    G_pass = G_c4.copy()
    G_pass.add_node(4)
    G_pass.add_edge(4, 1)
    print(f"  New degrees: {dict(G_pass.degree())}")
    print(f"  Node 1 now has degree: {G_pass.degree(1)}")
    print(f"  Node 4 has degree: {G_pass.degree(4)}")
    
    # Key insight: In C4, all nodes have degree 2
    # When we add edge (4,0), node 0 gets degree 3
    # When we add edge (4,1), node 1 gets degree 3
    
    # But the results are different! This suggests it's not about degree alone.
    
    print("\n" + "="*60)
    print("KEY OBSERVATION")
    print("="*60)
    
    print("\nBoth cases add an edge from new node 4 to existing node.")
    print("In both cases, the target node's degree increases from 2 to 3.")
    print("But one FAILS and one PASSES!")
    
    print("\nThis means the failure is NOT due to:")
    print("  - Degree increase alone")
    print("  - Creating a tree-like structure")
    print("\nThe failure must be due to:")
    print("  - Specific structural configuration")
    print("  - Position of the added edge relative to existing cycles")
    print("  - Some local structural feature")
    
    # Let's examine the structures more carefully
    print("\n" + "="*60)
    print("STRUCTURAL COMPARISON")
    print("="*60)
    
    print("\nC4 edges: (0,1), (1,2), (2,3), (3,0)")
    print("C4+edge(4,0): Adds edge connecting 4 to 0")
    print("  -> Creates path 4-0-1-2-3-0 (node 0 appears twice!)")
    print("  -> This creates a 'lollipop' structure with a tail")
    
    print("\nC4+edge(4,1): Adds edge connecting 4 to 1")
    print("  -> Creates path 4-1-2-3-0-1 (node 1 appears twice!)")
    print("  -> Also creates a 'lollipop' structure")
    
    print("\nBoth create similar structures!")
    print("So why different results?")
    
    # The answer might be in the specific edge pair tested
    print("\n" + "="*60)
    print("HYPOTHESIS")
    print("="*60)
    
    print("\nPerhaps the failure depends on WHICH edge pair we test R1211 on,")
    print("not just whether the graph satisfies R1211 globally.")
    
    print("\nFor C4+edge(4,0), maybe some edge pairs fail while others pass.")
    print("We need to identify which edge pairs cause failure.")
    
    return {
        'c4_edges': list(G_c4.edges()),
        'failure_case': 'C4+edge(4,0)',
        'pass_case': 'C4+edge(4,1)',
        'observation': 'Similar structures but different outcomes'
    }


if __name__ == "__main__":
    results = analyze_failure_pattern()
    
    print("\n" + "="*60)
    print("CONCLUSION")
    print("="*60)
    
    print("\nR1211 failure is MORE COMPLEX than 'cyclomatic_number > 0'.")
    print("The pattern depends on:")
    print("  1. Specific graph structure")
    print("  2. Which edge pairs are tested")
    print("  3. Local structural features")
    
    print("\nRevised hypothesis:")
    print("R1211 holds for SOME cyclic graphs but not ALL.")
    print("Need to identify the exact conditions.")
    
    # Save results
    with open('research/edge_addition_failure_analysis.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/edge_addition_failure_analysis.json")
