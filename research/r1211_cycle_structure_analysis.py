"""
R1211 Cycle Structure Analysis

核心目标：分析 R1211 对循环图成立、对稀疏树失败的深层原因

关键观察：
- Cyclic graphs (C5, W6, K5, Petersen): PASS R1211
- Sparse trees (P5, S5): FAIL R1211
- Hypothesis: Rich cycle structure enables R1211

方法：
1. 分析成功和失败案例的图结构差异
2. 识别关键结构性特征
3. 尝试形式化证明条件
"""

import networkx as nx
from itertools import combinations
import numpy as np
import json


def analyze_graph_cycles(G):
    """
    分析图的环结构特征
    """
    n = G.number_of_nodes()
    m = G.number_of_edges()
    
    # 基本统计
    if m == 0:
        return {
            'n': n,
            'm': m,
            'cyclomatic_number': 0,
            'girth': float('inf'),
            'num_cycles': 0,
            'max_cycle_length': 0,
            'min_cycle_length': float('inf')
        }
    
    # 计算圈秩（cyclomatic number）
    cyclomatic_number = m - n + nx.number_connected_components(G)
    
    # 找所有简单环
    try:
        cycles = list(nx.cycle_basis(G))
        num_cycles = len(cycles)
        
        if num_cycles > 0:
            cycle_lengths = [len(c) for c in cycles]
            min_cycle_length = min(cycle_lengths)
            max_cycle_length = max(cycle_lengths)
            avg_cycle_length = np.mean(cycle_lengths)
        else:
            min_cycle_length = float('inf')
            max_cycle_length = 0
            avg_cycle_length = 0
        
        # 计算 girth（最短环长度）
        girth = min_cycle_length
        
    except:
        num_cycles = 0
        min_cycle_length = float('inf')
        max_cycle_length = 0
        avg_cycle_length = 0
        girth = float('inf')
    
    return {
        'n': n,
        'm': m,
        'cyclomatic_number': cyclomatic_number,
        'girth': girth,
        'num_cycles': num_cycles,
        'max_cycle_length': max_cycle_length,
        'min_cycle_length': min_cycle_length,
        'avg_cycle_length': avg_cycle_length,
        'density': nx.density(G),
        'is_tree': m == n - 1 and nx.is_connected(G)
    }


def main():
    print("="*60)
    print("R1211 CYCLE STRUCTURE ANALYSIS")
    print("="*60)
    
    results = []
    
    # Test cases from previous experiments
    test_cases = [
        ("Path P5 (FAIL)", nx.path_graph(5)),
        ("Star S5 (FAIL)", nx.star_graph(5)),
        ("Cycle C5 (PASS)", nx.cycle_graph(5)),
        ("Wheel W6 (PASS)", nx.wheel_graph(6)),
        ("Complete K5 (PASS)", nx.complete_graph(5)),
        ("Petersen (PASS)", nx.petersen_graph()),
    ]
    
    print("\nAnalyzing graph structures:\n")
    
    for name, G in test_cases:
        structure = analyze_graph_cycles(G)
        
        # Determine expected status based on previous tests
        if "FAIL" in name:
            expected_status = "FAILS R1211"
        else:
            expected_status = "PASSES R1211"
        
        print(f"{name}:")
        print(f"  n={structure['n']}, m={structure['m']}")
        print(f"  Cyclomatic number: {structure['cyclomatic_number']}")
        print(f"  Girth: {structure['girth']:.1f}" if structure['girth'] != float('inf') else "  Girth: inf (no cycles)")
        print(f"  Num cycles: {structure['num_cycles']}")
        print(f"  Is tree: {structure['is_tree']}")
        print(f"  Expected: {expected_status}")
        print()
        
        results.append({
            'name': name,
            'structure': structure,
            'expected_status': expected_status
        })
    
    # Summary analysis
    print("\n" + "="*60)
    print("SUMMARY ANALYSIS")
    print("="*60)
    
    fails = [r for r in results if "FAIL" in r['name']]
    passes = [r for r in results if "PASS" in r['name']]
    
    print("\nFailing graphs:")
    for r in fails:
        s = r['structure']
        print(f"  {r['name']}: cyclomatic={s['cyclomatic_number']}, girth={s['girth']}, cycles={s['num_cycles']}")
    
    print("\nPassing graphs:")
    for r in passes:
        s = r['structure']
        print(f"  {r['name']}: cyclomatic={s['cyclomatic_number']}, girth={s['girth']}, cycles={s['num_cycles']}")
    
    # Key insight
    print("\n" + "="*60)
    print("KEY INSIGHT")
    print("="*60)
    
    fail_cyclomatic = [r['structure']['cyclomatic_number'] for r in fails]
    pass_cyclomatic = [r['structure']['cyclomatic_number'] for r in passes]
    
    print(f"\nFailing graphs cyclomatic numbers: {fail_cyclomatic}")
    print(f"Passing graphs cyclomatic numbers: {pass_cyclomatic}")
    
    if all(c == 0 for c in fail_cyclomatic) and all(c > 0 for c in pass_cyclomatic):
        print("\n*** CRITICAL FINDING ***")
        print("R1211 FAILS iff cyclomatic_number = 0 (trees)")
        print("R1211 PASSES iff cyclomatic_number > 0 (has cycles)")
        print("\nHypothesis: R1211 holds for all graphs with at least one cycle!")
    else:
        print("\nPattern not as simple as expected.")
        print("Need further analysis...")
    
    # Save results
    with open('research/r1211_cycle_structure_analysis.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/r1211_cycle_structure_analysis.json")


if __name__ == "__main__":
    main()
