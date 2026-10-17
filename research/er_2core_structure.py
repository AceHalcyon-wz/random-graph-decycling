"""
ER 2-Core Structure Analysis

核心目标：详细分析 ER 随机图 2-core 的结构特征

方法：
1. 生成 ER 随机图
2. 提取 2-core
3. 分析 2-core 的大小、密度、度分布
4. 验证理论预测
"""

import networkx as nx
import numpy as np
from scipy import stats
import json


def get_2_core_subgraph(G):
    """
    获取图的 2-core 子图
    """
    core_number = nx.core_number(G)
    core_nodes = [node for node, cn in core_number.items() if cn >= 2]
    return G.subgraph(core_nodes), core_number


def analyze_2_core_properties(G):
    """
    分析 2-core 的各种性质
    """
    core, core_number = get_2_core_subgraph(G)
    
    if len(core) < 3:
        return None
    
    n_core = len(core)
    m_core = core.number_of_edges()
    
    # Degree distribution in 2-core
    degrees = [d for _, d in core.degree()]
    avg_degree = np.mean(degrees) if degrees else 0
    min_degree = min(degrees) if degrees else 0
    max_degree = max(degrees) if degrees else 0
    
    # Density
    density = m_core / (n_core * (n_core - 1) / 2) if n_core > 1 else 0
    
    # Check if 2-core is connected
    is_connected = nx.is_connected(core) if n_core > 0 else False
    
    # Number of cycles (cyclomatic number)
    cyclomatic = m_core - n_core + 1 if is_connected else m_core - n_core + nx.number_connected_components(core)
    
    return {
        'n_core': n_core,
        'm_core': m_core,
        'avg_degree': avg_degree,
        'min_degree': min_degree,
        'max_degree': max_degree,
        'density': density,
        'is_connected': is_connected,
        'cyclomatic': cyclomatic
    }


def main():
    print("="*60)
    print("ER 2-CORE STRUCTURE ANALYSIS")
    print("="*60)
    
    results = []
    
    # Test different c values
    c_values = [3.0, 4.0, 5.0, 6.0]
    n = 500
    num_trials = 50
    
    for c in c_values:
        p = c / n
        
        total_n_core = 0
        total_m_core = 0
        total_avg_degree = 0
        valid_trials = 0
        
        print(f"\nc={c} (p={p:.4f}), {num_trials} trials:")
        
        for trial in range(num_trials):
            G = nx.erdos_renyi_graph(n, p, seed=trial)
            
            props = analyze_2_core_properties(G)
            
            if props is None or props['n_core'] < 10:
                continue
            
            total_n_core += props['n_core']
            total_m_core += props['m_core']
            total_avg_degree += props['avg_degree']
            valid_trials += 1
        
        if valid_trials == 0:
            print(f"  No valid 2-cores found")
            continue
        
        avg_n_core = total_n_core / valid_trials
        avg_m_core = total_m_core / valid_trials
        avg_avg_degree = total_avg_degree / valid_trials
        
        ratio_n = avg_n_core / n
        
        print(f"  Avg 2-core size: {avg_n_core:.1f} ({ratio_n:.3f} × n)")
        print(f"  Avg edges in 2-core: {avg_m_core:.1f}")
        print(f"  Avg degree in 2-core: {avg_avg_degree:.3f}")
        print(f"  Expected avg degree: {c:.3f}")
        
        results.append({
            'c': c,
            'n': n,
            'p': p,
            'valid_trials': valid_trials,
            'avg_n_core': avg_n_core,
            'ratio_n_core': ratio_n,
            'avg_m_core': avg_m_core,
            'avg_degree': avg_avg_degree
        })
        
        print(f"  Comparison: 2-core has {ratio_n:.1%} of vertices but likely {ratio_n:.1%} of cycles!")
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    print("\nKey insight: The 2-core contains most of the cyclic structure.")
    print("Even though it may have fewer vertices than the full graph,")
    print("it contains almost all the cycles (and thus determines φ(G)).")
    
    # Save results
    with open('research/er_2core_structure.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/er_2core_structure.json")


if __name__ == "__main__":
    main()
