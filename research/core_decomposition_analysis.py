"""
ER Graph Core Decomposition Analysis

核心目标：分析 ER 随机图中 φ(G) 与 φ(2-core) 的关系

方法：
1. 生成 ER 随机图
2. 计算完整图的φ(G)
3. 计算 2-core 的φ(2-core)
4. 比较两者关系
"""

import networkx as nx
import numpy as np
import json


def compute_phi_greedy(G):
    """
    使用贪心算法计算去环数的近似值
    """
    if G.number_of_nodes() == 0:
        return 0
    
    H = G.copy()
    phi = 0
    
    max_iterations = G.number_of_nodes() * 2
    
    for _ in range(max_iterations):
        try:
            cycles = list(nx.cycle_basis(H))
        except:
            break
        
        if not cycles:
            break
        
        # Remove one vertex from each cycle (greedy)
        v = cycles[0][0]  # Remove first vertex in first cycle
        H.remove_node(v)
        phi += 1
    
    return phi


def get_2_core(G):
    """
    获取图的 2-core
    """
    return nx.core_number(G)


def analyze_core_decomposition(n_values, c_values, num_trials=50):
    """
    分析不同参数下 ER 随机图的核心分解
    """
    results = []
    
    print("="*60)
    print("ER GRAPH CORE DECOMPOSITION ANALYSIS")
    print("="*60)
    
    for n in n_values:
        for c in c_values:
            p = c / n
            
            total_phi_G = 0
            total_phi_core = 0
            total_n_core = 0
            valid_trials = 0
            
            print(f"\nn={n}, c={c} (p={p:.4f}), {num_trials} trials:")
            
            for trial in range(num_trials):
                G = nx.erdos_renyi_graph(n, p, seed=trial)
                
                # Skip disconnected or too small graphs
                if G.number_of_nodes() < 10:
                    continue
                
                # Compute φ(G)
                phi_G = compute_phi_greedy(G)
                
                # Get 2-core
                core_number = get_2_core(G)
                
                # Extract 2-core subgraph
                core_nodes = [node for node, cn in core_number.items() if cn >= 2]
                
                if len(core_nodes) < 3:
                    # No meaningful 2-core
                    continue
                
                G_core = G.subgraph(core_nodes)
                phi_core = compute_phi_greedy(G_core)
                
                total_phi_G += phi_G
                total_phi_core += phi_core
                total_n_core += len(core_nodes)
                valid_trials += 1
            
            if valid_trials == 0:
                print(f"  No valid trials")
                continue
            
            avg_phi_G = total_phi_G / valid_trials
            avg_phi_core = total_phi_core / valid_trials
            avg_n_core = total_n_core / valid_trials
            avg_n = n
            
            ratio = avg_phi_core / max(avg_phi_G, 1)
            core_ratio = avg_n_core / avg_n
            
            print(f"  Avg φ(G): {avg_phi_G:.3f}")
            print(f"  Avg φ(2-core): {avg_phi_core:.3f}")
            print(f"  Ratio φ(2-core)/φ(G): {ratio:.3f}")
            print(f"  Core size ratio: {core_ratio:.3f}")
            
            results.append({
                'n': n,
                'c': c,
                'p': p,
                'valid_trials': valid_trials,
                'avg_phi_G': avg_phi_G,
                'avg_phi_core': avg_phi_core,
                'avg_n_core': avg_n_core,
                'phi_ratio': ratio,
                'core_ratio': core_ratio
            })
    
    return results


def main():
    print("\nStarting core decomposition analysis...")
    
    # Test parameters
    n_values = [100, 200, 500]
    c_values = [3.0, 4.0, 5.0, 6.0]
    
    results = analyze_core_decomposition(n_values, c_values, num_trials=30)
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    print("\nKey observation: How close is φ(2-core) to φ(G)?")
    print("If ratio ≈ 1, then φ(G) ≈ φ(2-core), supporting the hypothesis.")
    
    # Save results
    with open('research/core_decomposition_analysis.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/core_decomposition_analysis.json")


if __name__ == "__main__":
    main()
