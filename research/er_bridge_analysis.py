"""
ER Random Graph Bridge Analysis

核心目标：分析 ER 随机图 G(n,c/n) 中桥边的存在性

方法：
1. 生成不同 c 值的 ER 随机图
2. 统计桥边比例
3. 确定桥边消失的临界 c 值
"""

import networkx as nx
import numpy as np
import json


def analyze_bridges_in_er_graphs(n_values, c_values, num_trials=100):
    """
    分析不同参数下 ER 随机图的桥边情况
    """
    results = []
    
    print("="*60)
    print("ER RANDOM GRAPH BRIDGE ANALYSIS")
    print("="*60)
    
    for n in n_values:
        for c in c_values:
            p = c / n
            
            total_bridges = 0
            graphs_with_bridges = 0
            graphs_without_bridges = 0
            
            print(f"\nn={n}, c={c} (p={p:.4f}), {num_trials} trials:")
            
            for trial in range(num_trials):
                G = nx.erdos_renyi_graph(n, p, seed=trial)
                
                # Skip disconnected graphs (they always have bridges)
                if not nx.is_connected(G):
                    continue
                
                bridges = list(nx.bridges(G))
                num_bridges = len(bridges)
                
                total_bridges += num_bridges
                
                if num_bridges > 0:
                    graphs_with_bridges += 1
                else:
                    graphs_without_bridges += 1
            
            avg_bridges = total_bridges / max(graphs_with_bridges + graphs_without_bridges, 1)
            bridge_prob = graphs_with_bridges / max(graphs_with_bridges + graphs_without_bridges, 1)
            
            print(f"  Avg bridges per graph: {avg_bridges:.3f}")
            print(f"  Prob(has bridges): {bridge_prob:.3f}")
            print(f"  Graphs without bridges: {graphs_without_bridges}/{graphs_with_bridges + graphs_without_bridges}")
            
            results.append({
                'n': n,
                'c': c,
                'p': p,
                'num_trials': num_trials,
                'total_bridges': total_bridges,
                'graphs_with_bridges': graphs_with_bridges,
                'graphs_without_bridges': graphs_without_bridges,
                'avg_bridges': avg_bridges,
                'bridge_probability': bridge_prob
            })
    
    return results


def main():
    print("\nStarting ER bridge analysis...")
    
    # Test parameters
    n_values = [100, 200, 500]  # Different graph sizes
    c_values = [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0]  # Different average degrees
    
    results = analyze_bridges_in_er_graphs(n_values, c_values, num_trials=50)
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    # Find threshold where bridges disappear
    print("\nBridge probability by c (averaged over n):")
    
    c_probs = {}
    for r in results:
        c = r['c']
        if c not in c_probs:
            c_probs[c] = []
        c_probs[c].append(r['bridge_probability'])
    
    for c in sorted(c_probs.keys()):
        avg_prob = np.mean(c_probs[c])
        print(f"  c={c}: bridge_prob={avg_prob:.3f}")
    
    # Save results
    with open('research/er_bridge_analysis.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/er_bridge_analysis.json")


if __name__ == "__main__":
    main()
