"""
Large-n Gap Analysis

核心目标：测试大n下φ(G)/n - θ_RS(c)的间隙是否缩小

方法：
1. 生成更大规模的ER随机图 (n=2000, 5000)
2. 计算φ(G)/n
3. 比较与θ_RS(c)的差距
4. 观察间隙随n的变化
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
        
        v = cycles[0][0]
        H.remove_node(v)
        phi += 1
    
    return phi


def main():
    print("="*60)
    print("LARGE-N GAP ANALYSIS")
    print("="*60)
    
    results = []
    
    # Known θ_RS values
    THETA_RS = {
        3.0: 0.1348,
        4.0: 0.2005,
        5.0: 0.2760,
        6.0: 0.3345
    }
    
    # Test larger n values
    n_values = [2000, 5000]
    c_values = [4.0, 5.0, 6.0]
    num_trials = 10  # Fewer trials for large n
    
    for c in c_values:
        theta_rs = THETA_RS[c]
        
        print(f"\nc={c}: θ_RS(c) = {theta_rs:.4f}")
        print("-"*60)
        
        for n in n_values:
            p = c / n
            
            total_phi = 0
            valid_trials = 0
            
            print(f"  n={n} (p={p:.4f}), {num_trials} trials:")
            
            for trial in range(num_trials):
                print(f"    Trial {trial+1}/{num_trials}...", end=" ", flush=True)
                
                G = nx.erdos_renyi_graph(n, p, seed=trial)
                
                if not nx.is_connected(G) or G.number_of_nodes() < 50:
                    print("SKIP (disconnected)")
                    continue
                
                phi = compute_phi_greedy(G)
                phi_over_n = phi / n
                
                total_phi += phi
                valid_trials += 1
                
                print(f"φ/n = {phi_over_n:.4f}, gap = {phi_over_n - theta_rs:.4f}")
            
            if valid_trials == 0:
                print(f"  No valid trials")
                continue
            
            avg_phi = total_phi / valid_trials
            avg_phi_over_n = avg_phi / n
            gap = avg_phi_over_n - theta_rs
            
            print(f"\n  Average φ(G)/n = {avg_phi_over_n:.4f}")
            print(f"  Gap from θ_RS = {gap:.4f}")
            
            results.append({
                'c': c,
                'n': n,
                'p': p,
                'valid_trials': valid_trials,
                'avg_phi_over_n': avg_phi_over_n,
                'theta_rs': theta_rs,
                'gap': gap
            })
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    print("\nKey question: Does the gap shrink as n increases?")
    print("If gap → 0 as n→∞, then P1a may still be true.")
    print("If gap stays ~0.13, then P1a is FALSE.")
    
    # Save results
    with open('research/large_n_gap_analysis.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/large_n_gap_analysis.json")


if __name__ == "__main__":
    main()
