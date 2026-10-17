"""
Direct φ(G)/n Convergence Study

核心目标：直接研究 ER 随机图中φ(G)/n的收敛行为

方法：
1. 生成不同c值的ER随机图
2. 计算φ(G)/n
3. 观察收敛行为和依赖关系
4. 与θ_RS(c)比较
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
    print("DIRECT PHI(G)/N CONVERGENCE STUDY")
    print("="*60)
    
    results = []
    
    # Known θ_RS values
    THETA_RS = {
        3.0: 0.1348,
        4.0: 0.2005,
        5.0: 0.2760,
        6.0: 0.3345
    }
    
    # Test different n and c values
    n_values = [100, 200, 500, 1000]
    c_values = [3.0, 4.0, 5.0, 6.0]
    num_trials = 20
    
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
                G = nx.erdos_renyi_graph(n, p, seed=trial)
                
                # Skip disconnected or too small
                if not nx.is_connected(G) or G.number_of_nodes() < 10:
                    continue
                
                phi = compute_phi_greedy(G)
                total_phi += phi
                valid_trials += 1
            
            if valid_trials == 0:
                print(f"    No valid trials")
                continue
            
            avg_phi = total_phi / valid_trials
            phi_over_n = avg_phi / n
            
            print(f"    φ(G)/n = {phi_over_n:.4f}")
            print(f"    Difference from θ_RS: {phi_over_n - theta_rs:.4f}")
            
            results.append({
                'c': c,
                'n': n,
                'p': p,
                'valid_trials': valid_trials,
                'avg_phi': avg_phi,
                'phi_over_n': phi_over_n,
                'theta_rs': theta_rs,
                'error': phi_over_n - theta_rs
            })
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    print("\nKey observations:")
    print("1. Does φ(G)/n converge as n increases?")
    print("2. Does it converge to θ_RS(c)?")
    print("3. What is the systematic error pattern?")
    
    # Save results
    with open('research/phi_convergence_study.json', 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nResults saved to research/phi_convergence_study.json")


if __name__ == "__main__":
    main()
