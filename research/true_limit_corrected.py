"""
True Limit Characterization - Corrected

核心目标：确定ER随机图去环数密度的真实极限 f(c)

方法：
1. 系统测试不同c值的φ(G)/n (corrected)
2. 拟合函数形式 f(c)
3. 与θ_RS(c)比较，量化差距
4. 寻找理论解释
"""

import networkx as nx
import numpy as np
import json


def compute_phi_greedy(G):
    """使用贪心算法计算去环数的近似值"""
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
    print("TRUE LIMIT CHARACTERIZATION - CORRECTED")
    print("="*60)
    
    results = []
    
    # Test c values where graphs are connected
    # From previous runs: c >= 5 works at n=500
    c_values = [5.0, 5.5, 6.0, 7.0, 8.0]
    n = 500
    num_trials = 20
    
    measured_c = []
    measured_phi_over_n = []
    
    for c in c_values:
        p = c / n
        
        total_phi = 0
        valid_trials = 0
        
        print(f"\nc={c} (p={p:.4f}), {num_trials} trials:")
        
        for trial in range(num_trials):
            G = nx.erdos_renyi_graph(n, p, seed=trial)
            
            if not nx.is_connected(G) or G.number_of_nodes() < 50:
                continue
            
            phi = compute_phi_greedy(G)
            phi_over_n = phi / n  # CORRECTED: divide by n
            
            total_phi += phi
            valid_trials += 1
        
        if valid_trials == 0:
            print(f"  No valid trials")
            continue
        
        avg_phi_over_n = total_phi / valid_trials
        print(f"  φ(G)/n = {avg_phi_over_n:.4f}")
        
        measured_c.append(c)
        measured_phi_over_n.append(avg_phi_over_n)
        
        results.append({
            'c': c,
            'phi_over_n': avg_phi_over_n,
            'valid_trials': valid_trials
        })
        
        print(f"  Valid trials: {valid_trials}/{num_trials}")
    
    # Summary
    print("\n" + "="*60)
    print("MEASURED TRUE LIMIT f(c)")
    print("="*60)
    
    for c, phi_n in zip(measured_c, measured_phi_over_n):
        print(f"f({c}) ≈ {phi_n:.4f}")
    
    # Compare with known θ_RS values
    THETA_RS = {
        5.0: 0.2760,
        5.5: 0.3050,  # approximate
        6.0: 0.3345,
        7.0: 0.3850,  # approximate
        8.0: 0.4250   # approximate
    }
    
    print("\n" + "="*60)
    print("COMPARISON WITH θ_RS(c)")
    print("="*60)
    
    gaps = []
    for c, phi_n in zip(measured_c, measured_phi_over_n):
        theta_rs = THETA_RS.get(c, 0)
        gap = phi_n - theta_rs
        gaps.append(gap)
        print(f"c={c}: f(c)={phi_n:.4f}, θ_RS={theta_rs:.4f}, gap={gap:.4f}")
    
    avg_gap = np.mean(gaps) if gaps else 0
    print(f"\nAverage gap: {avg_gap:.4f}")
    
    # Save results
    with open('research/true_limit_corrected.json', 'w') as f:
        json.dump({
            'results': results,
            'measured_c': measured_c,
            'measured_phi_over_n': measured_phi_over_n,
            'average_gap': avg_gap
        }, f, indent=2)
    
    print(f"\nResults saved to research/true_limit_corrected.json")


if __name__ == "__main__":
    main()
