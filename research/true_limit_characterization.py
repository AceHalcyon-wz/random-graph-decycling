"""
True Limit Characterization Study

核心目标：确定ER随机图去环数密度的真实极限 f(c)

方法：
1. 系统测试不同c值的φ(G)/n
2. 拟合函数形式 f(c)
3. 与θ_RS(c)比较，量化差距
4. 寻找理论解释
"""

import networkx as nx
import numpy as np
from scipy import optimize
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


def fit_limit_function(c_values, phi_over_n_values):
    """
    尝试拟合极限函数的形式
    """
    c_array = np.array(c_values)
    phi_array = np.array(phi_over_n_values)
    
    # Try different functional forms
    results = {}
    
    # Form 1: Linear shift from theta_RS
    # f(c) = theta_RS(c) + delta
    def linear_shift(params, c):
        theta_rs = params[0] + params[1]*c + params[2]*c**2  # Simple quadratic approximation
        delta = params[3]
        return theta_rs + delta
    
    # Form 2: Different functional form
    # f(c) = a*c + b
    def linear_form(params, c):
        return params[0]*c + params[1]
    
    # Form 3: f(c) = theta_RS(c) * factor
    def scaled_form(params, c):
        theta_rs = params[0] + params[1]*c + params[2]*c**2
        factor = params[3]
        return theta_rs * factor
    
    # Fit linear form
    popt_linear, _ = optimize.curve_fit(linear_form, c_array, phi_array, p0=[0.1, 0.1])
    results['linear'] = {
        'params': popt_linear,
        'formula': f'f(c) = {popt_linear[0]:.4f}*c + {popt_linear[1]:.4f}'
    }
    
    return results


def main():
    print("="*60)
    print("TRUE LIMIT CHARACTERIZATION")
    print("="*60)
    
    results = []
    
    # Test more c values
    c_values = [3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0]
    n = 500
    num_trials = 30
    
    measured_phi_over_n = []
    measured_c = []
    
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
            phi_over_n = phi / n
            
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
    
    # Fit function
    print("\n" + "="*60)
    print("FITTING TRUE LIMIT FUNCTION")
    print("="*60)
    
    fits = fit_limit_function(measured_c, measured_phi_over_n)
    
    for name, fit_info in fits.items():
        print(f"\n{name.upper()} FORM:")
        print(f"  {fit_info['formula']}")
    
    # Save results
    with open('research/true_limit_characterization.json', 'w') as f:
        json.dump({
            'results': results,
            'fits': fits,
            'measured_c': measured_c,
            'measured_phi_over_n': measured_phi_over_n
        }, f, indent=2)
    
    print(f"\nResults saved to research/true_limit_characterization.json")


if __name__ == "__main__":
    main()
