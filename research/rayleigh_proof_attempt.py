"""
Attack on R1211: Proving Rayleigh property for general graphs
Focus on Route A: Discriminant bound induction (GAP-47)

Key insight: Need to prove existence of "good edge" g such that:
    Psi(g) >= -2 * sqrt(Delta_0 * Delta_1)

Strategy: Analyze structure of CROSS term and find sufficient conditions
"""

import sympy as sp
import numpy as np
import networkx as nx
from itertools import combinations

def compute_rayleigh_residual(G, e, f, weights):
    """
    Compute Delta_ef = Z_10*Z_01 - Z_00*Z_11 for graph G
    e,f are edges, weights is dict {edge: weight}
    
    Z decomposition along edges e,f:
    Z = Z_00 + w_e*Z_10 + w_f*Z_01 + w_e*w_f*Z_11
    
    where Z_ab counts forests where:
    - a=0/1: edge e not included/included
    - b=0/1: edge f not included/included
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    m = len(edges)
    
    # Map edges to indices
    e_idx = edges.index(e)
    f_idx = edges.index(f)
    
    # Initialize polynomial coefficients (in w_e, w_f)
    # Coeff[i,j] stores coefficient of w_e^i * w_f^j
    coeffs = { (0,0): 0, (1,0): 0, (0,1): 0, (1,1): 0 }
    
    # Enumerate all forest subsets
    for k in range(m+1):
        for subset in combinations(range(m), k):
            # Check if this subset forms a forest
            temp_edges = [edges[i] for i in subset]
            if len(temp_edges) > n-1:
                continue
                
            # Quick cycle check using union-find
            parent = list(range(n))
            def find(x):
                if parent[x] != x:
                    parent[x] = find(parent[x])
                return parent[x]
            
            def union(x, y):
                px, py = find(x), find(y)
                if px == py:
                    return False
                parent[px] = py
                return True
            
            is_forest = True
            for u, v in temp_edges:
                if not union(u, v):
                    is_forest = False
                    break
            
            if not is_forest:
                continue
            
            # Compute weight contribution
            w_prod = 1
            has_e = e_idx in subset
            has_f = f_idx in subset
            
            for idx in subset:
                w_prod *= weights[edges[idx]]
            
            # Add to appropriate coefficient
            coeffs[(has_e, has_f)] += w_prod
    
    # Extract Z values
    Z_00 = coeffs[(0,0)]
    Z_10 = coeffs[(1,0)]
    Z_01 = coeffs[(0,1)]
    Z_11 = coeffs[(1,1)]
    
    # Rayleigh residual
    Delta = Z_10 * Z_01 - Z_00 * Z_11
    
    return Delta, (Z_00, Z_10, Z_01, Z_11)


def verify_rayleigh_for_graph(G, num_samples=100):
    """
    Verify Rayleigh property for all edge pairs in G
    """
    n = G.number_of_nodes()
    edges = list(G.edges())
    
    all_pass = True
    
    for e, f in combinations(edges, 2):
        for _ in range(num_samples):
            # Random positive weights
            weights = {edge: np.random.uniform(0.1, 10) for edge in edges}
            
            Delta, _ = compute_rayleigh_residual(G, e, f, weights)
            
            if Delta < -1e-10:  # Allow small numerical error
                print(f"FAIL: Edge pair {e},{f} gives Delta = {Delta}")
                all_pass = False
                return False
    
    return all_pass


# Test on specific graphs
if __name__ == "__main__":
    # Test on K5 (the hardest case)
    print("Testing K5...")
    K5 = nx.complete_graph(5)
    result = verify_rayleigh_for_graph(K5, num_samples=50)
    print(f"K5 passes: {result}\n")
    
    # Test on Petersen graph
    print("Testing Petersen graph...")
    P = nx.petersen_graph()
    result = verify_rayleigh_for_graph(P, num_samples=50)
    print(f"Petersen passes: {result}\n")
    
    # Symbolic verification for small cases
    print("Symbolic verification for C4...")
    C4 = nx.cycle_graph(4)
    
    # Define symbolic weights
    w = sp.symbols('w0:6', positive=True)
    weights = {edge: w[i] for i, edge in enumerate(C4.edges())}
    
    # Pick two opposite edges
    edges = list(C4.edges())
    Delta, Z_vals = compute_rayleigh_residual(C4, edges[0], edges[2], weights)
    
    print(f"Delta expression: {sp.factor(Delta)}")
    poly = Delta.as_poly()
    if poly is not None:
        print(f"All coefficients non-negative: {all(coef >= 0 for coef in poly.coeffs())}")
    else:
        print("Could not extract polynomial form")
