"""
Rayleigh property for θ-graphs at general weights — symbolic proof attempt

θ-graph: two vertices connected by three internally disjoint paths of lengths a,b,c ≥ 1.
Total edges = a+b+c, total vertices = a+b+c-1.

Goal: Prove Δ_ef ≥ 0 for all edge pairs e,f and all positive weights using sympy.
Strategy: Compute Z_G symbolically for θ-graph structure, then verify Rayleigh discriminant.

Reference: R1212-B (K₄ opposite pair AM-GM certificate), R1212-A (general weights form).
"""

import sympy as sp
from itertools import combinations

def theta_graph_polynomial(a, b, c):
    """
    Compute forest polynomial Z_θ(w) for θ-graph with path lengths a,b,c.
    
    θ-graph structure:
    - Two hub vertices u,v
    - Three paths between u,v with a,b,c edges respectively
    
    Forest types in θ-graph:
    1. Trees contained in single path: P_a ∪ P_b ∪ P_c types
    2. Forests with components on multiple paths
    
    Key observation: Any forest F in θ-graph is determined by:
    - Which paths have "full" segments from each end
    - Whether paths are "connected through" or "broken"
    
    We use decomposition by connectivity of hubs u,v:
    - Case 1: u,v disconnected in F
    - Case 2: u,v connected in F (exactly one path fully connects them)
    """
    
    # Create symbolic weights for all edges
    # Path A: edges a_0, a_1, ..., a_{a-1}
    # Path B: edges b_0, b_1, ..., b_{b-1}  
    # Path C: edges c_0, c_1, ..., c_{c-1}
    
    weights = {}
    
    # Path A edges
    for i in range(a):
        weights[f'a{i}'] = sp.symbols(f'a{i}', positive=True)
    
    # Path B edges
    for i in range(b):
        weights[f'b{i}'] = sp.symbols(f'b{i}', positive=True)
    
    # Path C edges
    for i in range(c):
        weights[f'c{i}'] = sp.symbols(f'c{i}', positive=True)
    
    # Forest counting for θ-graph
    # Use recursive structure along each path
    
    def path_forest_polynomial(n):
        """Forest polynomial for path graph P_n with n edges, n+1 vertices."""
        # For path P_n, forests are subsets of edges (no cycles possible)
        # Z(P_n) = ∏_{i=0}^{n-1} (1 + w_i)
        result = 1
        for i in range(n):
            result *= (1 + weights[f'a{i}'])
        return result
    
    # For θ-graph, we need more careful counting
    # Let's use the fact that any forest either:
    # (1) Has u,v in different components, or
    # (2) Has u,v connected via exactly one path
    
    # This requires computing contributions from each configuration
    # We'll use a different approach: enumerate all 2^(a+b+c) edge subsets
    # and check which are forests
    
    all_edges = [f'a{i}' for i in range(a)] + [f'b{i}' for i in range(b)] + [f'c{i}' for i in range(c)]
    n_vertices = a + b + c - 1
    
    Z = 0
    
    # Enumerate all edge subsets (this becomes expensive fast)
    # For symbolic computation with small a,b,c only
    if a + b + c > 10:
        raise ValueError("Symbolic enumeration too expensive for this size")
    
    for mask in range(1 << len(all_edges)):
        subset = [all_edges[i] for i in range(len(all_edges)) if (mask >> i) & 1]
        
        # Check if subset forms a forest (no cycles)
        # In θ-graph, cycle exists iff all three paths have at least one edge
        # and the edges form a closed loop
        
        # Simpler: count edges vs connected components
        # Forest iff |E_F| ≤ |V_F| - comp(F)
        
        # For θ-graph specifically:
        # - If edges come from only 1 or 2 paths: always forest
        # - If edges from all 3 paths: check if they form cycle
        
        # Cycle condition: there exist edges on all 3 paths that connect u-v
        has_cycle = False
        
        if len(subset) >= 3:
            # Check if we have a cycle
            # A cycle exists iff we can go u→v on one path, v→u on another
            # This happens iff each path contributes at least one "connecting" edge
            
            # For simplicity in small cases, use graph connectivity check
            G_edges = [(i, i+1) for i in range(n_vertices - 1)]  # Simplified labeling
            # Actually need proper θ-graph vertex labeling
            
            # Label vertices properly for θ-graph
            # Total vertices = a + b + c - 1
            # Vertex 0 = hub u
            # Vertex n_vertices-1 = hub v
            # Path A uses vertices 1 to a (a edges: 0→1→...→a)
            # Path B uses vertices a+1 to a+b (b edges: 0→a+1→...→a+b→v)
            # Path C uses vertices a+b+1 to a+b+c-1 (c edges: 0→a+b+1→...→v)
            
            # Simpler labeling:
            # Hub u = vertex 0
            # Hub v = vertex n_vertices - 1
            # Path A internal: vertices 1, 2, ..., a-1 (if a > 1), edges: 0→1, 1→2, ..., a-1→v
            # Actually for θ(a,b,c):
            # - Path A has a edges connecting u,v via a-1 internal vertices
            # - Path B has b edges connecting u,v via b-1 internal vertices  
            # - Path C has c edges connecting u,v via c-1 internal vertices
            
            # Correct vertex count: 1 (u) + (a-1) + (b-1) + (c-1) + 1 (v) = a+b+c-2
            # But we defined n_vertices = a+b+c-1 earlier, so let's fix:
            n_vertices_actual = a + b + c - 1  # This is correct for a,b,c ≥ 1
            
            # Vertices: 0 = u, n_vertices_actual-1 = v
            # Path A: 0 → 1 → 2 → ... → a → v (a edges, a-1 internal nodes)
            # Path B: 0 → a+1 → a+2 → ... → a+b → v (b edges, b-1 internal nodes)
            # Path C: 0 → a+b+1 → a+b+2 → ... → a+b+c-1 = v (c edges, c-1 internal nodes)
            
            # Build adjacency for subset
            adj = {i: set() for i in range(n_vertices_actual)}
            
            # Path A edges: connect 0→1→2→...→a→v where v = a+b+c-1
            edge_idx = 0
            path_a_nodes = list(range(a + 1))  # 0, 1, 2, ..., a
            for i in range(a):
                if (mask >> edge_idx) & 1:
                    u_node, v_node = path_a_nodes[i], path_a_nodes[i+1]
                    if u_node in adj and v_node in adj:
                        adj[u_node].add(v_node)
                        adj[v_node].add(u_node)
                edge_idx += 1
            
            # Path B edges: connect 0→(a+1)→(a+2)→...→(a+b)→v
            edge_idx_start = a
            path_b_nodes = [0] + list(range(a + 1, a + b + 1)) + [n_vertices_actual - 1]
            for i in range(b):
                if (mask >> edge_idx) & 1:
                    u_node, v_node = path_b_nodes[i], path_b_nodes[i+1]
                    if u_node in adj and v_node in adj:
                        adj[u_node].add(v_node)
                        adj[v_node].add(u_node)
                edge_idx += 1
            
            # Path C edges: connect 0→(a+b+1)→(a+b+2)→...→v
            path_c_nodes = [0] + list(range(a + b + 1, a + b + c)) + [n_vertices_actual - 1]
            for i in range(c):
                if (mask >> edge_idx) & 1:
                    u_node, v_node = path_c_nodes[i], path_c_nodes[i+1]
                    if u_node in adj and v_node in adj:
                        adj[u_node].add(v_node)
                        adj[v_node].add(u_node)
                edge_idx += 1
            
            # Check for cycle using DFS
            visited = set()
            has_cycle = False
            
            def dfs_cycle(node, parent):
                visited.add(node)
                for neighbor in adj[node]:
                    if neighbor == parent:
                        continue
                    if neighbor in visited:
                        return True
                    if dfs_cycle(neighbor, node):
                        return True
                return False
            
            # Start DFS from vertex 0
            if dfs_cycle(0, -1):
                has_cycle = True
        
        if not has_cycle:
            # Add contribution to Z
            term = 1
            for i in range(len(all_edges)):
                if (mask >> i) & 1:
                    term *= weights[all_edges[i]]
            Z += term
    
    return sp.expand(Z), weights, all_edges


def compute_rayleigh_discriminant(Z, e, f, all_edges, weights):
    """
    Compute Δ_ef = Z_10 * Z_01 - Z_00 * Z_11
    
    Where:
    - Z_00: e,f both absent
    - Z_10: e present, f absent  
    - Z_01: e absent, f present
    - Z_11: e,f both present
    """
    
    e_idx = all_edges.index(e)
    f_idx = all_edges.index(f)
    
    def extract_Z(mask_bit, other_bit):
        """Extract coefficient of w_e^mask_bit * w_f^other_bit."""
        result = 0
        for mask in range(1 << len(all_edges)):
            # Check if edge e,f match the required pattern
            e_present = (mask >> e_idx) & 1
            f_present = (mask >> f_idx) & 1
            
            if e_present != mask_bit or f_present != other_bit:
                continue
            
            # Get subset excluding e,f
            subset = [all_edges[i] for i in range(len(all_edges)) 
                     if i != e_idx and i != f_idx and ((mask >> i) & 1)]
            
            # Compute term value
            term = 1
            for edge in subset:
                term *= weights[edge]
            
            result += term
        
        return sp.simplify(result)
    
    Z_00 = extract_Z(0, 0)
    Z_10 = extract_Z(1, 0)
    Z_01 = extract_Z(0, 1)
    Z_11 = extract_Z(1, 1)
    
    Delta = sp.simplify(Z_10 * Z_01 - Z_00 * Z_11)
    
    return Delta, Z_00, Z_10, Z_01, Z_11


# Test with smallest non-trivial θ-graph: θ(1,1,1) = K_{2,3} with parallel edges
print("Testing θ(1,1,1)...")
try:
    Z_theta, weights, all_edges = theta_graph_polynomial(1, 1, 1)
    print(f"Z_θ(1,1,1) = {Z_theta}")
    
    # Test Rayleigh for edge pair (a0, b0)
    Delta, Z00, Z10, Z01, Z11 = compute_rayleigh_discriminant(Z_theta, 'a0', 'b0', all_edges, weights)
    print(f"Δ_(a0,b0) = {Delta}")
    
    # Check if Delta is non-negative for all positive weights
    # For symbolic verification, check if all coefficients are non-negative
    coeffs = Delta.as_coefficients_dict()
    print(f"Coefficients of Δ: {list(coeffs.keys())}")
    
except Exception as ex:
    print(f"Error: {ex}")
    import traceback
    traceback.print_exc()

print("\nTesting θ(1,1,2)...")
try:
    Z_theta2, weights2, all_edges2 = theta_graph_polynomial(1, 1, 2)
    print(f"Number of terms in Z_θ(1,1,2): {len(Z_theta2.as_ordered_terms())}")
    
    Delta2, _, _, _, _ = compute_rayleigh_discriminant(Z_theta2, 'a0', 'b0', all_edges2, weights2)
    print(f"Δ_(a0,b0) for θ(1,1,2): {Delta2}")
    
except Exception as ex:
    print(f"Error: {ex}")
    import traceback
    traceback.print_exc()
