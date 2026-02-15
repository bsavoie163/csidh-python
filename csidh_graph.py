import numpy as np
import networkx as nx
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from csidh_primes import li_primes
from montgomery_elliptic_curves import MontgomeryCurve
from isogenies import velu_isogeny


def get_high_contrast_colors(n):
    """Generate n distinct colors using preset list."""
    # Predefined colors 
    preset_colors = [
        '#FF0000', '#0000FF', '#00FF00', '#FFA500', '#800080',  
        '#FF00FF', '#00FFFF', '#FFFF00', '#FF4500', '#9400D3',  
        '#32CD32', '#FF1493', '#1E90FF', '#FFD700', '#8B4513', 
        '#00CED1', '#FF69B4', '#7CFC00', '#8A2BE2', '#DC143C'   
    ]
    
    # If we need more colors than preset, generate additional ones
    if n <= len(preset_colors):
        return preset_colors[:n]
    
    # Fallback: generate using hue cycling
    colors = preset_colors[:]
    for i in range(len(preset_colors), n):
        hue = i / n
        r = int(255 * (1 - abs(hue * 6 % 2 - 1)))
        g = int(255 * (1 - abs((hue * 6 + 4) % 2 - 1)))
        b = int(255 * (1 - abs((hue * 6 + 2) % 2 - 1)))
        colors.append(f'#{r:02x}{g:02x}{b:02x}')
    
    return colors

def csidh_graph(p):
    li_primes_list = sorted(list(li_primes(p)))
    n = len(li_primes_list)
    concat_li = ''.join(str(li_primes_list[i])+" * " for i in range(0,n -1)) + str(li_primes_list[n-1])
    supersingular_A = []
    for A in range(p):
        if MontgomeryCurve(A,p).is_supersingular():
            supersingular_A.append(A)

    # Create the CSIDH graph for p
    G = nx.DiGraph()
    G.add_nodes_from(supersingular_A)

    # Add directed edges with 'l' as an attribute
    for A in supersingular_A:
        for l in li_primes_list:
            target = velu_isogeny(A, p, l,0)
            G.add_edge(A, target, l=l)

    # Get unique l values (sorted)
    unique_l_values = sorted(set(li_primes_list))
    num_colors = len(unique_l_values)

    # Generate high-contrast colors for each l value
    colors_list = get_high_contrast_colors(num_colors)
    l_colors = {unique_l_values[i]: colors_list[i] for i in range(num_colors)}

    # ====== Order vertices by following the chain of smallest prime ======
    l_0 = li_primes_list[0]  # Smallest prime

    # Start with vertex 0 at the top
    vertex_order = [0]

    # Follow the chain for the remaining vertices
    current = 0
    for _ in range(len(supersingular_A) - 1):
        next_vertex = velu_isogeny(current, p, l_0,0)
        vertex_order.append(next_vertex)
        current = next_vertex

    # Now use this ordering for the circular layout
    pos = {}
    if len(vertex_order) > 0:
        radius = 1.0
        angle_step = 2 * np.pi / len(vertex_order)
        
        # Place vertex 0 at the top (angle = -π/2)
        for i, node in enumerate(vertex_order):
            # Start at the top and go clockwise
            angle = np.pi/2 + i * angle_step
            pos[node] = (radius * np.cos(angle), radius * np.sin(angle))

    # ====== Visualization ======
    plt.figure(figsize=(12, 12))

    # Draw nodes (light brown circles like in the second image)
    nx.draw_networkx_nodes(G, pos, 
                        node_color='#F0E68C',  # Light brown/khaki
                        node_size=800,
                        alpha=0.95,
                        edgecolors='black',
                        linewidths=2)

    # Draw vertex labels (A values)
    nx.draw_networkx_labels(G, pos, 
                        labels={node: f"{node}" for node in G.nodes()},
                        font_size=14, 
                        font_weight='bold')

    # Draw edges grouped by l value with different colors
    for l_value in unique_l_values:
        edges_with_l = [(u, v) for u, v, d in G.edges(data=True) if d.get('l') == l_value]
        if edges_with_l:
            # Set thicker edges for better visibility
            width = 3.5 if l_value == li_primes_list[0] else 2.5  # Thicker for first prime
            
            nx.draw_networkx_edges(G, pos, edgelist=edges_with_l,
                                edge_color=[l_colors[l_value]],
                                arrows=True,
                                arrowsize=25,
                                width=width,
                                alpha=0.9,
                                arrowstyle='->',
                                min_source_margin=20,
                                min_target_margin=20)

    # Add legend for edge colors
    legend_patches = [mpatches.Patch(color=l_colors[l], label=f'$\ell = {l}$') 
                    for l in unique_l_values]

    plt.legend(handles=legend_patches, 
            loc='upper right',
            title="Isogeny degree",
            fontsize=12,
            title_fontsize=14,
            framealpha=0.9,
            fancybox=True)

    # Set title
    plt.title(f"CSIDH Graph for p = {p} = 4 * {concat_li} - 1", fontsize=18, fontweight='bold')
    plt.axis('off')
    plt.tight_layout()
    plt.show(block=True)  # This blocks until window closes
    plt.close('all')    
