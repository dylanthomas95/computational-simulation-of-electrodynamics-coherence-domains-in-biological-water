#!/usr/bin/env python3
"""
Script per il prototipazione di modelli di coerenza QCD
Implementa modelli teorici e analisi avanzata con machine learning
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy import integrate, optimize, signal
from sklearn.cluster import SpectralClustering, AgglomerativeClustering
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE
import networkx as nx
from typing import List, Tuple, Dict
import pickle


class CoherenceModel:
    """Modello teorico per la dinamica di coerenza QCD"""
    
    def __init__(self, n_molecules, box_size, temperature):
        self.n_molecules = n_molecules
        self.box_size = box_size
        self.temperature = temperature
        
        # Physical constants
        self.kb = 1.380649e-23  # Boltzmann constant
        self.omega_0 = 2.45e13  # Coherence frequency (rad/s)
        self.dipole_moment = 1.85e-30  # Water dipole moment
        
        # Initialize system
        self.positions = np.random.rand(n_molecules, 3) * box_size
        self.phases = np.random.rand(n_molecules) * 2 * np.pi
        self.amplitudes = np.ones(n_molecules)
        self.domain_ids = np.zeros(n_molecules, dtype=int)
        
    def kuramoto_model(self, coupling_strength, dt, n_steps):
        """
        Simula il modello di Kuramoto per oscillatori accoppiati
        dθ_i/dt = ω_i + (K/N) * Σ_j sin(θ_j - θ_i)
        """
        phases_history = np.zeros((n_steps, self.n_molecules))
        natural_frequencies = np.ones(self.n_molecules) * self.omega_0
        
        for step in range(n_steps):
            # Compute coupling term
            coupling = np.zeros(self.n_molecules)
            for i in range(self.n_molecules):
                phase_diffs = np.sin(self.phases - self.phases[i])
                coupling[i] = coupling_strength / self.n_molecules * np.sum(phase_diffs)
            
            # Update phases
            self.phases += (natural_frequencies + coupling) * dt
            self.phases = np.mod(self.phases, 2 * np.pi)
            
            phases_history[step] = self.phases
        
        return phases_history
    
    def compute_order_parameter(self, phases=None):
        """Calcola il parametro d'ordine di Kuramoto"""
        if phases is None:
            phases = self.phases
        complex_phases = np.exp(1j * phases)
        return np.abs(np.mean(complex_phases))
    
    def phase_transition_analysis(self, coupling_range, dt=0.01, n_steps=1000):
        """Analizza la transizione di fase al variare dell'accoppiamento"""
        order_params = []
        
        for K in coupling_range:
            # Reset phases
            self.phases = np.random.rand(self.n_molecules) * 2 * np.pi
            
            # Run simulation
            phases_history = self.kuramoto_model(K, dt, n_steps)
            
            # Compute final order parameter
            final_order = self.compute_order_parameter(phases_history[-1])
            order_params.append(final_order)
        
        return np.array(order_params)
    
    def spatial_kuramoto_model(self, coupling_strength, spatial_range, dt, n_steps):
        """
        Modello di Kuramoto con accoppiamento spaziale
        L'accoppiamento decade con la distanza
        """
        phases_history = np.zeros((n_steps, self.n_molecules))
        natural_frequencies = np.ones(self.n_molecules) * self.omega_0
        
        # Precompute distance matrix
        from scipy.spatial import distance
        dist_matrix = distance.squareform(distance.pdist(self.positions))
        
        for step in range(n_steps):
            coupling = np.zeros(self.n_molecules)
            
            for i in range(self.n_molecules):
                # Weight by distance (Gaussian kernel)
                weights = np.exp(-dist_matrix[i]**2 / (2 * spatial_range**2))
                phase_diffs = np.sin(self.phases - self.phases[i])
                coupling[i] = coupling_strength / np.sum(weights) * np.sum(weights * phase_diffs)
            
            self.phases += (natural_frequencies + coupling) * dt
            self.phases = np.mod(self.phases, 2 * np.pi)
            
            phases_history[step] = self.phases
        
        return phases_history


class PhaseTransitionDetector:
    """Rilevatore di transizioni di fase nei dati di coerenza"""
    
    def __init__(self, order_parameter_history):
        self.order_history = np.array(order_parameter_history)
    
    def compute_derivative(self):
        """Calcola la derivata del parametro d'ordine"""
        return np.gradient(self.order_history)
    
    def find_critical_points(self, threshold=0.1):
        """Trova i punti critici dove la derivata supera la soglia"""
        derivative = self.compute_derivative()
        critical_indices = np.where(np.abs(derivative) > threshold)[0]
        return critical_indices
    
    def compute_hysteresis(self, forward_K, backward_K, forward_order, backward_order):
        """Analizza l'isteresi nella transizione di fase"""
        plt.figure(figsize=(10, 6))
        plt.plot(forward_K, forward_order, 'b-', label='Forward', linewidth=2)
        plt.plot(backward_K, backward_order, 'r--', label='Backward', linewidth=2)
        plt.xlabel('Forza di accoppiamento (K)')
        plt.ylabel('Parametro d\'ordine')
        plt.title('Isteresi nella Transizione di Fase')
        plt.legend()
        plt.grid(True, alpha=0.3)
        plt.savefig('hysteresis_analysis.png', dpi=300, bbox_inches='tight')
        plt.show()


class NetworkAnalysis:
    """Analisi di rete per la coerenza delle molecole d'acqua"""
    
    def __init__(self, positions, phases, threshold_distance=1.0):
        self.positions = positions
        self.phases = phases
        self.threshold_distance = threshold_distance
        self.graph = self.build_network()
    
    def build_network(self):
        """Costruisce una rete basata sulla prossimità spaziale"""
        from scipy.spatial import distance
        dist_matrix = distance.squareform(distance.pdist(self.positions))
        
        # Create adjacency matrix
        adjacency = (dist_matrix < self.threshold_distance).astype(int)
        np.fill_diagonal(adjacency, 0)
        
        # Create networkx graph
        G = nx.from_numpy_array(adjacency)
        
        # Add phase information as node attributes
        for i, node in enumerate(G.nodes()):
            G.nodes[node]['phase'] = self.phases[i]
            G.nodes[node]['position'] = self.positions[i]
        
        return G
    
    def compute_phase_synchronization(self):
        """Calcola la sincronizzazione di fase nella rete"""
        phase_synchrony = {}
        
        for edge in self.graph.edges():
            i, j = edge
            phase_diff = np.abs(self.phases[i] - self.phases[j])
            phase_diff = min(phase_diff, 2*np.pi - phase_diff)
            phase_synchrony[edge] = np.cos(phase_diff)
        
        return phase_synchrony
    
    def detect_communities(self):
        """Rileva comunità nella rete (possibili domini di coerenza)"""
        communities = nx.community.greedy_modularity_communities(self.graph)
        return list(communities)
    
    def compute_network_metrics(self):
        """Calcola metriche topologiche della rete"""
        metrics = {
            'clustering_coefficient': nx.average_clustering(self.graph),
            'average_path_length': nx.average_shortest_path_length(self.graph) if nx.is_connected(self.graph) else None,
            'degree_centrality': np.mean(list(nx.degree_centrality(self.graph).values())),
            'betweenness_centrality': np.mean(list(nx.betweenness_centrality(self.graph).values())),
            'modularity': nx.community.modularity(self.graph, nx.community.greedy_modularity_communities(self.graph))
        }
        return metrics
    
    def visualize_network(self, save_path=None):
        """Visualizza la rete con nodi colorati per fase"""
        plt.figure(figsize=(12, 10))
        
        # Position nodes using their actual 3D positions (projected to 2D)
        pos = {node: (self.positions[node][0], self.positions[node][1]) 
               for node in self.graph.nodes()}
        
        # Color by phase
        node_colors = [plt.cm.hsv(self.phases[node] / (2*np.pi)) 
                      for node in self.graph.nodes()]
        
        nx.draw(self.graph, pos, node_color=node_colors, 
                node_size=50, with_labels=False, 
                edge_color='gray', alpha=0.5)
        
        plt.title('Rete di Molecole d\'Acqua (Colorate per Fase)')
        plt.xlabel('X (nm)')
        plt.ylabel('Y (nm)')
        
        # Add colorbar
        sm = plt.cm.ScalarMappable(cmap=plt.cm.hsv, 
                                  norm=plt.Normalize(vmin=0, vmax=2*np.pi))
        sm.set_array([])
        cbar = plt.colorbar(sm)
        cbar.set_label('Fase (rad)')
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()


class MachineLearningAnalysis:
    """Analisi con machine learning per rilevare pattern di coerenza"""
    
    def __init__(self, positions, phases, amplitudes):
        self.positions = positions
        self.phases = phases
        self.amplitudes = amplitudes
        
        # Create feature matrix
        self.features = np.column_stack([
            positions,
            np.cos(phases),
            np.sin(phases),
            amplitudes
        ])
        
        # Normalize features
        self.features = (self.features - self.features.mean(axis=0)) / self.features.std(axis=0)
    
    def spectral_clustering(self, n_clusters=5, gamma=1.0):
        """Clustering spettrale per rilevare domini di coerenza"""
        clustering = SpectralClustering(n_clusters=n_clusters, 
                                       gamma=gamma, 
                                       random_state=42)
        labels = clustering.fit_predict(self.features)
        return labels
    
    def hierarchical_clustering(self, n_clusters=5):
        """Clustering gerarchico"""
        clustering = AgglomerativeClustering(n_clusters=n_clusters)
        labels = clustering.fit_predict(self.features)
        return labels
    
    def pca_analysis(self, n_components=3):
        """Analisi PCA per riduzione dimensionalità"""
        pca = PCA(n_components=n_components)
        transformed = pca.fit_transform(self.features)
        
        print("Varianza spiegata:", pca.explained_variance_ratio_)
        print("Varianza cumulativa:", np.cumsum(pca.explained_variance_ratio_))
        
        return transformed, pca
    
    def tsne_analysis(self, n_components=2, perplexity=30):
        """Analisi t-SNE per visualizzazione non-lineare"""
        tsne = TSNE(n_components=n_components, perplexity=perplexity, random_state=42)
        transformed = tsne.fit_transform(self.features)
        return transformed
    
    def visualize_clustering(self, labels, method_name, save_path=None):
        """Visualizza i risultati del clustering"""
        fig = plt.figure(figsize=(14, 6))
        
        # 3D scatter with original positions
        ax1 = fig.add_subplot(121, projection='3d')
        scatter = ax1.scatter(self.positions[:, 0], 
                             self.positions[:, 1], 
                             self.positions[:, 2],
                             c=labels, cmap='tab10', s=30, alpha=0.7)
        ax1.set_xlabel('X (nm)')
        ax1.set_ylabel('Y (nm)')
        ax1.set_zlabel('Z (nm)')
        ax1.set_title(f'{method_name} - Spazio Reale')
        plt.colorbar(scatter, ax=ax1, shrink=0.5)
        
        # 2D PCA visualization
        ax2 = fig.add_subplot(122)
        transformed, pca = self.pca_analysis(2)
        scatter2 = ax2.scatter(transformed[:, 0], transformed[:, 1],
                              c=labels, cmap='tab10', s=30, alpha=0.7)
        ax2.set_xlabel('PC1')
        ax2.set_ylabel('PC2')
        ax2.set_title(f'{method_name} - Spazio PCA')
        plt.colorbar(scatter2, ax=ax2)
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()


class FieldSimulation:
    """Simulazione semplificata del campo elettromagnetico"""
    
    def __init__(self, grid_size=50, dx=0.1):
        self.grid_size = grid_size
        self.dx = dx
        self.Ex = np.zeros((grid_size, grid_size, grid_size))
        self.Ey = np.zeros((grid_size, grid_size, grid_size))
        self.Ez = np.zeros((grid_size, grid_size, grid_size))
    
    def add_dipole_source(self, position, moment, frequency, phase):
        """Aggiunge una sorgente dipolo alla griglia"""
        i, j, k = int(position[0]/self.dx), int(position[1]/self.dx), int(position[2]/self.dx)
        
        if 0 <= i < self.grid_size and 0 <= j < self.grid_size and 0 <= k < self.grid_size:
            self.Ex[i,j,k] += moment[0] * np.cos(phase)
            self.Ey[i,j,k] += moment[1] * np.cos(phase)
            self.Ez[i,j,k] += moment[2] * np.cos(phase)
    
    def compute_field_energy(self):
        """Calcola l'energia totale del campo"""
        energy = 0.5 * (np.sum(self.Ex**2) + np.sum(self.Ey**2) + np.sum(self.Ez**2))
        return energy * self.dx**3
    
    def visualize_field_slice(self, axis='z', index=None, save_path=None):
        """Visualizza una sezione del campo"""
        if index is None:
            index = self.grid_size // 2
        
        if axis == 'z':
            field = np.sqrt(self.Ex[:, :, index]**2 + self.Ey[:, :, index]**2)
        elif axis == 'y':
            field = np.sqrt(self.Ex[:, index, :]**2 + self.Ez[:, index, :]**2)
        else:
            field = np.sqrt(self.Ey[index, :, :]**2 + self.Ez[index, :, :]**2)
        
        plt.figure(figsize=(10, 8))
        plt.imshow(field, cmap='hot', origin='lower')
        plt.colorbar(label='Intensità del Campo E')
        plt.title(f'Campo Elettromagnetico - Sezione {axis}={index}')
        plt.xlabel('Indice griglia')
        plt.ylabel('Indice griglia')
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()


def run_comprehensive_analysis(n_molecules=1000, box_size=10.0):
    """Esegue un'analisi completa del sistema QCD"""
    
    print("=== Inizializzazione modello QCD ===")
    model = CoherenceModel(n_molecules, box_size, temperature=300)
    
    print("Analisi transizione di fase...")
    coupling_range = np.linspace(0, 5, 50)
    order_params = model.phase_transition_analysis(coupling_range)
    
    plt.figure(figsize=(10, 6))
    plt.plot(coupling_range, order_params, 'b-', linewidth=2)
    plt.xlabel('Forza di accoppiamento (K)')
    plt.ylabel('Parametro d\'ordine')
    plt.title('Transizione di Fase nel Modello di Kuramoto')
    plt.grid(True, alpha=0.3)
    plt.savefig('phase_transition.png', dpi=300, bbox_inches='tight')
    plt.show()
    
    print("Simulazione con accoppiamento spaziale...")
    phases_history = model.spatial_kuramoto_model(
        coupling_strength=2.0, 
        spatial_range=2.0, 
        dt=0.01, 
        n_steps=500
    )
    
    # Plot evolution of order parameter
    order_evolution = [model.compute_order_parameter(phases) for phases in phases_history]
    plt.figure(figsize=(10, 6))
    plt.plot(order_evolution, 'r-', linewidth=2)
    plt.xlabel('Step temporale')
    plt.ylabel('Parametro d\'ordine')
    plt.title('Evoluzione della Coerenza nel Tempo')
    plt.grid(True, alpha=0.3)
    plt.savefig('coherence_evolution.png', dpi=300, bbox_inches='tight')
    plt.show()
    
    print("Analisi di rete...")
    net_analysis = NetworkAnalysis(model.positions, model.phases, threshold_distance=1.5)
    metrics = net_analysis.compute_network_metrics()
    
    print("Metriche di rete:")
    for key, value in metrics.items():
        print(f"  {key}: {value}")
    
    net_analysis.visualize_network('network_visualization.png')
    
    print("Analisi machine learning...")
    ml_analysis = MachineLearningAnalysis(model.positions, model.phases, model.amplitudes)
    
    # Spectral clustering
    labels_spectral = ml_analysis.spectral_clustering(n_clusters=5)
    ml_analysis.visualize_clustering(labels_spectral, 'Spectral Clustering', 
                                    'spectral_clustering.png')
    
    # Hierarchical clustering
    labels_hierarchical = ml_analysis.hierarchical_clustering(n_clusters=5)
    ml_analysis.visualize_clustering(labels_hierarchical, 'Hierarchical Clustering',
                                    'hierarchical_clustering.png')
    
    # t-SNE visualization
    tsne_result = ml_analysis.tsne_analysis(n_components=2, perplexity=30)
    plt.figure(figsize=(10, 8))
    plt.scatter(tsne_result[:, 0], tsne_result[:, 1], 
               c=model.phases, cmap='hsv', s=30, alpha=0.7)
    plt.colorbar(label='Fase')
    plt.xlabel('t-SNE 1')
    plt.ylabel('t-SNE 2')
    plt.title('Visualizzazione t-SNE delle Molecole')
    plt.savefig('tsne_visualization.png', dpi=300, bbox_inches='tight')
    plt.show()
    
    print("Analisi completata!")


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) > 1:
        n_molecules = int(sys.argv[1])
    else:
        n_molecules = 500
    
    run_comprehensive_analysis(n_molecules=n_molecules)