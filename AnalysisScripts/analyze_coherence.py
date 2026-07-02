#!/usr/bin/env python3
"""
Script per l'analisi dei domini di coerenza QCD
Analizza i dati generati dal motore C++ e produce visualizzazioni
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy import spatial, signal, stats
from mpl_toolkits.mplot3d import Axes3D
import plotly.graph_objects as go
import plotly.express as px
from sklearn.cluster import DBSCAN
import pandas as pd


class QCDAnalyzer:
    """Analizzatore per dati di simulazione QCD"""
    
    def __init__(self, data_file):
        self.data_file = data_file
        self.positions = None
        self.phases = None
        self.amplitudes = None
        self.domain_ids = None
        self.load_data()
    
    def load_data(self):
        """Carica i dati dal file generato da C++"""
        data = []
        with open(self.data_file, 'r') as f:
            lines = f.readlines()
            # Skip header lines
            start_idx = 0
            for i, line in enumerate(lines):
                if 'positions' in line:
                    start_idx = i + 1
                    break
            
            for line in lines[start_idx:]:
                if line.strip():
                    parts = line.split()
                    if len(parts) >= 6:
                        data.append([float(x) for x in parts])
        
        data = np.array(data)
        self.positions = data[:, :3]
        self.phases = data[:, 3]
        self.amplitudes = data[:, 4]
        self.domain_ids = data[:, 5].astype(int)
        
        print(f"Caricati {len(self.positions)} molecole")
    
    def compute_order_parameter(self):
        """Calcola il parametro d'ordine globale"""
        complex_phases = np.exp(1j * self.phases) * self.amplitudes
        order_param = np.abs(np.mean(complex_phases))
        return order_param
    
    def compute_spatial_correlation(self, max_distance=5.0, n_bins=50):
        """Calcola la correlazione spaziale delle fasi"""
        distances = spatial.distance.pdist(self.positions)
        phase_diffs = []
        
        # Compute phase differences for all pairs
        for i in range(len(self.phases)):
            for j in range(i+1, len(self.phases)):
                phase_diff = np.abs(self.phases[i] - self.phases[j])
                phase_diff = min(phase_diff, 2*np.pi - phase_diff)
                phase_diffs.append(np.cos(phase_diff))
        
        phase_diffs = np.array(phase_diffs)
        
        # Bin by distance
        bins = np.linspace(0, max_distance, n_bins + 1)
        bin_centers = (bins[:-1] + bins[1:]) / 2
        correlation = np.zeros(n_bins)
        counts = np.zeros(n_bins)
        
        for i, d in enumerate(distances):
            if d < max_distance:
                bin_idx = int(d / max_distance * n_bins)
                if bin_idx < n_bins:
                    correlation[bin_idx] += phase_diffs[i]
                    counts[bin_idx] += 1
        
        # Normalize
        mask = counts > 0
        correlation[mask] /= counts[mask]
        
        return bin_centers, correlation
    
    def detect_coherence_domains(self, eps=0.5, min_samples=3):
        """Rileva i domini di coerenza usando DBSCAN"""
        # Create feature matrix: positions + phase differences
        features = np.column_stack([
            self.positions,
            np.cos(self.phases),
            np.sin(self.phases)
        ])
        
        # Normalize features
        features = (features - features.mean(axis=0)) / features.std(axis=0)
        
        clustering = DBSCAN(eps=eps, min_samples=min_samples).fit(features)
        labels = clustering.labels_
        
        return labels
    
    def compute_phase_entropy(self, n_bins=20):
        """Calcola l'entropia della distribuzione delle fasi"""
        hist, _ = np.histogram(self.phases, bins=n_bins, range=(0, 2*np.pi))
        hist = hist / hist.sum()  # Normalize
        entropy = -np.sum(hist * np.log(hist + 1e-10))
        return entropy
    
    def compute_power_spectrum(self):
        """Calcola lo spettro di potenza delle fasi"""
        signal = np.exp(1j * self.phases)
        fft_result = np.fft.fft(signal)
        power_spectrum = np.abs(fft_result)**2
        return power_spectrum[:len(power_spectrum)//2]
    
    def plot_molecules_3d(self, save_path=None):
        """Visualizza le molecole in 3D colorate per fase"""
        fig = plt.figure(figsize=(12, 10))
        ax = fig.add_subplot(111, projection='3d')
        
        # Color by phase
        colors = plt.cm.hsv(self.phases / (2*np.pi))
        scatter = ax.scatter(self.positions[:, 0], 
                           self.positions[:, 1], 
                           self.positions[:, 2],
                           c=colors, s=20, alpha=0.6)
        
        ax.set_xlabel('X (nm)')
        ax.set_ylabel('Y (nm)')
        ax.set_zlabel('Z (nm)')
        ax.set_title('Molecole d\'acqua - Colorate per Fase')
        
        # Add colorbar
        cbar = plt.colorbar(scatter, ax=ax, shrink=0.5)
        cbar.set_label('Fase (rad)')
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    def plot_phase_distribution(self, save_path=None):
        """Visualizza la distribuzione delle fasi"""
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
        
        # Histogram
        ax1.hist(self.phases, bins=50, range=(0, 2*np.pi), 
                density=True, alpha=0.7, color='skyblue', edgecolor='black')
        ax1.set_xlabel('Fase (rad)')
        ax1.set_ylabel('Densità')
        ax1.set_title('Distribuzione delle Fasi')
        ax1.grid(True, alpha=0.3)
        
        # Polar plot
        ax2 = plt.subplot(122, projection='polar')
        ax2.hist(self.phases, bins=50, range=(0, 2*np.pi), 
                density=True, alpha=0.7, color='coral', edgecolor='black')
        ax2.set_title('Distribuzione Polare delle Fasi')
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    def plot_spatial_correlation(self, save_path=None):
        """Visualizza la correlazione spaziale delle fasi"""
        distances, correlation = self.compute_spatial_correlation()
        
        fig, ax = plt.subplots(figsize=(10, 6))
        ax.plot(distances, correlation, 'b-', linewidth=2, marker='o', markersize=4)
        ax.set_xlabel('Distanza (nm)')
        ax.set_ylabel('Correlazione di Fase')
        ax.set_title('Correlazione Spaziale delle Fasi')
        ax.grid(True, alpha=0.3)
        
        # Add reference line
        ax.axhline(y=0, color='r', linestyle='--', alpha=0.5, label='Nessuna correlazione')
        ax.legend()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    def plot_power_spectrum(self, save_path=None):
        """Visualizza lo spettro di potenza"""
        power_spectrum = self.compute_power_spectrum()
        frequencies = np.arange(len(power_spectrum))
        
        fig, ax = plt.subplots(figsize=(10, 6))
        ax.semilogy(frequencies, power_spectrum, 'b-', linewidth=2)
        ax.set_xlabel('Frequenza (a.u.)')
        ax.set_ylabel('Potenza (log scale)')
        ax.set_title('Spettro di Potenza delle Fasi')
        ax.grid(True, alpha=0.3)
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    def plot_coherence_domains(self, save_path=None):
        """Visualizza i domini di coerenza rilevati"""
        labels = self.detect_coherence_domains()
        
        fig = plt.figure(figsize=(12, 10))
        ax = fig.add_subplot(111, projection='3d')
        
        # Color by domain label
        unique_labels = np.unique(labels)
        colors = plt.cm.tab20(np.linspace(0, 1, len(unique_labels)))
        
        for i, label in enumerate(unique_labels):
            if label == -1:  # Noise
                mask = labels == label
                ax.scatter(self.positions[mask, 0], 
                          self.positions[mask, 1], 
                          self.positions[mask, 2],
                          c='gray', s=10, alpha=0.3, label='Noise')
            else:
                mask = labels == label
                ax.scatter(self.positions[mask, 0], 
                          self.positions[mask, 1], 
                          self.positions[mask, 2],
                          c=[colors[i]], s=30, alpha=0.7, label=f'Dominio {label}')
        
        ax.set_xlabel('X (nm)')
        ax.set_ylabel('Y (nm)')
        ax.set_zlabel('Z (nm)')
        ax.set_title('Domini di Coerenza Rilevati')
        ax.legend()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    def plot_interactive_3d(self, save_path=None):
        """Crea visualizzazione interattiva 3D con Plotly"""
        fig = go.Figure(data=[go.Scatter3d(
            x=self.positions[:, 0],
            y=self.positions[:, 1],
            z=self.positions[:, 2],
            mode='markers',
            marker=dict(
                size=5,
                color=self.phases,
                colorscale='HSV',
                opacity=0.8,
                colorbar=dict(title='Fase (rad)')
            ),
            text=[f'Fase: {p:.2f}<br>Ampiezza: {a:.2f}' 
                  for p, a in zip(self.phases, self.amplitudes)],
            hovertemplate='%{text}<extra></extra>'
        )])
        
        fig.update_layout(
            title='Visualizzazione Interattiva 3D - Molecole d\'Acqua',
            scene=dict(
                xaxis_title='X (nm)',
                yaxis_title='Y (nm)',
                zaxis_title='Z (nm)'
            ),
            width=1000,
            height=800
        )
        
        if save_path:
            fig.write_html(save_path)
        fig.show()
    
    def generate_report(self, output_file='qcd_analysis_report.txt'):
        """Genera un report riepilogativo dell'analisi"""
        with open(output_file, 'w') as f:
            f.write("=== Report Analisi QCD ===\n\n")
            f.write(f"File dati: {self.data_file}\n")
            f.write(f"Numero di molecole: {len(self.positions)}\n\n")
            
            f.write("=== Statistiche ===\n")
            f.write(f"Parametro d'ordine globale: {self.compute_order_parameter():.4f}\n")
            f.write(f"Entropia delle fasi: {self.compute_phase_entropy():.4f}\n")
            f.write(f"Ampiezza media: {np.mean(self.amplitudes):.4f}\n")
            f.write(f"Deviazione standard fasi: {np.std(self.phases):.4f}\n\n")
            
            f.write("=== Dominio Analysis ===\n")
            unique_domains = np.unique(self.domain_ids)
            f.write(f"Numero di domini: {len(unique_domains)}\n")
            
            for domain_id in unique_domains:
                mask = self.domain_ids == domain_id
                n_molecules = np.sum(mask)
                if n_molecules > 0:
                    domain_phases = self.phases[mask]
                    complex_phases = np.exp(1j * domain_phases)
                    domain_order = np.abs(np.mean(complex_phases))
                    f.write(f"Dominio {domain_id}: {n_molecules} molecole, "
                           f"coerenza: {domain_order:.4f}\n")
        
        print(f"Report salvato in {output_file}")


def analyze_trajectory_series(data_files, output_prefix='analysis'):
    """Analizza una serie di file trajectory temporali"""
    results = {
        'time': [],
        'order_parameter': [],
        'entropy': [],
        'n_domains': []
    }
    
    for i, data_file in enumerate(data_files):
        analyzer = QCDAnalyzer(data_file)
        results['time'].append(i)
        results['order_parameter'].append(analyzer.compute_order_parameter())
        results['entropy'].append(analyzer.compute_phase_entropy())
        results['n_domains'].append(len(np.unique(analyzer.domain_ids)))
    
    # Plot time evolution
    fig, axes = plt.subplots(3, 1, figsize=(12, 10))
    
    axes[0].plot(results['time'], results['order_parameter'], 'b-', linewidth=2)
    axes[0].set_ylabel('Parametro d\'ordine')
    axes[0].set_title('Evoluzione Temporale della Coerenza')
    axes[0].grid(True, alpha=0.3)
    
    axes[1].plot(results['time'], results['entropy'], 'r-', linewidth=2)
    axes[1].set_ylabel('Entropia')
    axes[1].grid(True, alpha=0.3)
    
    axes[2].plot(results['time'], results['n_domains'], 'g-', linewidth=2)
    axes[2].set_ylabel('Numero di domini')
    axes[2].set_xlabel('Tempo (step)')
    axes[2].grid(True, alpha=0.3)
    
    plt.tight_layout()
    plt.savefig(f'{output_prefix}_time_evolution.png', dpi=300, bbox_inches='tight')
    plt.show()
    
    return results


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) < 2:
        print("Uso: python analyze_coherence.py <file_dati> [output_prefix]")
        sys.exit(1)
    
    data_file = sys.argv[1]
    output_prefix = sys.argv[2] if len(sys.argv) > 2 else 'qcd_analysis'
    
    # Create analyzer
    analyzer = QCDAnalyzer(data_file)
    
    # Perform analysis
    print("Calcolo parametro d'ordine...")
    order_param = analyzer.compute_order_parameter()
    print(f"Parametro d'ordine: {order_param:.4f}")
    
    print("Calcolo correlazione spaziale...")
    analyzer.plot_spatial_correlation(f'{output_prefix}_spatial_corr.png')
    
    print("Visualizzazione molecole 3D...")
    analyzer.plot_molecules_3d(f'{output_prefix}_molecules_3d.png')
    
    print("Distribuzione delle fasi...")
    analyzer.plot_phase_distribution(f'{output_prefix}_phase_dist.png')
    
    print("Spettro di potenza...")
    analyzer.plot_power_spectrum(f'{output_prefix}_power_spectrum.png')
    
    print("Analisi domini di coerenza...")
    analyzer.plot_coherence_domains(f'{output_prefix}_domains.png')
    
    print("Generazione report...")
    analyzer.generate_report(f'{output_prefix}_report.txt')
    
    print("Visualizzazione interattiva...")
    analyzer.plot_interactive_3d(f'{output_prefix}_interactive.html')
    
    print(f"Analisi completata! Risultati salvati con prefisso {output_prefix}")