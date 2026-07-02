#!/usr/bin/env python3
"""
Script per l'analisi di trajectory MD da GROMACS/LAMMPS
Integra con i file di output standard (.xtc, .trr, .dcd)
"""

import numpy as np
import matplotlib.pyplot as plt
from MDAnalysis import Universe
from MDAnalysis.analysis import rms, contacts, distances
import networkx as nx
from scipy import spatial, signal
from sklearn.cluster import DBSCAN
import pandas as pd
from typing import List, Tuple
import warnings
warnings.filterwarnings('ignore')


class MDTrajectoryAnalyzer:
    """Analizzatore per trajectory di dinamica molecolare"""
    
    def __init__(self, topology_file, trajectory_file):
        """
        Inizializza l'analizzatore con file topology e trajectory
        
        Args:
            topology_file: File .gro, .pdb, o simili
            trajectory_file: File .xtc, .trr, .dcd, o simili
        """
        print(f"Caricamento trajectory: {trajectory_file}")
        self.u = Universe(topology_file, trajectory_file)
        self.n_atoms = len(self.u.atoms)
        self.n_frames = len(self.u.trajectory)
        
        print(f"Sistema caricato: {self.n_atoms} atomi, {self.n_frames} frame")
        
        # Select water molecules (assuming oxygen is named OW or O)
        try:
            self.water_oxygens = self.u.select_atoms('name OW')
        except:
            try:
                self.water_oxygens = self.u.select_atoms('name O and resname WAT')
            except:
                self.water_oxygens = self.u.select_atoms('name O')
        
        self.n_water = len(self.water_oxygens)
        print(f"Molecole d'acqua trovate: {self.n_water}")
    
    def compute_rmsd(self, reference_frame=0):
        """Calcola il RMSD rispetto a un frame di riferimento"""
        print("Calcolo RMSD...")
        self.u.trajectory[reference_frame]
        reference = self.water_oxygens.positions
        
        rmsd_values = []
        for ts in self.u.trajectory:
            rmsd = np.sqrt(np.mean(np.sum((self.water_oxygens.positions - reference)**2, axis=1)))
            rmsd_values.append(rmsd)
        
        return np.array(rmsd_values)
    
    def compute_hydrogen_bond_network(self, frame_idx, cutoff_distance=3.5, cutoff_angle=30):
        """
        Calcola la rete di legami idrogeno per un frame specifico
        
        Args:
            frame_idx: Indice del frame da analizzare
            cutoff_distance: Distanza massima O-O (Å)
            cutoff_angle: Angolo massimo O-H-O (gradi)
        """
        self.u.trajectory[frame_idx]
        
        # Get oxygen and hydrogen positions
        oxygens = self.water_oxygens.positions
        try:
            hydrogens = self.u.select_atoms('name HW').positions
        except:
            try:
                hydrogens = self.u.select_atoms('name H and resname WAT').positions
            except:
                hydrogens = self.u.select_atoms('name H').positions
        
        # Compute O-O distances
        dist_matrix = spatial.distance_matrix(oxygens, oxygens)
        
        # Find potential hydrogen bonds
        hbonds = []
        for i in range(len(oxygens)):
            for j in range(i+1, len(oxygens)):
                if dist_matrix[i, j] < cutoff_distance:
                    # Check angle (simplified)
                    hbonds.append((i, j, dist_matrix[i, j]))
        
        return hbonds
    
    def compute_coherence_from_trajectory(self, frame_indices=None):
        """
        Calcola la coerenza basata sulla correlazione orientazionale delle molecole d'acqua
        
        Args:
            frame_indices: Indici dei frame da analizzare (default: tutti)
        """
        if frame_indices is None:
            frame_indices = range(min(100, self.n_frames))
        
        coherence_values = []
        
        for frame_idx in frame_indices:
            self.u.trajectory[frame_idx]
            
            # Compute dipole moments (simplified as O-H vector)
            try:
                oxygens = self.water_oxygens.positions
                hydrogens = self.u.select_atoms('name HW').positions
                
                # Assuming 2 hydrogens per oxygen, compute approximate dipole
                dipoles = []
                for i in range(len(oxygens)):
                    if 2*i+1 < len(hydrogens):
                        h1 = hydrogens[2*i]
                        h2 = hydrogens[2*i+1]
                        # Dipole points from oxygen towards hydrogens
                        dipole = (h1 + h2) / 2 - oxygens[i]
                        dipoles.append(dipole)
                
                dipoles = np.array(dipoles)
                
                # Compute coherence as alignment of dipoles
                if len(dipoles) > 0:
                    # Normalize dipoles
                    dipole_norms = np.linalg.norm(dipoles, axis=1)
                    dipoles_normalized = dipoles / dipole_norms[:, np.newaxis]
                    
                    # Compute average dipole
                    avg_dipole = np.mean(dipoles_normalized, axis=0)
                    coherence = np.linalg.norm(avg_dipole)
                    coherence_values.append(coherence)
            
            except Exception as e:
                print(f"Errore nel frame {frame_idx}: {e}")
                coherence_values.append(0.0)
        
        return np.array(coherence_values)
    
    def compute_spatial_correlation_function(self, frame_idx, max_distance=10.0, n_bins=50):
        """
        Calcola la funzione di correlazione spaziale
        """
        self.u.trajectory[frame_idx]
        positions = self.water_oxygens.positions
        
        distances = spatial.distance.pdist(positions)
        
        # Compute correlation (simplified as density correlation)
        bins = np.linspace(0, max_distance, n_bins + 1)
        histogram, _ = np.histogram(distances, bins=bins)
        
        # Normalize by volume of spherical shells
        bin_centers = (bins[:-1] + bins[1:]) / 2
        volumes = (4/3) * np.pi * (bins[1:]**3 - bins[:-1]**3)
        correlation = histogram / volumes
        
        return bin_centers, correlation
    
    def analyze_water_dynamics(self):
        """Analisi completa della dinamica dell'acqua"""
        results = {}
        
        # RMSD analysis
        rmsd = self.compute_rmsd()
        results['rmsd'] = rmsd
        
        # Coherence analysis
        coherence = self.compute_coherence_from_trajectory()
        results['coherence'] = coherence
        
        # Spatial correlation for first and last frame
        r_first, g_first = self.compute_spatial_correlation_function(0)
        r_last, g_last = self.compute_spatial_correlation_function(self.n_frames - 1)
        results['spatial_corr_first'] = (r_first, g_first)
        results['spatial_corr_last'] = (r_last, g_last)
        
        return results
    
    def plot_rmsd(self, rmsd_values, save_path=None):
        """Visualizza RMSD nel tempo"""
        plt.figure(figsize=(10, 6))
        plt.plot(rmsd_values, 'b-', linewidth=2)
        plt.xlabel('Frame')
        plt.ylabel('RMSD (Å)')
        plt.title('Root Mean Square Deviation')
        plt.grid(True, alpha=0.3)
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    def plot_coherence_evolution(self, coherence_values, save_path=None):
        """Visualizza l'evoluzione della coerenza"""
        plt.figure(figsize=(10, 6))
        plt.plot(coherence_values, 'r-', linewidth=2, marker='o', markersize=4)
        plt.xlabel('Frame')
        plt.ylabel('Coerenza Orientazionale')
        plt.title('Evoluzione della Coerenza dell\'Acqua')
        plt.grid(True, alpha=0.3)
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    def plot_spatial_correlation(self, r_first, g_first, r_last, g_last, save_path=None):
        """Visualizza la funzione di correlazione spaziale"""
        plt.figure(figsize=(10, 6))
        plt.plot(r_first, g_first, 'b-', label='Frame iniziale', linewidth=2)
        plt.plot(r_last, g_last, 'r--', label='Frame finale', linewidth=2)
        plt.xlabel('Distanza r (Å)')
        plt.ylabel('g(r)')
        plt.title('Funzione di Correlazione Spaziale')
        plt.legend()
        plt.grid(True, alpha=0.3)
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    def export_frame_for_cpp(self, frame_idx, output_file):
        """
        Esporta un frame in formato compatibile con il motore C++
        """
        self.u.trajectory[frame_idx]
        positions = self.water_oxygens.positions
        
        # Generate random phases (would need to be computed from actual dipole orientations)
        phases = np.random.rand(len(positions)) * 2 * np.pi
        amplitudes = np.ones(len(positions))
        domain_ids = np.zeros(len(positions), dtype=int)
        
        with open(output_file, 'w') as f:
            f.write(f"# Frame {frame_idx} exported from MD trajectory\n")
            f.write(f"# {len(positions)} water molecules\n")
            f.write("positions phases amplitudes domain_ids\n")
            
            for i in range(len(positions)):
                f.write(f"{positions[i][0]:.3f} {positions[i][1]:.3f} {positions[i][2]:.3f} "
                       f"{phases[i]:.3f} {amplitudes[i]:.3f} {domain_ids[i]}\n")
        
        print(f"Frame {frame_idx} esportato in {output_file}")


class WaterClusterAnalysis:
    """Analisi dei cluster di acqua nella trajectory"""
    
    def __init__(self, trajectory_analyzer):
        self.analyzer = trajectory_analyzer
    
    def find_clusters(self, frame_idx, cutoff_distance=3.5):
        """Trova cluster di molecole d'acqua basati sulla distanza"""
        self.analyzer.u.trajectory[frame_idx]
        positions = self.analyzer.water_oxygens.positions
        
        # Use DBSCAN for clustering
        clustering = DBSCAN(eps=cutoff_distance, min_samples=3).fit(positions)
        labels = clustering.labels_
        
        # Analyze clusters
        unique_labels = set(labels)
        clusters = []
        
        for label in unique_labels:
            if label != -1:  # Ignore noise
                cluster_indices = np.where(labels == label)[0]
                clusters.append(cluster_indices)
        
        return clusters
    
    def compute_cluster_coherence(self, frame_idx, clusters):
        """Calcola la coerenza di ogni cluster"""
        self.analyzer.u.trajectory[frame_idx]
        
        cluster_coherences = []
        
        for cluster in clusters:
            # Get positions of cluster molecules
            positions = self.analyzer.water_oxygens.positions[cluster]
            
            # Simplified coherence based on spatial distribution
            center_of_mass = np.mean(positions, axis=0)
            distances_from_center = np.linalg.norm(positions - center_of_mass, axis=1)
            
            # Coherence as inverse of spread
            coherence = 1.0 / (1.0 + np.std(distances_from_center))
            cluster_coherences.append(coherence)
        
        return cluster_coherences
    
    def plot_cluster_distribution(self, frame_idx, save_path=None):
        """Visualizza la distribuzione dei cluster"""
        clusters = self.find_clusters(frame_idx)
        cluster_sizes = [len(c) for c in clusters]
        
        plt.figure(figsize=(10, 6))
        plt.hist(cluster_sizes, bins=20, edgecolor='black', alpha=0.7)
        plt.xlabel('Dimensione del cluster')
        plt.ylabel('Frequenza')
        plt.title(f'Distribuzione delle Dimensioni dei Cluster (Frame {frame_idx})')
        plt.grid(True, alpha=0.3)
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()


class PhaseTransitionDetector:
    """Rilevatore di transizioni di fase nella trajectory"""
    
    def __init__(self, coherence_values):
        self.coherence = np.array(coherence_values)
    
    def find_regime_changes(self, window_size=20, threshold=0.1):
        """Trova cambiamenti di regime nella coerenza"""
        n_points = len(self.coherence)
        
        # Compute moving average and standard deviation
        moving_avg = np.convolve(self.coherence, np.ones(window_size)/window_size, mode='valid')
        moving_std = []
        
        for i in range(len(moving_avg)):
            window = self.coherence[i:i+window_size]
            moving_std.append(np.std(window))
        
        moving_std = np.array(moving_std)
        
        # Find points where change exceeds threshold
        changes = np.abs(np.diff(moving_avg))
        change_points = np.where(changes > threshold)[0]
        
        return change_points, moving_avg, moving_std
    
    def plot_regime_analysis(self, save_path=None):
        """Visualizza l'analisi dei regimi"""
        change_points, moving_avg, moving_std = self.find_regime_changes()
        
        plt.figure(figsize=(12, 6))
        
        # Plot original coherence
        plt.plot(self.coherence, 'b-', alpha=0.3, label='Coerenza originale', linewidth=1)
        
        # Plot moving average
        plt.plot(moving_avg, 'r-', linewidth=2, label='Media mobile')
        
        # Mark change points
        for cp in change_points:
            plt.axvline(x=cp, color='g', linestyle='--', alpha=0.5)
        
        plt.xlabel('Frame')
        plt.ylabel('Coerenza')
        plt.title('Analisi dei Regimi di Coerenza')
        plt.legend()
        plt.grid(True, alpha=0.3)
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()


def create_lammps_input_script(n_atoms, box_size, temperature, output_file='lammps_input.in'):
    """Crea uno script di input per LAMMPS"""
    
    script = f"""# LAMMPS input script for QCD water simulation

units           real
dimension       3
boundary        p p p

atom_style      full

# Read data file
read_data       water.data

# Force field parameters
pair_style      lj/cut 10.0
bond_style      harmonic
angle_style     harmonic
kspace_style     pppm 1.0e-4

# Simulation parameters
velocity        all create {temperature} 12345 mom yes rot yes

fix             1 all nvt temp {temperature} {temperature} 100.0

# Output
thermo          100
thermo_style    custom step temp pe ke etotal press vol

dump            1 all custom 100 water.lammpstrj id type x y z

# Run simulation
run             10000

# Write final configuration
write_data      water_final.data
"""
    
    with open(output_file, 'w') as f:
        f.write(script)
    
    print(f"Script LAMMPS scritto in {output_file}")


def create_gromacs_mdp_file(temperature=300, time_step=0.002, n_steps=10000, 
                           output_file='gromacs.mdp'):
    """Crea un file .mdp per GROMACS"""
    
    mdp_content = f"""; GROMACS mdp file for QCD water simulation

title                   = QCD Water Simulation

; Run parameters
integrator              = md
dt                      = {time_step}    ; 2 fs
nsteps                  = {n_steps}
; Output control
nstxout                 = 1000
nstvout                 = 1000
nstenergy               = 1000
nstlog                  = 1000

; Bond parameters
continuation            = no
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4

; Neighborsearching
cutoff-scheme           = Verlet
ns_type                 = grid
nstlist                 = 10
rlist                   = 1.0
coulombtype             = PME
rcoulomb                = 1.0
rvdw                    = 1.0
pbc                     = xyz

; Temperature coupling
tcoupl                  = V-rescale
tc-grps                 = Water
tau_t                   = 0.1
ref_t                   = {temperature}

; Pressure coupling
pcoupl                  = Parrinello-Rahman
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = 1.0
compressibility         = 4.5e-5

; Periodic boundary conditions
periodic_molecules      = no

; Dispersion correction
DispCorr                = EnerPres

; Velocity generation
gen_vel                 = yes
gen_temp                = {temperature}
gen_seed                = -1
"""
    
    with open(output_file, 'w') as f:
        f.write(mdp_content)
    
    print(f"File GROMACS .mdp scritto in {output_file}")


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) < 3:
        print("Uso: python md_trajectory_analysis.py <topology_file> <trajectory_file>")
        print("Esempio: python md_trajectory_analysis.py water.gro water.xtc")
        sys.exit(1)
    
    topology_file = sys.argv[1]
    trajectory_file = sys.argv[2]
    
    # Create analyzer
    analyzer = MDTrajectoryAnalyzer(topology_file, trajectory_file)
    
    # Run analysis
    print("Avvio analisi completa...")
    results = analyzer.analyze_water_dynamics()
    
    # Plot results
    analyzer.plot_rmsd(results['rmsd'], 'rmsd_analysis.png')
    analyzer.plot_coherence_evolution(results['coherence'], 'coherence_evolution.png')
    
    r_first, g_first = results['spatial_corr_first']
    r_last, g_last = results['spatial_corr_last']
    analyzer.plot_spatial_correlation(r_first, g_first, r_last, g_last, 
                                     'spatial_correlation.png')
    
    # Cluster analysis
    cluster_analyzer = WaterClusterAnalysis(analyzer)
    cluster_analyzer.plot_cluster_distribution(0, 'cluster_distribution_frame0.png')
    cluster_analyzer.plot_cluster_distribution(analyzer.n_frames - 1, 
                                            'cluster_distribution_final.png')
    
    # Phase transition detection
    pt_detector = PhaseTransitionDetector(results['coherence'])
    pt_detector.plot_regime_analysis('regime_analysis.png')
    
    # Export a frame for C++ analysis
    analyzer.export_frame_for_cpp(0, 'frame0_for_cpp.txt')
    
    print("Analisi completata!")