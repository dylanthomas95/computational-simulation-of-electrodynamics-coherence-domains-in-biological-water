#include "MolecularDynamics.h"
#include <cmath>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <random>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace QCD {

MolecularDynamicsEngine::MolecularDynamicsEngine(double box_size_arg, 
                                                   double temp_arg, 
                                                   double dt_arg)
    : box_size(box_size_arg), temperature(temp_arg), dt(dt_arg), step_count(0) {
}

void MolecularDynamicsEngine::initializeWaterMolecules(int num_molecules) {
    molecules.clear();
    molecules.reserve(num_molecules);
    
    // Random number generator
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> pos_dist(0, box_size);
    std::normal_distribution<> vel_dist(0, std::sqrt(Constants::KB * temperature / Constants::WATER_MASS));
    std::uniform_real_distribution<> phase_dist(0, 2 * M_PI);
    
    for (int i = 0; i < num_molecules; ++i) {
        WaterMolecule mol;
        mol.position = Eigen::Vector3d(pos_dist(gen), pos_dist(gen), pos_dist(gen));
        mol.velocity = Eigen::Vector3d(vel_dist(gen), vel_dist(gen), vel_dist(gen));
        
        // Initialize dipole moment (z-direction for simplicity)
        mol.dipole_moment = Eigen::Vector3d(0, 0, Constants::WATER_Dipole);
        
        // Random initial phase
        mol.phase = phase_dist(gen);
        mol.amplitude = 1.0;
        mol.coherence_domain_id = -1; // Not assigned to any domain
        
        molecules.push_back(mol);
    }
}

void MolecularDynamicsEngine::initializeCoherenceDomains(double domain_radius) {
    domains.clear();
    
    // Simple initialization: create domains based on density
    double domain_volume = (4.0/3.0) * M_PI * std::pow(domain_radius, 3);
    int molecules_per_domain = static_cast<int>(domain_volume * molecules.size() / std::pow(box_size, 3));
    
    int domain_id = 0;
    for (size_t i = 0; i < molecules.size(); i += molecules_per_domain) {
        CoherenceDomain domain;
        domain.id = domain_id++;
        domain.radius = domain_radius;
        domain.coherence_strength = 0.0;
        domain.frequency = Constants::OMEGA_COHERENCE;
        
        // Calculate center of domain
        Eigen::Vector3d center = Eigen::Vector3d::Zero();
        int count = 0;
        for (size_t j = i; j < std::min(i + molecules_per_domain, molecules.size()); ++j) {
            center += molecules[j].position;
            molecules[j].coherence_domain_id = domain.id;
            domain.molecule_indices.push_back(j);
            count++;
        }
        if (count > 0) {
            center /= count;
            domain.center = center;
        }
        
        // Initialize electric field
        domain.electric_field = Eigen::Vector3d::Zero();
        
        domains.push_back(domain);
    }
}

void MolecularDynamicsEngine::initializeElectromagneticField(int grid_size) {
    boost::array<int, 3> shape = {{grid_size, grid_size, grid_size}};
    
    E_field.resize(shape);
    B_field.resize(shape);
    
    // Initialize with small random fields
    std::random_device rd;
    std::mt19937 gen(rd());
    std::normal_distribution<> field_dist(0, 1e-10);
    
    for (int i = 0; i < grid_size; ++i) {
        for (int j = 0; j < grid_size; ++j) {
            for (int k = 0; k < grid_size; ++k) {
                E_field[i][j][k] = std::complex<double>(field_dist(gen), field_dist(gen));
                B_field[i][j][k] = std::complex<double>(field_dist(gen), field_dist(gen));
            }
        }
    }
}

void MolecularDynamicsEngine::computeForces() {
    // Reset forces would be stored in molecule structure
    // For simplicity, we'll compute forces on the fly
    
    #pragma omp parallel for
    for (size_t i = 0; i < molecules.size(); ++i) {
        Eigen::Vector3d force = Eigen::Vector3d::Zero();
        
        // Lennard-Jones + Electrostatic interactions with neighbors
        for (size_t j = i + 1; j < molecules.size(); ++j) {
            Eigen::Vector3d dr = molecules[j].position - molecules[i].position;
            
            // Apply periodic boundary conditions
            dr.x() -= box_size * std::round(dr.x() / box_size);
            dr.y() -= box_size * std::round(dr.y() / box_size);
            dr.z() -= box_size * std::round(dr.z() / box_size);
            
            double r = dr.norm();
            if (r < 1.0 && r > 0.1) { // Cutoff radius
                // Lennard-Jones force
                double sigma = 0.315; // nm (water)
                double epsilon = 0.650; // kJ/mol
                double r6 = std::pow(sigma / r, 6);
                double r12 = r6 * r6;
                double lj_force = 24 * epsilon * (2 * r12 - r6) / r;
                
                force += lj_force * dr / r;
                
                // Dipole-dipole interaction
                Eigen::Vector3d dd_force = WaterForceField::computeDipoleDipole(
                    molecules[i], molecules[j]);
                force += dd_force;
            }
        }
        
        // Coherence force from assigned domain
        if (molecules[i].coherence_domain_id >= 0) {
            const auto& domain = domains[molecules[i].coherence_domain_id];
            force += WaterForceField::computeCoherenceForce(molecules[i], domain);
        }
        
        // Store force (would need to add force member to WaterMolecule)
        // For now, we'll use it directly in velocity update
    }
}

void MolecularDynamicsEngine::updatePositions() {
    for (auto& mol : molecules) {
        // Velocity Verlet integration
        mol.position += mol.velocity * dt; // force/mass term would be added here
        
        // Apply periodic boundary conditions
        mol.position.x() -= box_size * std::floor(mol.position.x() / box_size);
        mol.position.y() -= box_size * std::floor(mol.position.y() / box_size);
        mol.position.z() -= box_size * std::floor(mol.position.z() / box_size);
    }
}

void MolecularDynamicsEngine::updatePhases() {
    for (auto& mol : molecules) {
        // Update phase based on coherence frequency
        mol.phase += Constants::OMEGA_COHERENCE * dt;
        mol.phase = std::fmod(mol.phase, 2 * M_PI);
        
        // Amplitude modulation based on domain coherence
        if (mol.coherence_domain_id >= 0) {
            const auto& domain = domains[mol.coherence_domain_id];
            mol.amplitude = 0.5 + 0.5 * domain.coherence_strength;
        }
    }
}

void MolecularDynamicsEngine::updateElectromagneticField() {
    // Update field based on dipole oscillations
    for (auto& domain : domains) {
        Eigen::Vector3d total_dipole = Eigen::Vector3d::Zero();
        
        for (int idx : domain.molecule_indices) {
            const auto& mol = molecules[idx];
            total_dipole += mol.dipole_moment * std::cos(mol.phase) * mol.amplitude;
        }
        
        // Self-sustained field proportional to total dipole
        domain.electric_field = total_dipole / (4 * M_PI * Constants::EPSILON0 * std::pow(domain.radius, 3));
    }
}

double MolecularDynamicsEngine::computeOrderParameter() {
    return PhaseAnalyzer::computeGlobalOrderParameter(molecules);
}

std::vector<double> MolecularDynamicsEngine::computePhaseCorrelation() {
    Eigen::MatrixXd corr_matrix = PhaseAnalyzer::computePhaseCorrelationMatrix(molecules);
    
    // Extract upper triangle (excluding diagonal)
    std::vector<double> correlations;
    for (int i = 0; i < corr_matrix.rows(); ++i) {
        for (int j = i + 1; j < corr_matrix.cols(); ++j) {
            correlations.push_back(corr_matrix(i, j));
        }
    }
    
    return correlations;
}

void MolecularDynamicsEngine::updateCoherenceDomains() {
    for (auto& domain : domains) {
        // Compute coherence strength as phase alignment
        std::vector<std::complex<double>> complex_phases;
        for (int idx : domain.molecule_indices) {
            const auto& mol = molecules[idx];
            complex_phases.push_back(std::exp(std::complex<double>(0, mol.phase)));
        }
        
        // Order parameter for this domain
        std::complex<double> order = std::accumulate(
            complex_phases.begin(), complex_phases.end(), std::complex<double>(0));
        order /= complex_phases.size();
        
        domain.coherence_strength = std::abs(order);
    }
}

void MolecularDynamicsEngine::stepFDTD(double dt_fdtd) {
    // Simplified FDTD update
    // In a full implementation, this would use proper Maxwell's equations
    (void)dt_fdtd; // Suppress unused parameter warning
    
    // Update E field based on B field curl
    // Update B field based on E field curl
    // Add source terms from oscillating dipoles
    
    // Placeholder for actual FDTD implementation
}

Eigen::Vector3d MolecularDynamicsEngine::computeDipoleField(const Eigen::Vector3d& position) {
    Eigen::Vector3d field = Eigen::Vector3d::Zero();
    
    // Sum contributions from all molecules
    for (const auto& mol : molecules) {
        Eigen::Vector3d r = position - mol.position;
        double r_mag = r.norm();
        if (r_mag > 0.1) {
            field += mol.dipole_moment / (4 * M_PI * Constants::EPSILON0 * std::pow(r_mag, 3));
        }
    }
    
    return field;
}

void MolecularDynamicsEngine::saveTrajectory(const std::string& filename) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }
    
    file << "Step: " << step_count << "\n";
    file << "Molecules: " << molecules.size() << "\n";
    file << "Box: " << box_size << "\n\n";
    
    for (const auto& mol : molecules) {
        file << mol.position.x() << " " << mol.position.y() << " " << mol.position.z() << " "
             << mol.phase << " " << mol.amplitude << " " << mol.coherence_domain_id << "\n";
    }
    
    file.close();
}

void MolecularDynamicsEngine::saveCoherenceData(const std::string& filename) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }
    
    file << "Step: " << step_count << "\n";
    file << "Domains: " << domains.size() << "\n\n";
    
    for (const auto& domain : domains) {
        file << domain.id << " " << domain.center.x() << " " << domain.center.y() << " " 
             << domain.center.z() << " " << domain.radius << " " << domain.coherence_strength << "\n";
    }
    
    file.close();
}

void MolecularDynamicsEngine::loadCoordinates(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }
    
    // Simple PDB-like parser (placeholder)
    // In a full implementation, this would parse actual PDB/GRO files
    
    file.close();
}

void MolecularDynamicsEngine::step() {
    computeForces();
    updatePositions();
    updatePhases();
    updateElectromagneticField();
    updateCoherenceDomains();
    step_count++;
}

// WaterForceField implementations
Eigen::Vector3d WaterForceField::computeLennardJones(
    const Eigen::Vector3d& r, double sigma, double epsilon) {
    double r_mag = r.norm();
    double r6 = std::pow(sigma / r_mag, 6);
    double r12 = r6 * r6;
    double force_mag = 24 * epsilon * (2 * r12 - r6) / r_mag;
    return force_mag * r / r_mag;
}

Eigen::Vector3d WaterForceField::computeElectrostatic(
    const Eigen::Vector3d& r, double q1, double q2) {
    double r_mag = r.norm();
    double force_mag = q1 * q2 / (4 * M_PI * Constants::EPSILON0 * r_mag * r_mag);
    return force_mag * r / r_mag;
}

Eigen::Vector3d WaterForceField::computeDipoleDipole(
    const WaterMolecule& mol1, const WaterMolecule& mol2) {
    Eigen::Vector3d r = mol2.position - mol1.position;
    double r_mag = r.norm();
    if (r_mag < 0.1) return Eigen::Vector3d::Zero();
    
    Eigen::Vector3d r_hat = r / r_mag;
    const Eigen::Vector3d& p1 = mol1.dipole_moment;
    const Eigen::Vector3d& p2 = mol2.dipole_moment;
    
    // Dipole-dipole interaction formula
    double factor = 1.0 / (4 * M_PI * Constants::EPSILON0 * std::pow(r_mag, 4));
    
    Eigen::Vector3d force = factor * (
        3 * r_hat * (p1.dot(p2)) +
        3 * (p1.dot(r_hat)) * p2 +
        3 * (p2.dot(r_hat)) * p1 -
        15 * r_hat * (p1.dot(r_hat)) * (p2.dot(r_hat)) -
        (p1.dot(p2)) * r_hat
    );
    
    return force;
}

Eigen::Vector3d WaterForceField::computeCoherenceForce(
    const WaterMolecule& mol, const CoherenceDomain& domain) {
    // Force that tends to align molecule phase with domain
    Eigen::Vector3d r = mol.position - domain.center;
    
    // Harmonic potential towards domain center
    double k = 100.0; // Spring constant
    Eigen::Vector3d centering_force = -k * r;
    
    // Phase alignment would be added here in a full implementation
    // Currently simplified to just centering force
    
    return centering_force;
}

// PhaseAnalyzer implementations
double PhaseAnalyzer::computeGlobalOrderParameter(
    const std::vector<WaterMolecule>& molecules) {
    std::vector<std::complex<double>> complex_phases;
    for (const auto& mol : molecules) {
        complex_phases.push_back(std::exp(std::complex<double>(0, mol.phase)));
    }
    
    std::complex<double> order = std::accumulate(
        complex_phases.begin(), complex_phases.end(), std::complex<double>(0));
    order /= complex_phases.size();
    
    return std::abs(order);
}

Eigen::MatrixXd PhaseAnalyzer::computePhaseCorrelationMatrix(
    const std::vector<WaterMolecule>& molecules) {
    int n = molecules.size();
    Eigen::MatrixXd corr_matrix(n, n);
    
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double phase_diff = molecules[i].phase - molecules[j].phase;
            corr_matrix(i, j) = std::cos(phase_diff);
        }
    }
    
    return corr_matrix;
}

std::vector<double> PhaseAnalyzer::computeSpatialCorrelation(
    const std::vector<WaterMolecule>& molecules, double max_distance) {
    std::vector<double> correlations;
    int num_bins = 50;
    double bin_size = max_distance / num_bins;
    
    std::vector<int> counts(num_bins, 0);
    std::vector<double> sum_corr(num_bins, 0.0);
    
    for (size_t i = 0; i < molecules.size(); ++i) {
        for (size_t j = i + 1; j < molecules.size(); ++j) {
            double r = (molecules[i].position - molecules[j].position).norm();
            if (r < max_distance) {
                int bin = static_cast<int>(r / bin_size);
                if (bin < num_bins) {
                    double phase_corr = std::cos(molecules[i].phase - molecules[j].phase);
                    sum_corr[bin] += phase_corr;
                    counts[bin]++;
                }
            }
        }
    }
    
    for (int i = 0; i < num_bins; ++i) {
        if (counts[i] > 0) {
            correlations.push_back(sum_corr[i] / counts[i]);
        } else {
            correlations.push_back(0.0);
        }
    }
    
    return correlations;
}

std::complex<double> PhaseAnalyzer::computeComplexOrderParameter(
    const std::vector<WaterMolecule>& molecules) {
    std::vector<std::complex<double>> complex_phases;
    for (const auto& mol : molecules) {
        complex_phases.push_back(mol.amplitude * std::exp(std::complex<double>(0, mol.phase)));
    }
    
    std::complex<double> order = std::accumulate(
        complex_phases.begin(), complex_phases.end(), std::complex<double>(0));
    order /= complex_phases.size();
    
    return order;
}

} // namespace QCD