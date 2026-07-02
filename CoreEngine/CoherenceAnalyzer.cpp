#include "CoherenceAnalyzer.h"
#include "MolecularDynamics.h"
#include <fstream>
#include <sstream>
#include <iostream>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <random>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace QCD {

CoherenceAnalyzer::CoherenceAnalyzer() {
}

void CoherenceAnalyzer::loadFromMDOutput(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }
    
    positions.clear();
    phases.clear();
    amplitudes.clear();
    domain_ids.clear();
    
    std::string line;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        
        std::istringstream iss(line);
        double x, y, z, phase, amp, domain_id;
        if (iss >> x >> y >> z >> phase >> amp >> domain_id) {
            positions.push_back(Eigen::Vector3d(x, y, z));
            phases.push_back(phase);
            amplitudes.push_back(amp);
            domain_ids.push_back(static_cast<int>(domain_id));
        }
    }
    
    file.close();
}

void CoherenceAnalyzer::setData(const std::vector<Eigen::Vector3d>& pos,
                                 const std::vector<double>& ph,
                                 const std::vector<double>& amp) {
    positions = pos;
    phases = ph;
    amplitudes = amp;
    domain_ids.assign(pos.size(), -1);
}

double CoherenceAnalyzer::computeGlobalOrderParameter() {
    if (phases.empty()) return 0.0;
    
    std::vector<std::complex<double>> complex_phases;
    for (size_t i = 0; i < phases.size(); ++i) {
        complex_phases.push_back(amplitudes[i] * std::exp(std::complex<double>(0, phases[i])));
    }
    
    std::complex<double> order = std::accumulate(
        complex_phases.begin(), complex_phases.end(), std::complex<double>(0));
    order /= complex_phases.size();
    
    return std::abs(order);
}

double CoherenceAnalyzer::computeLocalOrderParameter(double radius) {
    if (positions.empty()) return 0.0;
    
    std::vector<double> local_orders;
    
    for (size_t i = 0; i < positions.size(); ++i) {
        std::vector<std::complex<double>> neighbor_phases;
        
        for (size_t j = 0; j < positions.size(); ++j) {
            double r = (positions[i] - positions[j]).norm();
            if (r < radius) {
                neighbor_phases.push_back(amplitudes[j] * std::exp(std::complex<double>(0, phases[j])));
            }
        }
        
        if (!neighbor_phases.empty()) {
            std::complex<double> local_order = std::accumulate(
                neighbor_phases.begin(), neighbor_phases.end(), std::complex<double>(0));
            local_order /= neighbor_phases.size();
            local_orders.push_back(std::abs(local_order));
        }
    }
    
    if (local_orders.empty()) return 0.0;
    return std::accumulate(local_orders.begin(), local_orders.end(), 0.0) / local_orders.size();
}

std::vector<double> CoherenceAnalyzer::computeDomainOrderParameters() {
    std::vector<double> domain_orders;
    
    int max_domain_id = *std::max_element(domain_ids.begin(), domain_ids.end());
    
    for (int d = 0; d <= max_domain_id; ++d) {
        std::vector<std::complex<double>> domain_phases;
        
        for (size_t i = 0; i < domain_ids.size(); ++i) {
            if (domain_ids[i] == d) {
                domain_phases.push_back(amplitudes[i] * std::exp(std::complex<double>(0, phases[i])));
            }
        }
        
        if (!domain_phases.empty()) {
            std::complex<double> order = std::accumulate(
                domain_phases.begin(), domain_phases.end(), std::complex<double>(0));
            order /= domain_phases.size();
            domain_orders.push_back(std::abs(order));
        } else {
            domain_orders.push_back(0.0);
        }
    }
    
    return domain_orders;
}

std::vector<double> CoherenceAnalyzer::computeSpatialPhaseCorrelation(double max_r, int n_bins) {
    std::vector<double> correlations(n_bins, 0.0);
    std::vector<int> counts(n_bins, 0);
    double bin_size = max_r / n_bins;
    
    for (size_t i = 0; i < positions.size(); ++i) {
        for (size_t j = i + 1; j < positions.size(); ++j) {
            double r = (positions[i] - positions[j]).norm();
            if (r < max_r) {
                int bin = static_cast<int>(r / bin_size);
                if (bin < n_bins) {
                    double phase_corr = std::cos(phases[i] - phases[j]);
                    correlations[bin] += phase_corr;
                    counts[bin]++;
                }
            }
        }
    }
    
    for (int i = 0; i < n_bins; ++i) {
        if (counts[i] > 0) {
            correlations[i] /= counts[i];
        }
    }
    
    return correlations;
}

std::vector<double> CoherenceAnalyzer::computeTemporalPhaseCorrelation(
    const std::vector<std::vector<double>>& time_series) {
    if (time_series.empty()) return {};
    
    int n_times = time_series.size();
    int n_molecules = time_series[0].size();
    
    std::vector<double> temporal_corr(n_times, 0.0);
    
    for (int t = 0; t < n_times; ++t) {
        double sum_corr = 0.0;
        int count = 0;
        
        for (int i = 0; i < n_molecules; ++i) {
            for (int j = i + 1; j < n_molecules; ++j) {
                double phase_diff = time_series[t][i] - time_series[t][j];
                sum_corr += std::cos(phase_diff);
                count++;
            }
        }
        
        if (count > 0) {
            temporal_corr[t] = sum_corr / count;
        }
    }
    
    return temporal_corr;
}

Eigen::MatrixXd CoherenceAnalyzer::computeFullCorrelationMatrix() {
    int n = phases.size();
    Eigen::MatrixXd corr_matrix(n, n);
    
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double phase_diff = phases[i] - phases[j];
            corr_matrix(i, j) = std::cos(phase_diff);
        }
    }
    
    return corr_matrix;
}

std::vector<std::vector<int>> CoherenceAnalyzer::detectCoherenceDomains(
    double coherence_threshold, double min_radius) {
    std::vector<std::vector<int>> domains;
    std::vector<bool> assigned(positions.size(), false);
    
    for (size_t i = 0; i < positions.size(); ++i) {
        if (assigned[i]) continue;
        
        std::vector<int> current_domain;
        std::vector<int> to_check = {static_cast<int>(i)};
        
        while (!to_check.empty()) {
            int current = to_check.back();
            to_check.pop_back();
            
            if (assigned[current]) continue;
            assigned[current] = true;
            current_domain.push_back(current);
            
            // Find neighbors with high coherence
            for (size_t j = 0; j < positions.size(); ++j) {
                if (!assigned[j]) {
                    double r = (positions[current] - positions[j]).norm();
                    double phase_diff = std::abs(phases[current] - phases[j]);
                    phase_diff = std::min(phase_diff, 2 * M_PI - phase_diff);
                    
                    if (r < min_radius && phase_diff < coherence_threshold) {
                        to_check.push_back(static_cast<int>(j));
                    }
                }
            }
        }
        
        if (current_domain.size() >= 3) { // Minimum domain size
            domains.push_back(current_domain);
        }
    }
    
    return domains;
}

void CoherenceAnalyzer::clusterMoleculesByCoherence(double threshold) {
    // Update domain_ids based on phase clustering
    auto domains = detectCoherenceDomains(threshold, 1.0);
    
    std::fill(domain_ids.begin(), domain_ids.end(), -1);
    
    for (size_t d = 0; d < domains.size(); ++d) {
        for (int idx : domains[d]) {
            domain_ids[idx] = static_cast<int>(d);
        }
    }
}

std::vector<std::complex<double>> CoherenceAnalyzer::computeFFT() {
    int n = phases.size();
    std::vector<std::complex<double>> signal(n);
    
    for (int i = 0; i < n; ++i) {
        signal[i] = std::exp(std::complex<double>(0, phases[i]));
    }
    
    // Use FFTW for FFT computation
    fftw_complex* in = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * n);
    fftw_complex* out = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * n);
    
    for (int i = 0; i < n; ++i) {
        in[i][0] = signal[i].real();
        in[i][1] = signal[i].imag();
    }
    
    fftw_plan plan = fftw_plan_dft_1d(n, in, out, FFTW_FORWARD, FFTW_ESTIMATE);
    fftw_execute(plan);
    
    std::vector<std::complex<double>> freq_data(n);
    for (int i = 0; i < n; ++i) {
        freq_data[i] = std::complex<double>(out[i][0], out[i][1]);
    }
    
    fftw_destroy_plan(plan);
    fftw_free(in);
    fftw_free(out);
    
    return freq_data;
}

std::vector<double> CoherenceAnalyzer::computePowerSpectrum() {
    auto fft_data = computeFFT();
    std::vector<double> power_spectrum(fft_data.size());
    
    for (size_t i = 0; i < fft_data.size(); ++i) {
        power_spectrum[i] = std::norm(fft_data[i]);
    }
    
    return power_spectrum;
}

double CoherenceAnalyzer::detectDominantFrequency() {
    auto power_spectrum = computePowerSpectrum();
    
    auto max_it = std::max_element(power_spectrum.begin(), power_spectrum.end());
    int max_idx = std::distance(power_spectrum.begin(), max_it);
    
    // Convert index to frequency (depends on sampling rate)
    double sample_rate = 1.0 / 0.1; // Assuming dt = 0.1
    return max_idx * sample_rate / power_spectrum.size();
}

double CoherenceAnalyzer::computeEntropy() {
    std::vector<double> phase_distribution = computeBinnedPhaseDistribution(20);
    
    double entropy = 0.0;
    for (double p : phase_distribution) {
        if (p > 0) {
            entropy -= p * std::log(p);
        }
    }
    
    return entropy;
}

double CoherenceAnalyzer::computeMutualInformation(int i, int j) {
    // Simplified mutual information based on phase difference
    // In a full implementation, this would use time series data
    // For now, return a placeholder
    (void)i; (void)j; // Suppress unused parameter warnings
    return 0.0;
}

std::vector<double> CoherenceAnalyzer::computeBinnedPhaseDistribution(int n_bins) {
    std::vector<double> distribution(n_bins, 0.0);
    double bin_size = 2 * M_PI / n_bins;
    
    for (double phase : phases) {
        int bin = static_cast<int>(phase / bin_size) % n_bins;
        distribution[bin]++;
    }
    
    // Normalize
    double total = phases.size();
    for (double& d : distribution) {
        d /= total;
    }
    
    return distribution;
}

void CoherenceAnalyzer::exportForPython(const std::string& filename) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }
    
    file << "n_molecules: " << positions.size() << "\n";
    file << "positions phases amplitudes domain_ids\n";
    
    for (size_t i = 0; i < positions.size(); ++i) {
        file << positions[i].x() << " " << positions[i].y() << " " << positions[i].z() << " "
             << phases[i] << " " << amplitudes[i] << " " << domain_ids[i] << "\n";
    }
    
    file.close();
}

void CoherenceAnalyzer::exportCoherenceMap(const std::string& filename, double grid_size) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }
    
    // Create 2D grid of coherence values
    int n_grid = static_cast<int>(grid_size / 0.1); // Assuming 0.1 nm resolution
    
    file << "n_grid: " << n_grid << "\n";
    
    for (int i = 0; i < n_grid; ++i) {
        for (int j = 0; j < n_grid; ++j) {
            Eigen::Vector3d grid_point(i * 0.1, j * 0.1, 0);
            
            // Compute local coherence at this point
            std::vector<std::complex<double>> nearby_phases;
            for (size_t k = 0; k < positions.size(); ++k) {
                double r = (positions[k] - grid_point).norm();
                if (r < 0.5) {
                    nearby_phases.push_back(amplitudes[k] * std::exp(std::complex<double>(0, phases[k])));
                }
            }
            
            double local_coherence = 0.0;
            if (!nearby_phases.empty()) {
                std::complex<double> order = std::accumulate(
                    nearby_phases.begin(), nearby_phases.end(), std::complex<double>(0));
                order /= nearby_phases.size();
                local_coherence = std::abs(order);
            }
            
            file << local_coherence << " ";
        }
        file << "\n";
    }
    
    file.close();
}

std::vector<double> CoherenceAnalyzer::computeCoherenceRelaxationTime() {
    // Placeholder for time-dependent coherence analysis
    // Would require time series data
    return {1.0}; // Placeholder
}

double CoherenceAnalyzer::computePhaseLockingValue(
    const std::vector<double>& phases1, const std::vector<double>& phases2) {
    if (phases1.size() != phases2.size() || phases1.empty()) return 0.0;
    
    std::vector<std::complex<double>> phase_diffs;
    for (size_t i = 0; i < phases1.size(); ++i) {
        phase_diffs.push_back(std::exp(std::complex<double>(0, phases1[i] - phases2[i])));
    }
    
    std::complex<double> plv = std::accumulate(
        phase_diffs.begin(), phase_diffs.end(), std::complex<double>(0));
    plv /= phase_diffs.size();
    
    return std::abs(plv);
}

double CoherenceAnalyzer::computeKuramotoOrderParameter() {
    return computeGlobalOrderParameter();
}

double CoherenceAnalyzer::computeSyncParameter() {
    // Alternative synchronization measure
    double mean_phase = std::accumulate(phases.begin(), phases.end(), 0.0) / phases.size();
    
    double sync = 0.0;
    for (double phase : phases) {
        sync += std::cos(phase - mean_phase);
    }
    
    return sync / phases.size();
}

std::vector<double> CoherenceAnalyzer::computePhaseSloshing() {
    // Measure of phase variance over space
    std::vector<double> sloshing;
    
    for (size_t i = 0; i < positions.size(); ++i) {
        double local_variance = 0.0;
        int count = 0;
        
        for (size_t j = 0; j < positions.size(); ++j) {
            double r = (positions[i] - positions[j]).norm();
            if (r < 1.0) {
                double phase_diff = phases[i] - phases[j];
                local_variance += phase_diff * phase_diff;
                count++;
            }
        }
        
        if (count > 0) {
            sloshing.push_back(std::sqrt(local_variance / count));
        } else {
            sloshing.push_back(0.0);
        }
    }
    
    return sloshing;
}

// CoherenceMonitor implementations
CoherenceMonitor::CoherenceMonitor(int history_size) 
    : max_history_size(history_size) {
}

void CoherenceMonitor::update(double order_param, int n_domains) {
    order_parameter_history.push_back(order_param);
    domain_count_history.push_back(n_domains);
    
    if (order_parameter_history.size() > static_cast<size_t>(max_history_size)) {
        order_parameter_history.erase(order_parameter_history.begin());
        domain_count_history.erase(domain_count_history.begin());
    }
}

std::vector<double> CoherenceMonitor::getOrderParameterHistory() const {
    return order_parameter_history;
}

std::vector<int> CoherenceMonitor::getDomainCountHistory() const {
    return domain_count_history;
}

double CoherenceMonitor::detectPhaseTransition(double threshold) {
    if (order_parameter_history.size() < 10) return 0.0;
    
    // Compute derivative of order parameter
    std::vector<double> derivatives;
    for (size_t i = 1; i < order_parameter_history.size(); ++i) {
        derivatives.push_back(order_parameter_history[i] - order_parameter_history[i-1]);
    }
    
    // Find maximum change
    auto max_change = std::max_element(derivatives.begin(), derivatives.end());
    if (std::abs(*max_change) > threshold) {
        return *max_change;
    }
    
    return 0.0;
}

bool CoherenceMonitor::isStable(int window_size, double tolerance) {
    if (order_parameter_history.size() < static_cast<size_t>(window_size)) return false;
    
    double mean = std::accumulate(order_parameter_history.end() - window_size,
                                  order_parameter_history.end(), 0.0) / window_size;
    
    double variance = 0.0;
    for (auto it = order_parameter_history.end() - window_size; 
         it != order_parameter_history.end(); ++it) {
        variance += (*it - mean) * (*it - mean);
    }
    variance /= window_size;
    
    return std::sqrt(variance) < tolerance;
}

void CoherenceMonitor::saveHistory(const std::string& filename) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }
    
    file << "step order_parameter n_domains\n";
    for (size_t i = 0; i < order_parameter_history.size(); ++i) {
        file << i << " " << order_parameter_history[i] << " " 
             << domain_count_history[i] << "\n";
    }
    
    file.close();
}

// FDTDSimulator implementations
FDTDSimulator::FDTDSimulator(int nx_arg, int ny_arg, int nz_arg, 
                            double dx_arg, double dt_arg)
    : nx(nx_arg), ny(ny_arg), nz(nz_arg), dx(dx_arg), dy(dx_arg), dz(dx_arg), dt(dt_arg), step_count(0) {
    initializeGrid();
}

void FDTDSimulator::initializeGrid() {
    boost::array<int, 3> shape = {{nx, ny, nz}};
    
    Ex.resize(shape);
    Ey.resize(shape);
    Ez.resize(shape);
    Bx.resize(shape);
    By.resize(shape);
    Bz.resize(shape);
    Jx.resize(shape);
    Jy.resize(shape);
    Jz.resize(shape);
    
    // Initialize to zero
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            for (int k = 0; k < nz; ++k) {
                Ex[i][j][k] = 0.0;
                Ey[i][j][k] = 0.0;
                Ez[i][j][k] = 0.0;
                Bx[i][j][k] = 0.0;
                By[i][j][k] = 0.0;
                Bz[i][j][k] = 0.0;
                Jx[i][j][k] = 0.0;
                Jy[i][j][k] = 0.0;
                Jz[i][j][k] = 0.0;
            }
        }
    }
}

void FDTDSimulator::addDipoleSource(const Eigen::Vector3d& pos, 
                                    const Eigen::Vector3d& moment,
                                    double frequency, double phase) {
    dipole_positions.push_back(pos);
    dipole_moments.push_back(moment);
    dipole_phases.push_back(phase);
    dipole_frequencies.push_back(frequency);
}

void FDTDSimulator::step() {
    // Simplified FDTD update (Yee lattice)
    // In a full implementation, this would properly implement Maxwell's equations
    
    double c = 3e8; // Speed of light
    double courant = c * dt / dx;
    
    if (courant > 1.0) {
        courant = 0.99; // Stability condition
    }
    
    // Update E field
    for (int i = 1; i < nx-1; ++i) {
        for (int j = 1; j < ny-1; ++j) {
            for (int k = 1; k < nz-1; ++k) {
                Ex[i][j][k] += courant * (Bz[i][j][k] - Bz[i][j-1][k] - By[i][j][k] + By[i][j][k-1]);
                Ey[i][j][k] += courant * (Bx[i][j][k] - Bx[i][j][k-1] - Bz[i][j][k] + Bz[i-1][j][k]);
                Ez[i][j][k] += courant * (By[i][j][k] - By[i-1][j][k] - Bx[i][j][k] + Bx[i][j-1][k]);
            }
        }
    }
    
    // Add dipole sources
    for (size_t d = 0; d < dipole_positions.size(); ++d) {
        int i = static_cast<int>(dipole_positions[d].x() / dx);
        int j = static_cast<int>(dipole_positions[d].y() / dy);
        int k = static_cast<int>(dipole_positions[d].z() / dz);
        
        if (i >= 0 && i < nx && j >= 0 && j < ny && k >= 0 && k < nz) {
            double time = step_count * dt;
            double oscillation = std::cos(dipole_frequencies[d] * time + dipole_phases[d]);
            
            Jx[i][j][k] += dipole_moments[d].x() * oscillation;
            Jy[i][j][k] += dipole_moments[d].y() * oscillation;
            Jz[i][j][k] += dipole_moments[d].z() * oscillation;
        }
    }
    
    // Update B field
    for (int i = 1; i < nx-1; ++i) {
        for (int j = 1; j < ny-1; ++j) {
            for (int k = 1; k < nz-1; ++k) {
                Bx[i][j][k] += courant * (Ez[i][j+1][k] - Ez[i][j][k] - Ey[i][j][k+1] + Ey[i][j][k]);
                By[i][j][k] += courant * (Ex[i][j][k+1] - Ex[i][j][k] - Ez[i+1][j][k] + Ez[i][j][k]);
                Bz[i][j][k] += courant * (Ey[i+1][j][k] - Ey[i][j][k] - Ex[i][j+1][k] + Ex[i][j][k]);
            }
        }
    }
    
    step_count++;
}

void FDTDSimulator::runSimulation(int n_steps) {
    for (int i = 0; i < n_steps; ++i) {
        step();
    }
}

Eigen::Vector3d FDTDSimulator::getElectricField(int i, int j, int k) const {
    if (i >= 0 && i < nx && j >= 0 && j < ny && k >= 0 && k < nz) {
        return Eigen::Vector3d(Ex[i][j][k], Ey[i][j][k], Ez[i][j][k]);
    }
    return Eigen::Vector3d::Zero();
}

Eigen::Vector3d FDTDSimulator::getMagneticField(int i, int j, int k) const {
    if (i >= 0 && i < nx && j >= 0 && j < ny && k >= 0 && k < nz) {
        return Eigen::Vector3d(Bx[i][j][k], By[i][j][k], Bz[i][j][k]);
    }
    return Eigen::Vector3d::Zero();
}

double FDTDSimulator::computeTotalFieldEnergy() {
    double energy = 0.0;
    double eps0 = 8.854e-12;
    double mu0 = 4 * M_PI * 1e-7;
    
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            for (int k = 0; k < nz; ++k) {
                double E2 = Ex[i][j][k]*Ex[i][j][k] + Ey[i][j][k]*Ey[i][j][k] + Ez[i][j][k]*Ez[i][j][k];
                double B2 = Bx[i][j][k]*Bx[i][j][k] + By[i][j][k]*By[i][j][k] + Bz[i][j][k]*Bz[i][j][k];
                energy += 0.5 * eps0 * E2 + 0.5 * B2 / mu0;
            }
        }
    }
    
    return energy * dx * dy * dz;
}

std::vector<double> FDTDSimulator::computeFieldSpectrum() {
    // Compute FFT of field at center point
    // Placeholder for actual spectrum computation
    (void)nx; (void)ny; (void)nz; // Suppress unused parameter warnings
    return {1.0};
}

Eigen::Vector3d FDTDSimulator::computePoyntingVector(int i, int j, int k) const {
    if (i >= 0 && i < nx && j >= 0 && j < ny && k >= 0 && k < nz) {
        double mu0 = 4 * M_PI * 1e-7;
        Eigen::Vector3d E(Ex[i][j][k], Ey[i][j][k], Ez[i][j][k]);
        Eigen::Vector3d B(Bx[i][j][k], By[i][j][k], Bz[i][j][k]);
        return E.cross(B) / mu0;
    }
    return Eigen::Vector3d::Zero();
}

void FDTDSimulator::saveFieldSlice(const std::string& filename, int axis, int index) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }
    
    if (axis == 0) { // x-axis slice
        for (int j = 0; j < ny; ++j) {
            for (int k = 0; k < nz; ++k) {
                file << Ex[index][j][k] << " ";
            }
            file << "\n";
        }
    } else if (axis == 1) { // y-axis slice
        for (int i = 0; i < nx; ++i) {
            for (int k = 0; k < nz; ++k) {
                file << Ey[i][index][k] << " ";
            }
            file << "\n";
        }
    } else { // z-axis slice
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                file << Ez[i][j][index] << " ";
            }
            file << "\n";
        }
    }
    
    file.close();
}

void FDTDSimulator::save3DField(const std::string& filename) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }
    
    file << "nx ny nz: " << nx << " " << ny << " " << nz << "\n";
    
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            for (int k = 0; k < nz; ++k) {
                file << Ex[i][j][k] << " " << Ey[i][j][k] << " " << Ez[i][j][k] << " "
                     << Bx[i][j][k] << " " << By[i][j][k] << " " << Bz[i][j][k] << "\n";
            }
        }
    }
    
    file.close();
}

void FDTDSimulator::setPMLBoundary(int thickness) {
    // Placeholder for PML boundary condition implementation
    (void)thickness; // Suppress unused parameter warning
}

void FDTDSimulator::setPeriodicBoundary() {
    // Placeholder for periodic boundary condition implementation
}

// WaterClusterAnalyzer implementations
std::vector<std::vector<int>> WaterClusterAnalyzer::findClusters(
    const std::vector<Eigen::Vector3d>& positions, double cutoff_distance) {
    std::vector<std::vector<int>> clusters;
    std::vector<bool> assigned(positions.size(), false);
    
    for (size_t i = 0; i < positions.size(); ++i) {
        if (assigned[i]) continue;
        
        std::vector<int> current_cluster;
        std::vector<int> to_check = {static_cast<int>(i)};
        
        while (!to_check.empty()) {
            int current = to_check.back();
            to_check.pop_back();
            
            if (assigned[current]) continue;
            assigned[current] = true;
            current_cluster.push_back(current);
            
            for (size_t j = 0; j < positions.size(); ++j) {
                if (!assigned[j]) {
                    double r = (positions[current] - positions[j]).norm();
                    if (r < cutoff_distance) {
                        to_check.push_back(static_cast<int>(j));
                    }
                }
            }
        }
        
        if (!current_cluster.empty()) {
            clusters.push_back(current_cluster);
        }
    }
    
    return clusters;
}

double WaterClusterAnalyzer::computeClusterCoherence(
    const std::vector<double>& phases,
    const std::vector<double>& amplitudes,
    const std::vector<int>& cluster_indices) {
    std::vector<std::complex<double>> cluster_phases;
    
    for (int idx : cluster_indices) {
        cluster_phases.push_back(amplitudes[idx] * 
                               std::exp(std::complex<double>(0, phases[idx])));
    }
    
    if (cluster_phases.empty()) return 0.0;
    
    std::complex<double> order = std::accumulate(
        cluster_phases.begin(), cluster_phases.end(), std::complex<double>(0));
    order /= cluster_phases.size();
    
    return std::abs(order);
}

std::vector<double> WaterClusterAnalyzer::computeClusterSizeDistribution(
    const std::vector<std::vector<int>>& clusters) {
    std::vector<double> sizes;
    for (const auto& cluster : clusters) {
        sizes.push_back(static_cast<double>(cluster.size()));
    }
    return sizes;
}

std::vector<Eigen::Vector3d> WaterClusterAnalyzer::computeClusterCenters(
    const std::vector<Eigen::Vector3d>& positions,
    const std::vector<std::vector<int>>& clusters) {
    std::vector<Eigen::Vector3d> centers;
    
    for (const auto& cluster : clusters) {
        Eigen::Vector3d center = Eigen::Vector3d::Zero();
        for (int idx : cluster) {
            center += positions[idx];
        }
        if (!cluster.empty()) {
            center /= cluster.size();
        }
        centers.push_back(center);
    }
    
    return centers;
}

} // namespace QCD