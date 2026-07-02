#pragma once

#include <Eigen/Dense>
#include <vector>
#include <complex>
#include <string>
#include <memory>
#include <boost/multi_array.hpp>

namespace QCD {

// Forward declaration
struct WaterMolecule;

// Advanced coherence analysis tools
class CoherenceAnalyzer {
private:
    std::vector<Eigen::Vector3d> positions;
    std::vector<double> phases;
    std::vector<double> amplitudes;
    std::vector<int> domain_ids;
    
public:
    CoherenceAnalyzer();
    
    // Data loading
    void loadFromMDOutput(const std::string& filename);
    void setData(const std::vector<Eigen::Vector3d>& pos,
                 const std::vector<double>& ph,
                 const std::vector<double>& amp);
    
    // Order parameter calculations
    double computeGlobalOrderParameter();
    double computeLocalOrderParameter(double radius);
    std::vector<double> computeDomainOrderParameters();
    
    // Correlation functions
    std::vector<double> computeSpatialPhaseCorrelation(double max_r, int n_bins);
    std::vector<double> computeTemporalPhaseCorrelation(const std::vector<std::vector<double>>& time_series);
    Eigen::MatrixXd computeFullCorrelationMatrix();
    
    // Domain detection
    std::vector<std::vector<int>> detectCoherenceDomains(double coherence_threshold, double min_radius);
    void clusterMoleculesByCoherence(double threshold);
    
    // Frequency analysis
    std::vector<std::complex<double>> computeFFT();
    std::vector<double> computePowerSpectrum();
    double detectDominantFrequency();
    
    // Statistical analysis
    double computeEntropy();
    double computeMutualInformation(int i, int j);
    std::vector<double> computeBinnedPhaseDistribution(int n_bins);
    
    // Visualization data export
    void exportForPython(const std::string& filename);
    void exportCoherenceMap(const std::string& filename, double grid_size);
    
    // Coherence dynamics
    std::vector<double> computeCoherenceRelaxationTime();
    double computePhaseLockingValue(const std::vector<double>& phases1, 
                                     const std::vector<double>& phases2);
    
    // Advanced metrics
    double computeKuramotoOrderParameter();
    double computeSyncParameter();
    std::vector<double> computePhaseSloshing();
};

// Real-time coherence monitor
class CoherenceMonitor {
private:
    std::vector<double> order_parameter_history;
    std::vector<int> domain_count_history;
    int max_history_size;
    
public:
    CoherenceMonitor(int history_size = 1000);
    
    void update(double order_param, int n_domains);
    std::vector<double> getOrderParameterHistory() const;
    std::vector<int> getDomainCountHistory() const;
    
    double detectPhaseTransition(double threshold);
    bool isStable(int window_size, double tolerance);
    
    void saveHistory(const std::string& filename);
};

// FDTD Electromagnetic Field Simulator
class FDTDSimulator {
private:
    int nx, ny, nz;
    double dx, dy, dz;
    double dt;
    
    boost::multi_array<double, 3> Ex, Ey, Ez;
    boost::multi_array<double, 3> Bx, By, Bz;
    boost::multi_array<double, 3> Jx, Jy, Jz; // Current density
    
    std::vector<Eigen::Vector3d> dipole_positions;
    std::vector<Eigen::Vector3d> dipole_moments;
    std::vector<double> dipole_phases;
    std::vector<double> dipole_frequencies;
    
    int step_count;
    
public:
    FDTDSimulator(int nx_arg, int ny_arg, int nz_arg, 
                  double dx_arg, double dt_arg);
    
    void initializeGrid();
    void addDipoleSource(const Eigen::Vector3d& pos, 
                        const Eigen::Vector3d& moment,
                        double frequency, double phase);
    
    void step();
    void runSimulation(int n_steps);
    
    // Field access
    Eigen::Vector3d getElectricField(int i, int j, int k) const;
    Eigen::Vector3d getMagneticField(int i, int j, int k) const;
    
    // Analysis
    double computeTotalFieldEnergy();
    std::vector<double> computeFieldSpectrum();
    Eigen::Vector3d computePoyntingVector(int i, int j, int k) const;
    
    // Output
    void saveFieldSlice(const std::string& filename, int axis, int index);
    void save3DField(const std::string& filename);
    
    // Boundary conditions
    void setPMLBoundary(int thickness);
    void setPeriodicBoundary();
};

// Water cluster analysis
class WaterClusterAnalyzer {
public:
    static std::vector<std::vector<int>> findClusters(
        const std::vector<Eigen::Vector3d>& positions, 
        double cutoff_distance);
    
    static double computeClusterCoherence(
        const std::vector<double>& phases,
        const std::vector<double>& amplitudes,
        const std::vector<int>& cluster_indices);
    
    static std::vector<double> computeClusterSizeDistribution(
        const std::vector<std::vector<int>>& clusters);
    
    static std::vector<Eigen::Vector3d> computeClusterCenters(
        const std::vector<Eigen::Vector3d>& positions,
        const std::vector<std::vector<int>>& clusters);
};

} // namespace QCD