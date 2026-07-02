#pragma once

#include <Eigen/Dense>
#include <vector>
#include <complex>
#include <memory>
#include <boost/multi_array.hpp>
#include <boost/numeric/odeint.hpp>
#include <fftw3.h>
#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace QCD {

// Constants for water simulation
namespace Constants {
    constexpr double KB = 1.380649e-23;  // Boltzmann constant (J/K)
    constexpr double NA = 6.02214076e23; // Avogadro's number
    constexpr double EPSILON0 = 8.854187817e-12; // Vacuum permittivity (F/m)
    constexpr double WATER_Dipole = 1.85e-30; // Water dipole moment (C·m)
    constexpr double WATER_MASS = 2.99e-26; // Mass of water molecule (kg)
    constexpr double OMEGA_COHERENCE = 2.0 * M_PI * 2.45e13; // Coherence frequency (rad/s)
}

// Water molecule structure
struct WaterMolecule {
    Eigen::Vector3d position;
    Eigen::Vector3d velocity;
    Eigen::Vector3d dipole_moment;
    double phase; // Phase of oscillation
    double amplitude; // Amplitude of oscillation
    int coherence_domain_id; // ID of coherence domain
};

// Coherence Domain structure
struct CoherenceDomain {
    int id;
    Eigen::Vector3d center;
    double radius;
    double coherence_strength; // Order parameter (0-1)
    std::vector<int> molecule_indices;
    Eigen::Vector3d electric_field; // Self-sustained EM field
    double frequency;
};

// Main Molecular Dynamics Engine for QCD simulation
class MolecularDynamicsEngine {
private:
    std::vector<WaterMolecule> molecules;
    std::vector<CoherenceDomain> domains;
    double box_size;
    double temperature;
    double dt;
    int step_count;
    
    // Electric field grid for FDTD
    boost::multi_array<std::complex<double>, 3> E_field;
    boost::multi_array<std::complex<double>, 3> B_field;

public:
    MolecularDynamicsEngine(double box_size_arg, double temp_arg, double dt_arg);
    
    // Initialization
    void initializeWaterMolecules(int num_molecules);
    void initializeCoherenceDomains(double domain_radius);
    void initializeElectromagneticField(int grid_size);
    
    // Core dynamics
    void computeForces();
    void updatePositions();
    void updatePhases();
    void updateElectromagneticField();
    
    // Coherence analysis
    double computeOrderParameter();
    std::vector<double> computePhaseCorrelation();
    void updateCoherenceDomains();
    
    // FDTD simulation
    void stepFDTD(double dt_fdtd);
    Eigen::Vector3d computeDipoleField(const Eigen::Vector3d& position);
    
    // I/O
    void saveTrajectory(const std::string& filename);
    void saveCoherenceData(const std::string& filename);
    void loadCoordinates(const std::string& filename);
    
    // Accessors
    const std::vector<WaterMolecule>& getMolecules() const { return molecules; }
    const std::vector<CoherenceDomain>& getDomains() const { return domains; }
    int getStepCount() const { return step_count; }
    
    // Main simulation step
    void step();
};

// Force computation for water molecules
class WaterForceField {
public:
    static Eigen::Vector3d computeLennardJones(
        const Eigen::Vector3d& r, double sigma, double epsilon);
    
    static Eigen::Vector3d computeElectrostatic(
        const Eigen::Vector3d& r, double q1, double q2);
    
    static Eigen::Vector3d computeDipoleDipole(
        const WaterMolecule& mol1, const WaterMolecule& mol2);
    
    static Eigen::Vector3d computeCoherenceForce(
        const WaterMolecule& mol, const CoherenceDomain& domain);
};

// Phase analysis utilities
class PhaseAnalyzer {
public:
    static double computeGlobalOrderParameter(
        const std::vector<WaterMolecule>& molecules);
    
    static Eigen::MatrixXd computePhaseCorrelationMatrix(
        const std::vector<WaterMolecule>& molecules);
    
    static std::vector<double> computeSpatialCorrelation(
        const std::vector<WaterMolecule>& molecules, double max_distance);
    
    static std::complex<double> computeComplexOrderParameter(
        const std::vector<WaterMolecule>& molecules);
};

} // namespace QCD