#include "MolecularDynamics.h"
#include "CoherenceAnalyzer.h"
#include <iostream>
#include <chrono>
#include <iomanip>
#include <fstream>

using namespace QCD;

void printHeader() {
    std::cout << "========================================\n";
    std::cout << "  QCD Simulation - Molecular Dynamics  \n";
    std::cout << "  Coherence Domains in Biological Water\n";
    std::cout << "========================================\n\n";
}

void printSystemInfo(const MolecularDynamicsEngine& engine) {
    std::cout << "System Information:\n";
    std::cout << "  Number of molecules: " << engine.getMolecules().size() << "\n";
    std::cout << "  Number of domains: " << engine.getDomains().size() << "\n";
    std::cout << "  Current step: " << engine.getStepCount() << "\n\n";
}

void runBasicSimulation() {
    std::cout << "Running basic QCD simulation...\n\n";
    
    // Simulation parameters
    double box_size = 5.0; // nm
    double temperature = 300.0; // K
    double dt = 0.001; // ps
    int n_molecules = 1000;
    int n_steps = 1000;
    int domain_radius = 1.0; // nm
    
    // Create engine
    MolecularDynamicsEngine engine(box_size, temperature, dt);
    
    // Initialize system
    std::cout << "Initializing water molecules...\n";
    engine.initializeWaterMolecules(n_molecules);
    
    std::cout << "Initializing coherence domains...\n";
    engine.initializeCoherenceDomains(domain_radius);
    
    std::cout << "Initializing electromagnetic field grid...\n";
    engine.initializeElectromagneticField(32);
    
    printSystemInfo(engine);
    
    // Run simulation
    std::cout << "Starting simulation (" << n_steps << " steps)...\n";
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    for (int step = 0; step < n_steps; ++step) {
        engine.step();
        
        if (step % 100 == 0) {
            double order_param = engine.computeOrderParameter();
            std::cout << "Step " << std::setw(4) << step 
                      << " | Order parameter: " << std::fixed 
                      << std::setprecision(4) << order_param << "\r";
            std::cout.flush();
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    std::cout << "\n\nSimulation completed in " << duration.count() << " ms\n";
    
    // Final analysis
    double final_order = engine.computeOrderParameter();
    std::cout << "Final order parameter: " << final_order << "\n";
    
    // Save results
    std::cout << "\nSaving results...\n";
    engine.saveTrajectory("Data/trajectory_final.txt");
    engine.saveCoherenceData("Data/coherence_final.txt");
    
    std::cout << "Results saved to Data/ directory\n";
}

void runCoherenceAnalysis() {
    std::cout << "Running coherence analysis...\n\n";
    
    // Load data from previous simulation
    CoherenceAnalyzer analyzer;
    analyzer.loadFromMDOutput("Data/trajectory_final.txt");
    
    // Compute various metrics
    std::cout << "Computing global order parameter...\n";
    double global_order = analyzer.computeGlobalOrderParameter();
    std::cout << "Global order parameter: " << global_order << "\n";
    
    std::cout << "Computing local order parameter...\n";
    double local_order = analyzer.computeLocalOrderParameter(1.0);
    std::cout << "Local order parameter: " << local_order << "\n";
    
    std::cout << "Computing spatial phase correlation...\n";
    auto spatial_corr = analyzer.computeSpatialPhaseCorrelation(5.0, 50);
    std::cout << "Spatial correlation computed (50 bins)\n";
    
    std::cout << "Detecting coherence domains...\n";
    auto domains = analyzer.detectCoherenceDomains(0.5, 1.0);
    std::cout << "Number of coherence domains detected: " << domains.size() << "\n";
    
    std::cout << "Computing power spectrum...\n";
    auto power_spectrum = analyzer.computePowerSpectrum();
    std::cout << "Power spectrum computed\n";
    
    std::cout << "Computing phase entropy...\n";
    double entropy = analyzer.computeEntropy();
    std::cout << "Phase entropy: " << entropy << "\n";
    
    // Export data for Python analysis
    std::cout << "\nExporting data for Python analysis...\n";
    analyzer.exportForPython("Data/analysis_data.txt");
    analyzer.exportCoherenceMap("Data/coherence_map.txt", 5.0);
    
    std::cout << "Data exported successfully\n";
}

void runFDTDSimulation() {
    std::cout << "Running FDTD electromagnetic simulation...\n\n";
    
    // Grid parameters
    int nx = 64, ny = 64, nz = 64;
    double dx = 0.1e-9; // 0.1 nm
    double dt = dx / (3e8 * std::sqrt(3)); // Courant condition
    
    FDTDSimulator fdtd(nx, ny, nz, dx, dt);
    
    std::cout << "Grid size: " << nx << "x" << ny << "x" << nz << "\n";
    std::cout << "Spatial resolution: " << dx * 1e9 << " nm\n";
    std::cout << "Time step: " << dt * 1e15 << " fs\n\n";
    
    // Add dipole sources (simulating water molecules)
    std::cout << "Adding dipole sources...\n";
    for (int i = 0; i < 10; ++i) {
        Eigen::Vector3d pos(
            (i + 1) * dx * 5,
            (i + 1) * dx * 5,
            (i + 1) * dx * 5
        );
        Eigen::Vector3d moment(0, 0, Constants::WATER_Dipole);
        double frequency = Constants::OMEGA_COHERENCE;
        double phase = i * 0.5;
        
        fdtd.addDipoleSource(pos, moment, frequency, phase);
    }
    
    std::cout << "Running FDTD simulation (1000 steps)...\n";
    fdtd.runSimulation(1000);
    
    std::cout << "Computing field energy...\n";
    double energy = fdtd.computeTotalFieldEnergy();
    std::cout << "Total field energy: " << energy << " J\n";
    
    std::cout << "Saving field data...\n";
    fdtd.saveFieldSlice("Data/field_slice_z32.txt", 2, 32);
    fdtd.save3DField("Data/field_3d.txt");
    
    std::cout << "FDTD simulation completed\n";
}

void runPhaseTransitionStudy() {
    std::cout << "Running phase transition study...\n\n";
    
    double box_size = 5.0;
    double dt = 0.001;
    int n_molecules = 500;
    int n_steps_per_temp = 500;
    
    std::vector<double> temperatures = {200, 250, 273, 300, 323, 350, 373, 400};
    std::vector<double> order_parameters;
    
    for (double temp : temperatures) {
        std::cout << "Simulating at T = " << temp << " K...\n";
        
        MolecularDynamicsEngine engine(box_size, temp, dt);
        engine.initializeWaterMolecules(n_molecules);
        engine.initializeCoherenceDomains(1.0);
        
        // Equilibration
        for (int step = 0; step < n_steps_per_temp; ++step) {
            engine.step();
        }
        
        // Measure order parameter
        double order = engine.computeOrderParameter();
        order_parameters.push_back(order);
        
        std::cout << "  Order parameter: " << order << "\n";
    }
    
    // Save phase transition data
    std::ofstream file("Data/phase_transition.txt");
    file << "Temperature(K) OrderParameter\n";
    for (size_t i = 0; i < temperatures.size(); ++i) {
        file << temperatures[i] << " " << order_parameters[i] << "\n";
    }
    file.close();
    
    std::cout << "\nPhase transition data saved to Data/phase_transition.txt\n";
}

void showMenu() {
    std::cout << "\nSelect simulation type:\n";
    std::cout << "1. Basic QCD simulation\n";
    std::cout << "2. Coherence analysis\n";
    std::cout << "3. FDTD electromagnetic simulation\n";
    std::cout << "4. Phase transition study\n";
    std::cout << "5. Run all simulations\n";
    std::cout << "0. Exit\n";
    std::cout << "Choice: ";
}

int main(int argc, char* argv[]) {
    printHeader();
    
    int choice = 0;
    
    if (argc > 1) {
        // Command line mode
        choice = std::atoi(argv[1]);
    } else {
        // Interactive mode
        showMenu();
        std::cin >> choice;
    }
    
    try {
        switch (choice) {
            case 1:
                runBasicSimulation();
                break;
            case 2:
                runCoherenceAnalysis();
                break;
            case 3:
                runFDTDSimulation();
                break;
            case 4:
                runPhaseTransitionStudy();
                break;
            case 5:
                runBasicSimulation();
                runCoherenceAnalysis();
                runFDTDSimulation();
                runPhaseTransitionStudy();
                break;
            case 0:
                std::cout << "Exiting...\n";
                break;
            default:
                std::cout << "Invalid choice. Running basic simulation...\n";
                runBasicSimulation();
        }
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    
    std::cout << "\nSimulation completed successfully!\n";
    return 0;
}