# QCD Simulation - Quantum Coherence Domains in Biological Water

Simulazione computazionale per lo studio della Dinamica dei Domini di Coerenza Elettrodinamica (QCD) nell'acqua biologica, basata sui lavori di Del Giudice, Preparata e Vitiello.

## 📋 Indice

- [Descrizione](#descrizione)
- [Caratteristiche](#caratteristiche)
- [Dipendenze](#dipendenze)
- [Installazione](#installazione)
- [Utilizzo](#utilizzo)
- [Struttura del Progetto](#struttura-del-progetto)
- [Esempi](#esemmpi)
- [Riferimenti Scientifici](#riferimenti-scientifici)

## 🎯 Descrizione

Questo progetto implementa simulazioni di Dinamica Molecolare per studiare i domini di coerenza elettrodinamica nell'acqua biologica. La teoria QCD propone che l'acqua nei sistemi biologici contenga regioni coerenti in cui le molecole oscillano in fase con un campo elettromagnetico auto-sostenuto.

Il progetto include:

- **Motore C++ ad alte prestazioni** per simulazioni MD con librerie scientifiche
- **Analizzatore di coerenza** per calcolare parametri d'ordine e correlazioni
- **Simulazione FDTD** per campi elettromagnetici
- **Script Python** per analisi e visualizzazione dei dati
- **Integrazione con GROMACS/LAMMPS** per analisi di trajectory standard

## ✨ Caratteristiche

### Motore C++ (CoreEngine)
- **Dinamica Molecolare**: Integrazione Velocity Verlet con potenziali Lennard-Jones e elettrostatici
- **Coherence Domains**: Rilevamento e analisi di domini di coerenza
- **Analisi di Fase**: Calcolo del parametro d'ordine globale e locale
- **FDTD Simulation**: Metodo Finite-Difference Time-Domain per campi EM
- **OpenMP Support**: Parallelizzazione per performance ottimizzate

### Librerie Scientifiche
- **Eigen3**: Algebra lineare ad alte prestazioni
- **Boost**: Strutture dati complesse e algoritmi
- **FFTW**: Trasformate di Fourier veloci
- **Boost.Numeric.Odeint**: Integrazione di equazioni differenziali

### Script Python (AnalysisScripts)
- **analyze_coherence.py**: Analisi completa dei dati di coerenza
- **coherence_prototyping.py**: Prototipazione di modelli con machine learning
- **md_trajectory_analysis.py**: Integrazione con GROMACS/LAMMPS

### Visualizzazione
- **Matplotlib**: Grafici 2D e 3D statici
- **Plotly**: Visualizzazioni interattive
- **Network Analysis**: Analisi topologica delle reti di molecole
- **Machine Learning**: Clustering spettrale e PCA/t-SNE

## 📦 Dipendenze

### C++
- CMake >= 3.15
- C++17 compatible compiler (MSVC, GCC, Clang)
- Eigen3 >= 3.3
- Boost >= 1.65
- FFTW3 >= 3.0
- OpenMP (opzionale ma raccomandato)

### Python
- Python >= 3.8
- NumPy, SciPy, Pandas
- Matplotlib, Plotly, Seaborn
- Scikit-learn
- MDAnalysis (per trajectory GROMACS/LAMMPS)
- NetworkX
- Jupyter (opzionale)

## 🚀 Installazione

### Installazione delle Dipendenze C++

#### Su Ubuntu/Debian
```bash
sudo apt-get update
sudo apt-get install cmake build-essential
sudo apt-get install libeigen3-dev
sudo apt-get install libboost-all-dev
sudo apt-get install libfftw3-dev
```

#### Su Windows con Visual Studio
Usare **vcpkg** per gestire le dipendenze:

```bash
# Installare vcpkg
git clone https://github.com/Microsoft/vcpkg.git
cd vcpkg
./bootstrap-vcpkg.bat

# Installare le dipendenze
./vcpkg install eigen3:x64-windows
./vcpkg install boost:x64-windows
./vcpkg install fftw3:x64-windows
```

#### Su macOS con Homebrew
```bash
brew install cmake eigen boost fftw
```

### Installazione delle Dipendenze Python
```bash
pip install -r requirements.txt
```

### Compilazione del Progetto

#### Con CMake (Linux/macOS)
```bash
cd QCD_Simulation
mkdir build && cd build
cmake ..
make -j$(nproc)
```

#### Con Visual Studio (Windows)
```bash
cd QCD_Simulation
mkdir build && cd build
cmake .. -G "Visual Studio 17 2022" -A x64
cmake --build . --config Release
```

#### Con vcpkg Integration
```bash
cmake .. -DCMAKE_TOOLCHAIN_FILE=[path-to-vcpkg]/scripts/buildsystems/vcpkg.cmake
```

## 📖 Utilizzo

### Esecuzione della Simulazione C++

#### Modalità Interattiva
```bash
./QCD_Simulation
```
Seleziona il tipo di simulazione dal menu interattivo.

#### Modalità Command Line
```bash
# Simulazione base
./QCD_Simulation 1

# Analisi di coerenza
./QCD_Simulation 2

# Simulazione FDTD
./QCD_Simulation 3

# Studio transizioni di fase
./QCD_Simulation 4

# Tutte le simulazioni
./QCD_Simulation 5
```

### Analisi dei Dati con Python

#### Analisi di Coerenza
```bash
python AnalysisScripts/analyze_coherence.py Data/analysis_data.txt output_prefix
```

Questo script genera:
- Grafici 3D delle molecole colorate per fase
- Distribuzione delle fasi
- Correlazione spaziale
- Spettro di potenza
- Visualizzazione dei domini di coerenza
- Report testuale riepilogativo

#### Prototipazione di Modelli
```bash
python AnalysisScripts/coherence_prototyping.py [n_molecole]
```

#### Analisi Trajectory MD
```bash
python AnalysisScripts/md_trajectory_analysis.py topology.gro trajectory.xtc
```

## 📁 Struttura del Progetto

```
QCD_Simulation/
├── CMakeLists.txt              # Configurazione CMake
├── vcpkg.json                  # Dipendenze vcpkg
├── requirements.txt            # Dipendenze Python
├── README.md                   # Questo file
│
├── CoreEngine/                 # Motore C++
│   ├── MolecularDynamics.h     # Header dinamica molecolare
│   ├── MolecularDynamics.cpp   # Implementazione MD
│   ├── CoherenceAnalyzer.h     # Header analizzatore coerenza
│   ├── CoherenceAnalyzer.cpp   # Implementazione analizzatore
│   └── main.cpp                # Entry point
│
├── AnalysisScripts/            # Script Python
│   ├── analyze_coherence.py    # Analisi coerenza
│   ├── coherence_prototyping.py # Prototipazione modelli
│   └── md_trajectory_analysis.py # Analisi trajectory MD
│
├── Data/                       # Directory per dati
│   ├── trajectory_final.txt    # Output trajectory
│   ├── coherence_final.txt     # Dati coerenza
│   └── analysis_data.txt       # Dati per Python
│
└── Visualizers/                # Plugin visualizzazione (da implementare)
```

## 💡 Esempi

### Esempio 1: Simulazione Base

```cpp
#include "MolecularDynamics.h"

using namespace QCD;

int main() {
    // Parametri simulazione
    double box_size = 5.0; // nm
    double temperature = 300.0; // K
    double dt = 0.001; // ps
    int n_molecules = 1000;
    
    // Creazione motore
    MolecularDynamicsEngine engine(box_size, temperature, dt);
    
    // Inizializzazione
    engine.initializeWaterMolecules(n_molecules);
    engine.initializeCoherenceDomains(1.0);
    engine.initializeElectromagneticField(32);
    
    // Esecuzione
    for (int step = 0; step < 1000; ++step) {
        engine.step();
        
        if (step % 100 == 0) {
            double order = engine.computeOrderParameter();
            std::cout << "Step " << step << " | Order: " << order << "\n";
        }
    }
    
    // Salvataggio
    engine.saveTrajectory("trajectory.txt");
    engine.saveCoherenceData("coherence.txt");
    
    return 0;
}
```

### Esempio 2: Analisi Python

```python
from analyze_coherence import QCDAnalyzer

# Caricamento dati
analyzer = QCDAnalyzer('Data/analysis_data.txt')

# Calcolo parametro d'ordine
order_param = analyzer.compute_order_parameter()
print(f"Parametro d'ordine: {order_param:.4f}")

# Visualizzazione
analyzer.plot_molecules_3d('molecules_3d.png')
analyzer.plot_phase_distribution('phase_dist.png')
analyzer.plot_spatial_correlation('spatial_corr.png')

# Rilevamento domini
labels = analyzer.detect_coherence_domains(eps=0.5, min_samples=3)
analyzer.plot_coherence_domains('domains.png')

# Report
analyzer.generate_report('analysis_report.txt')
```

### Esempio 3: Studio Transizioni di Fase

```python
from coherence_prototyping import CoherenceModel

# Creazione modello
model = CoherenceModel(n_molecules=500, box_size=10.0, temperature=300)

# Analisi transizione
coupling_range = np.linspace(0, 5, 50)
order_params = model.phase_transition_analysis(coupling_range)

# Visualizzazione
import matplotlib.pyplot as plt
plt.plot(coupling_range, order_params)
plt.xlabel('Forza di accoppiamento (K)')
plt.ylabel('Parametro d\'ordine')
plt.title('Transizione di Fase QCD')
plt.savefig('phase_transition.png')
```

## 🔬 Riferimenti Scientifici

1. **Del Giudice E., Preparata G., Vitiello G.** - "Water as a free-electric dipole laser", *Physical Review Letters*, 1988, 61(9):1085-1088.

2. **Arani R., Bono I., Del Giudice E., Preparata G.** - "QED coherence and the thermodynamics of water", *International Journal of Modern Physics B*, 1995, 09(15):1813-1841.

3. **Bono I., Del Giudice E., Gamberale L., Henry M.** - "Emergence of the coherent structure of liquid water", *Water*, 2012, 4(3):510-532.

4. **Pollack G.H.** - "The Fourth Phase of Water: Beyond Solid, Liquid, and Vapor", Ebner & Sons, 2013.

5. **Zheng J.M., Chin W.C., Khijniak E., Pollack G.H.** - "Surfaces and interfacial water: Evidence that hydrophilic surfaces have long-range impact", *Colloids and Surfaces B*, 2006.

## 🤝 Contributi

Contributi benvenuti! Si prega di:
1. Fare fork del progetto
2. Creare un branch per la feature (`git checkout -b feature/AmazingFeature`)
3. Commit delle modifiche (`git commit -m 'Add some AmazingFeature'`)
4. Push al branch (`git push origin feature/AmazingFeature`)
5. Aprire una Pull Request

## 📄 Licenza

Questo progetto è rilasciato sotto licenza MIT - vedere il file LICENSE per dettagli.

## 📧 Contatto

Per domande o suggerimenti, contattare:
- Email: [your-email@example.com]
- Issues: [GitHub Issues]

## 🙏 Riconoscimenti

- Teoria QCD: Emilio Del Giudice, Giuliano Preparata, Giuseppe Vitiello
- Fourth Phase Water: Gerald Pollack
- Librerie: Eigen, Boost, FFTW, MDAnalysis communities

---

**Nota**: Questo progetto è a scopo di ricerca e educazione. I risultati delle simulazioni dovrebbero essere validati con dati sperimentali.