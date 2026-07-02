# Guida Rapida - QCD Simulation

## 🚀 Avvio Veloce (5 minuti)

### 1. Verifica delle Dipendenze

#### C++
```bash
# Verifica CMake
cmake --version  # Dovrebbe essere >= 3.15

# Verifica compilatore
g++ --version    # O cl.exe su Windows
```

#### Python
```bash
python --version  # Dovrebbe essere >= 3.8
pip --version
```

### 2. Installazione Rapida

#### Linux/macOS
```bash
# Installa dipendenze di sistema
sudo apt-get install cmake build-essential libeigen3-dev libboost-all-dev libfftw3-dev

# Installa dipendenze Python
pip install numpy scipy matplotlib plotly scikit-learn networkx

# Compila il progetto
cd QCD_Simulation
mkdir build && cd build
cmake ..
make -j$(nproc)
```

#### Windows (Visual Studio)
```bash
# Usa vcpkg per le dipendenze
vcpkg install eigen3:x64-windows boost:x64-windows fftw3:x64-windows

# Compila con CMake
cd QCD_Simulation
mkdir build && cd build
cmake .. -DCMAKE_TOOLCHAIN_FILE=[vcpkg]/scripts/buildsystems/vcpkg.cmake -G "Visual Studio 17 2022"
cmake --build . --config Release
```

### 3. Prima Simulazione

```bash
# Esegui la simulazione base
./QCD_Simulation 1

# Oppure modalità interattiva
./QCD_Simulation
# Seleziona "1" per simulazione base
```

### 4. Analisi dei Risultati

```bash
# Analizza i dati generati
cd ../AnalysisScripts
python analyze_coherence.py ../Data/analysis_data.txt my_analysis
```

Questo genererà:
- `my_analysis_molecules_3d.png` - Visualizzazione 3D molecole
- `my_analysis_phase_dist.png` - Distribuzione delle fasi
- `my_analysis_spatial_corr.png` - Correlazione spaziale
- `my_analysis_domains.png` - Domini di coerenza
- `my_analysis_report.txt` - Report riepilogativo

## 📊 Cosa Osservare

### Parametro d'Ordine
- **Valore ~0**: Sistema disordinato (fase incoerente)
- **Valore ~1**: Sistema completamente coerente
- **Transizione**: Cambiamenti drastici indicano transizioni di fase

### Domini di Coerenza
- **Dimensione**: Tipicamente 10-100 molecole per dominio
- **Forma**: Spesso sferici o ellissoidali
- **Stabilità**: Possono persistere per tempi lunghi

### Correlazione Spaziale
- **Corte distanze**: Alta correlazione (legami idrogeno)
- **Lunghe distanze**: Decadimento indica raggio di coerenza
- **Oscillazioni**: Possibili strutture periodiche

## 🔧 Risoluzione Problemi

### Errore: "Eigen3 not found"
```bash
# Linux
sudo apt-get install libeigen3-dev

# macOS
brew install eigen

# Windows (vcpkg)
vcpkg install eigen3:x64-windows
```

### Errore: "Boost not found"
```bash
# Linux
sudo apt-get install libboost-all-dev

# macOS
brew install boost

# Windows (vcpkg)
vcpkg install boost:x64-windows
```

### Errore: "FFTW not found"
```bash
# Linux
sudo apt-get install libfftw3-dev

# macOS
brew install fftw

# Windows (vcpkg)
vcpkg install fftw3:x64-windows
```

### Errore Python: "Module not found"
```bash
pip install -r requirements.txt
```

## 🎯 Prossimi Passi

1. **Esplora i parametri**: Modifica `box_size`, `temperature`, `n_molecules` in `main.cpp`
2. **Analisi temporale**: Esegui simulazioni a diverse temperature
3. **Visualizzazione interattiva**: Usa Plotly per esplorare i dati 3D
4. **Machine Learning**: Prova `coherence_prototyping.py` per clustering avanzato
5. **Trajectory MD**: Usa `md_trajectory_analysis.py` con dati GROMACS/LAMMPS

## 📚 Risorse Aggiuntive

- **README.md**: Documentazione completa
- **CoreEngine/*.h**: Documentazione API inline
- **AnalysisScripts/*.py**: Esempi e documentazione Python

## 💡 Suggerimenti per la Performance

### C++
- Usa modalità Release: `cmake -DCMAKE_BUILD_TYPE=Release`
- Abilita OpenMP per parallelizzazione
- Riduci il numero di molecole per test rapidi

### Python
- Usa `numba` per accelerare loop critici
- Riduci la risoluzione delle visualizzazioni
- Usa subset dei dati per esplorazione iniziale

## 🐛 Debug

### Attiva Verbosity C++
```cpp
// In main.cpp, aggiungi prima della simulazione
std::cout << "Debug mode enabled\n";
```

### Debug Python
```python
# Aggiungi agli script Python
import logging
logging.basicConfig(level=logging.DEBUG)
```

---

**Tempo totale stimato**: 5-10 minuti per la prima simulazione completa!