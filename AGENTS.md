# Agent Configuration - QCD Simulation Project

Informazioni specifiche per agenti che lavorano su questo progetto.

## 🏗️ Architettura del Progetto

### Stack Tecnologico
- **Linguaggio principale**: C++17 (motore di simulazione)
- **Linguaggio secondario**: Python 3.8+ (analisi e visualizzazione)
- **Build system**: CMake 3.15+
- **Gestione dipendenze**: vcpkg (Windows), apt/brew (Linux/macOS)

### Librerie Chiave C++
- **Eigen3**: Algebra lineare (header-only)
- **Boost**: Strutture dati, algoritmi, ODE integration
- **FFTW3**: Trasformate Fourier
- **OpenMP**: Parallelizzazione (opzionale ma raccomandato)

### Librerie Chiave Python
- **NumPy/SciPy**: Calcolo numerico
- **Matplotlib/Plotly**: Visualizzazione
- **Scikit-learn**: Machine learning
- **MDAnalysis**: Analisi trajectory molecolare
- **NetworkX**: Analisi di rete

## 📁 Convenzioni del Progetto

### Organizzazione File
- `CoreEngine/`: Codice C++ compilato
- `AnalysisScripts/`: Script Python
- `Data/`: Dati generati (non versionato)
- `Include/`: Header condivisi (se necessario)
- `Visualizers/`: Plugin visualizzazione (da implementare)

### Naming Conventions
- **C++**: `CamelCase` per classi, `snake_case` per funzioni/membri
- **Python**: `snake_case` per tutto
- **File**: `snake_case` per implementazione, `CamelCase` per header C++

### Git Ignore
Aggiungere a `.gitignore`:
```
build/
*.o
*.so
*.dll
*.exe
Data/
*.pyc
__pycache__/
.vscode/
.idea/
```

## 🔧 Comandi di Build e Verifica

### Compilazione
```bash
mkdir build && cd build
cmake ..
cmake --build . --config Release
```

### Test (da implementare)
```bash
# Unit test C++
cd build
ctest

# Test Python
python -m pytest Tests/
```

### Linting
```bash
# C++ (clang-tidy)
clang-tidy CoreEngine/*.cpp -- -I./Include

# Python (pylint)
pylint AnalysisScripts/*.py
```

## 🧪 Pattern di Sviluppo

### Aggiunta di Nuova Funzionalità C++
1. Aggiungi dichiarazione in `CoreEngine/*.h`
2. Implementa in `CoreEngine/*.cpp`
3. Aggiungi test in `Tests/` (se esistono)
4. Aggiungi esempi in `main.cpp`
5. Aggiorna documentazione

### Aggiunta di Nuovo Script Python
1. Crea file in `AnalysisScripts/`
2. Aggiungi shebang `#!/usr/bin/env python3`
3. Segui pattern esistente (classe + main)
4. Aggiungi docstring completa
5. Aggiorna `requirements.txt` se necessario

### Modifica Struttura Dati
1. Verifica compatibilità con C++ e Python
2. Aggiorna funzioni di I/O
3. Testa con dati di esempio
4. Aggiorna formattatori file

## 🐛 Troubleshooting Comune

### Linking Errors C++
- Verifica che tutte le librerie siano trovate da CMake
- Controlla ordine delle librerie in `target_link_libraries`
- Usa `VERBOSE=1 make` per vedere comandi completi

### Import Errors Python
- Verifica `PYTHONPATH`
- Installa con `pip install -e .` per sviluppo
- Controlla conflitti di versione

### Performance Issues
- C++: Usa Release mode, abilita OpenMP
- Python: Usa `numba`, riduci allocazioni
- Profila con `gprof` (C++) o `cProfile` (Python)

## 📊 Metriche di Qualità

### Code Coverage (Obiettivo)
- C++: >80% (funzioni critiche)
- Python: >90%

### Performance Targets
- Simulazione 1000 molecole: <1 secondo per 1000 step (C++)
- Analisi Python: <10 secondi per dataset tipico

### Documentation
- Ogni funzione pubblica: docstring
- Classi complesse: documentazione separata
- Esempi: almeno uno per ogni feature principale

## 🔌 Integrazioni Esterne

### GROMACS/LAMMPS
- File supportati: .gro, .pdb, .xtc, .trr, .dcd
- Script: `md_trajectory_analysis.py`
- Output: Compatibile con analizzatore C++

### Visual Studio
- Configurazione: CMake nativo
- Debugger: Supporto completo
- Intellisense: Configurato tramite CMake

### Jupyter Notebooks
- Posizione: `Notebooks/` (da creare)
- Utilizzo: Prototipazione rapida, educazione
- Conversione: Script Python esportabili

## 🚀 Deployment

### Release Build
```bash
cmake -DCMAKE_BUILD_TYPE=Release ..
cmake --build . --config Release
```

### Packaging
- Windows: Installer con NSIS
- Linux: Package .deb/.rpm
- macOS: .app bundle con py2app

### Distribuzione
- Binari: GitHub Releases
- Python: PyPI
- Docker: Docker Hub (da implementare)

## 📈 Roadmap Futura

### Short Term
- [ ] Implementare unit test completi
- [ ] Aggiungere Jupyter notebooks
- [ ] Migliorare documentazione API
- [ ] Ottimizzare performance Python

### Medium Term
- [ ] Supporto GPU (CUDA/OpenCL)
- [ ] Interfaccia GUI
- [ ] Integrazione con database
- [ ] Pipeline CI/CD

### Long Term
- [ ] Machine learning integrato
- [ ] Real-time visualization
- [ ] Cloud computing support
- [ ] Web interface

## 📞 Contatto e Supporto

Per problemi specifici del progetto:
1. Controlla `QUICKSTART.md` per problemi comuni
2. Cerca in `README.md` per documentazione
3. Controlla issues GitHub esistenti
4. Crea nuovo issue con tag appropriato

## 🔐 Security Notes

- Non commitare chiavi API o credenziali
- Sanitizza input da file esterni
- Usa versioni pinned delle dipendenze
- Verifica vulnerabilità regolarmente

---

**Ultimo aggiornamento**: 2026-07-02