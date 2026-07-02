# 🎯 Guida Rapida per Visual Studio Code

## 📦 Setup Completo in 5 Minuti

### 1. Apri il Progetto
```bash
cd QCD_Simulation
code .
```

### 2. Installa le Estensioni Necessarie
Quando apri il progetto, VS Code suggerirà automaticamente di installare:
- **C/C++** (Microsoft)
- **CMake Tools** (Microsoft)
- **Python** (Microsoft)

Oppure installale manualmente dal Marketplace.

### 3. Configura CMake
- Premi `Ctrl+Shift+P`
- Digita: `CMake: Configure`
- Seleziona il kit: `GCC` (su Linux) o `Clang` (su macOS)
- Seleziona variant: `Release`

### 4. Compila il Progetto
- Premi `Ctrl+Shift+P`
- Digita: `CMake: Build`
- Oppure usa la status bar: Build ▶

### 5. Esegui il Programma
- Premi `Ctrl+Shift+P`
- Digita: `Tasks: Run Task`
- Seleziona: `Run QCD Simulation`

## 🚀 Task Configurati

Ho configurato i seguenti task in `.vscode/tasks.json`:

| Task | Descrizione |
|------|-------------|
| `CMake: Configure` | Configura CMake |
| `CMake: Build` | Compila il progetto |
| `CMake: Clean` | Pulisce i file di build |
| `Run QCD Simulation` | Esegue la simulazione base |
| `Python: Analyze Coherence` | Analizza i dati con Python |

## 🐛 Debug Configurato

Ho configurato le seguenti configurazioni di debug in `.vscode/launch.json`:

| Configurazione | Descrizione |
|----------------|-------------|
| `Debug QCD Simulation` | Debug del programma C++ |
| `Python: Analyze Coherence` | Debug dello script Python |
| `Python: Coherence Prototyping` | Debug del prototipatore |

## 📊 IntelliSense Configurato

Il file `.vscode/c_cpp_properties.json` include:
- Path di include corretti per Eigen3, Boost, FFTW
- Standard C++17
- Configurazioni per Linux, macOS, Windows

## 🎨 Scorciatoie da Tastiera

| Comando | Scorciatoia |
|---------|-------------|
| Configura CMake | `Ctrl+Shift+P` → `CMake: Configure` |
| Compila | `Ctrl+Shift+P` → `CMake: Build` |
| Esegui | `Ctrl+Shift+P` → `Tasks: Run Task` |
| Debug | `F5` |
| Stop Debug | `Shift+F5` |

## 🔧 Risoluzione Problemi

### "CMake Tools not found"
Installa l'estensione "CMake Tools" dal Marketplace VS Code.

### "Kit not found"
- Assicurati che GCC/Clang sia installato
- Riavvia VS Code
- Configura manualmente: `CMake: Scan for Kits`

### "IntelliSense not working"
- Controlla `.vscode/c_cpp_properties.json`
- Assicurati che i path di include siano corretti
- Ricarica la finestra: `Ctrl+Shift+P` → `Developer: Reload Window`

### "Python extension not found"
Installa l'estensione "Python" dal Marketplace VS Code.

## 📁 Struttura dei File di Configurazione

```
.vscode/
├── settings.json          # Configurazione generale
├── tasks.json             # Task di compilazione
├── launch.json            # Configurazione debug
└── c_cpp_properties.json  # IntelliSense C++
```

## 💡 Suggerimenti

1. **Usa la Status Bar**: La status bar di CMake Tools mostra lo stato e permette azioni rapide
2. **Attiva Auto-Scrol**: Nel terminale per vedere l'output in tempo reale
3. **Usa Split Terminal**: Per vedere contemporaneamente output e debug
4. **Configura Problems Tab**: Per vedere errori e warning in tempo reale

## 🎯 Prossimi Passi

1. **Esplora il codice**: Usa `F12` per andare alle definizioni
2. **Modifica i parametri**: Cambia `n_molecules`, `temperature` in `main.cpp`
3. **Aggiungi breakpoint**: Clicca sul numero di riga per aggiungere breakpoint
4. **Analisi Python**: Prova gli script in `AnalysisScripts/`

## 📚 Risorse Aggiuntive

- [VS Code C++ Documentation](https://code.visualstudio.com/docs/languages/cpp)
- [CMake Tools Documentation](https://vector-of-bool.github.io/docs/vscode-cmake-tools/)
- [Python in VS Code](https://code.visualstudio.com/docs/python/python-tutorial)

---

**Progetto compilato con successo!** ✅
Il programma funziona correttamente in VS Code.