# NTT-Benchmark (Bachelorarbeit)

C++-Implementierungen verschiedener NTT/INTT-Varianten (naiv, Montgomery,
Butterfly, mit/ohne Pretwiddle, In-Place) zur Polynommultiplikation, samt
Benchmarks und MATLAB-Auswertung der Messergebnisse. Teil meiner Bachelorarbeit
in Mathematik am Institut für Theoretische Informatik an der Uni Ulm, eingereicht
am 14.09.2026.

## Projektstruktur

```
BA/
├── include/            Header aller NTT/INTT-Varianten, Modular-Arithmetik, Poly-Typen
├── src/                Implementierungen + ausführbare Programme (siehe unten)
├── tests/              Korrektheitstests aller Methoden (test_all.cpp)
├── matlab_plots/       MATLAB-Skripte zur Auswertung der Benchmark-CSVs
└── CMakeLists.txt
```

## Build

Voraussetzung: CMake ≥ 3.25, C++20-fähiger Compiler.

```bash
mkdir -p cmake-build-release && cd cmake-build-release
cmake -DCMAKE_BUILD_TYPE=Release ..
cmake --build .
```

Erzeugt folgende Targets:

| Target                           | Zweck                                                                             |
|----------------------------------|-----------------------------------------------------------------------------------|
| `ntt_exe`                        | Hauptprogramm / Spielwiese (`Spielwiese.cpp`)                                     |
| `ntt_tests`                      | Korrektheitstests aller NTT/INTT-Varianten (`tests/test_all.cpp`)                 |
| `benchmark_overview_all`         | Gesamtübersicht: Laufzeiten + Setup-Kosten aller 9 Methoden über verschiedene `n` |
| `benchmark_mod_arith`            | Laufzeitvergleich naive vs. Montgomery-Modulararithmetik                          |
| `benchmark_pretwiddle_amortized` | Amortisierung der Pretwiddle-Setup-Kosten über wiederholte NTT/INTT-Aufrufe       |

Jeder Benchmark schreibt eine CSV-Datei (`benchmark_<tag>.csv`) ins Arbeitsverzeichnis;
der Tag lässt sich optional als Kommandozeilenargument überschreiben, z. B.:

```bash
./benchmark_overview_all mein_testlauf
```

Die CSV landet im **aktuellen Arbeitsverzeichnis** des Programms – beim Ausführen
über CLion ist das standardmäßig `cmake-build-debug/` bzw. `cmake-build-release/`.
Für die MATLAB-Auswertung die CSV von dort manuell an den in den `.m`-Skripten
erwarteten Ort kopieren (siehe unten).

## MATLAB-Auswertung

In `matlab_plots/` liegen 6 Skripte. Vier davon lesen dieselbe CSV von
`benchmark_overview_all` und werten sie auf unterschiedliche Weise aus,
die anderen beiden haben jeweils ihre eigene CSV:

| Skript                                               | Quelle                           | Zeigt                                                                                 |
|------------------------------------------------------|----------------------------------|---------------------------------------------------------------------------------------|
| `plotmaker_benchmark_ntt_intt_overview.m`            | `benchmark_overview_all`         | NTT/INTT-Laufzeit (kalt, rekonstruiert), alle Methoden, log-log                       |
| `plotmaker_benchmark_ntt_intt_overview_calls.m`      | `benchmark_overview_all`         | Break-Even NTT-Multiplikation vs. naive Multiplikation, abhängig von Wiederholungen   |
| `plotmaker_benchmark_dilithium_calls.m`              | `benchmark_overview_all`         | Gesamtkosten pro Methode für Dilithium-Szenarien (KeyGen/Sign/Verify), Balkendiagramm |
| `plotmaker_benchmark_dilithium_calls_amortization.m` | `benchmark_overview_all`         | Amortisierung der Setup-Kosten über Anzahl Signaturen                                 |
| `plotmaker_benchmark_pretwiddle_amortized.m`         | `benchmark_pretwiddle_amortized` | Break-Even der Pretwiddle-Tabelle, linear + log-log                                   |
| `plotmaker_benchmark_mod_arith.m`                    | `benchmark_mod_arith`            | naiv vs. Montgomery (mit/ohne Setup)                                                  |

**Wichtig:** Die CSV-Pfade sind aktuell fest auf `/MATLAB Drive/BA_Server_Kommunikation/...`
verdrahtet (MATLAB-Online-Pfad). Beim Wechsel der Umgebung oder bei neuen
Messläufen die `dateien{...}.datei`-Einträge am Anfang jedes Skripts anpassen,
bzw. neue Mess-CSVs nach `matlab_plots/` bzw. an den entsprechenden Pfad legen.