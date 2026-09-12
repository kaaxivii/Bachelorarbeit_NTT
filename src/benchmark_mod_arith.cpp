//benchmark_mod_arith
#include "mod_arith_naive.h"
#include "mod_arith_montgomery.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

// vergleich von mod_arith_naive und mod_arith_montgomery - ab wann lohnt sich der
// mehraufwand von der vor- und nachberechnung bei montgomery überhaupt? eine "kette" =
// N modulare multiplikationen hintereinander mit denselben (zyklisch rotierenden)
// operanden, N ist der untersuchte parameter (x-achse in der auswertung); die drei
// varianten unterscheiden sich nur darin WIE diese kette berechnet wird (siehe die drei
// make_..._chain()-funktionen). messschema is konsistent zu ntt_overview.cpp/
// dilithium_calls.cpp: erst warmup (ungemessene ketten), dann kalibrierung (eine kette
// messen -> calls_per_batch abschätzen, sicherheitsnetz max_single_call_ns NUR hier),
// dann die eigentliche messung mit fester batch_repetitions ohne netz mehr. warum hier
// (anders als in ntt_calls_overview.cpp) die batch-größe dynamisch angepasst wird und
// nicht N selbst als batch-größe fest steht: bei kleinem N (z.b. N=1) dauert ne einzelne
// kette nur wenige nanosekunden - das liegt unterhalb der auflösung der uhr. deshalb
// müssen mehrere ketten in einem zeitfenster gebündelt werden (calls_per_batch), sonst
// sieht man nur messrauschen. N selbst bleibt dabei unverändert, calls_per_batch
// bestimmt nur wie oft die (immer gleich lange) kette innerhalb eines batches
// wiederholt wird.

using Clock = std::chrono::steady_clock;

// müllheimer-variable, gegen dead code elimination durch den compiler
namespace {
volatile Coeff sink = 0;
}

// assembly barrier, sonst optimiert der compiler den call im batch weg oder um
inline void memory_barrier() {
    asm volatile("" : : : "memory");
}

// statistik: mittelwert, median, standardabweichung
struct Stats {
    double mean;
    double median;
    double stddev;
};

Stats compute_stats(std::vector<double> values) {
    Stats s{};
    const size_t n = values.size();

    // mittelwert
    const double sum = std::accumulate(values.begin(), values.end(), 0.0);
    s.mean = sum / static_cast<double>(n);

    // median brauch sortierte werte
    std::ranges::sort(values);
    if (n % 2 == 0) {
        s.median = (values[n / 2 - 1] + values[n / 2]) / 2.0;
    } else {
        s.median = values[n / 2];
    }

    // standardabweichung über summe der quadrierten abweichungen vom mittelwert
    double sq_sum = 0.0;
    for (double v : values) {
        const double diff = v - s.mean;
        sq_sum += diff * diff;
    }
    s.stddev = std::sqrt(sq_sum / static_cast<double>(n));

    return s;
}

// eine ChainCall führt GENAU EINE kette aus (N multiplikationen + je nach variante
// konvertierungskosten) und gibt das endergebnis zurück - nur für den sink (gegen
// wegoptimieren), der wert selbst interessiert inhaltlich nich
using ChainCall = std::function<Coeff()>;

// führt "call" genau "reps" mal hintereinander aus, gibt die GESAMTZEIT des batches
// zurück (nicht pro kette!), in nanosekunden. anders als in ntt_overview.cpp/
// dilithium_calls.cpp OHNE pool-rotation hier, weil die rotation durch die operanden
// schon innerhalb jeder einzelnen kette passiert (siehe make_..._chain() unten)
double time_batch_ns(const ChainCall& call, int reps) {
    const auto start = Clock::now();
    for (int i = 0; i < reps; ++i) {
        memory_barrier(); // verhindert wiederverwendung vom ergebnis aus der vorherigen kette
        sink = call();
    }
    const auto end = Clock::now();
    return std::chrono::duration<double, std::nano>(end - start).count();
}

// phase 1: warmup. führt warmup_calls ungemessene ketten aus
void warmup(const ChainCall& call, int warmup_calls) {
    for (int i = 0; i < warmup_calls; ++i) {
        sink = call();
    }
}

// ergebnis der kalibrierung: entweder ein zeit-schätzwert für EINE kette, oder die
// info dass wir diese messzelle lieber überspringen
struct CalibrationResult {
    bool skip;
    double single_call_ns;
};

// phase 2: kalibrierung. schätzt wie lange EINE kette dauert und bricht früzeitig ab
// falls schon die allererste kette länger als max_single_call_ns braucht. das
// sicherheitsnetz gilt NUR hier, die anschließende messung (phase 3) hat bewusst
// keins mehr
CalibrationResult calibrate(const ChainCall& call, double max_single_call_ns) {
    const double t1 = time_batch_ns(call, 1);
    if (t1 > max_single_call_ns) {
        return {true, t1};
    }
    // erste kette verdächtig schnell -> noch paar extra-messungen für stabileren wert
    if (t1 < max_single_call_ns / 20.0) {
        constexpr int extra_probes = 4;
        const double t_extra = time_batch_ns(call, extra_probes);
        const double estimate = (t1 + t_extra) / (1 + extra_probes);
        return {false, estimate};
    }
    return {false, t1};
}

// ergebnis einer einzelnen messzelle (z.b. "naiv, N=100"): entweder übersprungen,
// oder stats + die dabei tatsächlich verwendete calls_per_batch
struct MeasurementResult {
    bool skip;
    double single_call_estimate_ns; // auch bei skip==true gefüllt, für die meldung
    Stats stats;
    int calls_per_batch;
};

// führt phase 1 (warmup), phase 2 (kalibrierung -> calls_per_batch) und phase 3
// (messung mit fester batch_repetitions) für eine einzelne ChainCall aus
MeasurementResult measure_chain(const ChainCall& call, int warmup_calls,
                                 double target_batch_ns, int batch_repetitions,
                                 int max_calls_per_batch, double max_single_call_ns) {
    // phase 1: warmup, ungemessen
    warmup(call, warmup_calls);

    // phase 2: kalibrierung
    const CalibrationResult cal = calibrate(call, max_single_call_ns);
    if (cal.skip) {
        return MeasurementResult{true, cal.single_call_ns, Stats{}, 0};
    }

    double single_call_ns = cal.single_call_ns;
    if (single_call_ns <= 0.0) single_call_ns = 1.0; // schutz gegen division durch 0

    // so viele ketten brauchen wir pro batch um target_batch_ns zu erreichen, aber
    // nie mehr als max_calls_per_batch
    int calls_per_batch = static_cast<int>(target_batch_ns / single_call_ns);
    calls_per_batch = std::clamp(calls_per_batch, 1, max_calls_per_batch);

    // phase 3: messung - batch_repetitions (feste konstante) frische batches, ohne netz
    std::vector<double> per_call_ns(batch_repetitions);
    for (int r = 0; r < batch_repetitions; ++r) {
        const double total_ns = time_batch_ns(call, calls_per_batch);
        per_call_ns[r] = total_ns / calls_per_batch;
    }

    return MeasurementResult{false, single_call_ns, compute_stats(per_call_ns), calls_per_batch};
}

// schreibt ein MeasurementResult als 4 csv-spalten (mean, median, std,
// calls_per_batch) bzw. "NA,NA,NA,NA" falls übersprungen, und gibt ne statuszeile
// auf std::cout aus
void write_result(std::ofstream& out, const std::string& label, const MeasurementResult& r,
                   double max_single_call_ns) {
    if (r.skip) {
        out << ",NA,NA,NA,NA";
        std::cout << "  " << label << ": UEBERSPRUNGEN (eine einzelne Kette brauchte ~"
                   << (r.single_call_estimate_ns / 1e9) << " s, mehr als das Limit von "
                   << (max_single_call_ns / 1e9) << " s)\n";
        return;
    }
    out << "," << r.stats.mean << "," << r.stats.median << "," << r.stats.stddev << "," << r.calls_per_batch;
    std::cout << "  " << label << ": ~" << r.stats.median << " ns/Kette"
               << " (calls_per_batch=" << r.calls_per_batch << ")\n";
}

// ab hier die drei untersuchten varianten als ChainCall-erzeuger. jede baut aus N
// (kettenlänge), mod und operands (pool an zufallszahlen) eine funktion die GENAU
// EINE kette berechnet

// eine kette von N naiven multiplikationen
ChainCall make_naive_chain(Coeff mod, const std::vector<Coeff>& operands, int N) {
    return [&operands, mod, N]() -> Coeff {
        Coeff acc = operands[0];
        for (int i = 0; i < N; ++i) {
            // durch den pool rotieren statt immer denselben operanden zu nehmen
            const Coeff b = operands[(i + 1) % operands.size()];
            acc = mulmodnaive(acc, b, mod);
        }
        return acc;
    };
}

// volle montgomery-setup-kosten pro kette: n_strike und r2 werden bei jeder kette neu
// berechnet, der komplette pool (K=pool_size, unabhängig von N) wird hin- UND am ende
// wieder zurückkonvertiert - analog zu ner twiddle-tabelle die vor ner ntt-stufe
// komplett vorbereitet und am ende komplett zurückgerechnet wird
ChainCall make_montgomery_chain_with_setup(Coeff mod, const std::vector<Coeff>& operands,
                                            std::vector<Coeff>& operands_bar_buffer, int N) {
    return [&operands, &operands_bar_buffer, mod, N]() -> Coeff {
        // setup: hängt nur vom modulus ab, wird hier trotzdem pro kette neu gemacht
        // weil wir ja GENAU DIESE kosten (den setup-preis) mitmessen wollen
        const Coeff n_strike = getnstrike(mod);
        const Coeff r2       = getr2(mod, n_strike);

        const size_t pool_size = operands.size();

        // hinkonvertierung: immer der komplette pool, unabhängig von N
        for (size_t i = 0; i < pool_size; ++i) {
            operands_bar_buffer[i] = monpro(operands[i], r2, mod, n_strike);
        }

        Coeff acc_bar = operands_bar_buffer[0];
        for (int i = 0; i < N; ++i) {
            const Coeff b_bar = operands_bar_buffer[(i + 1) % pool_size];
            acc_bar = monpro(acc_bar, b_bar, mod, n_strike);
        }

        const Coeff result = monpro(acc_bar, 1, mod, n_strike);

        // rückkonvertierung: symmetrisch zur hinkonvertierung wird der komplette
        // puffer (pool_size = 256 werte) zurückgerechnet, nicht nur der eine
        // kettenwert - sonst wär die messung asymmetrisch zur hinrichtung
        for (size_t i = 0; i < pool_size; ++i) {
            operands_bar_buffer[i] = monpro(operands_bar_buffer[i], 1, mod, n_strike);
        }

        return result;
    };
}

// wie make_naive_chain, aber jede einzelne multiplikation läuft über
// mulmodmontgomery() statt mulmodnaive(). mulmodmontgomery() rechnet bei jedem
// aufruf einzeln in die montgomery-welt rein und wieder raus (4x monpro() pro
// multiplikation) - kein setup vorher nötig weil n_strike/r2 hier von aussen kommen
ChainCall make_montgomery_direct_chain(Coeff mod, Coeff n_strike, Coeff r2,
                                        const std::vector<Coeff>& operands, int N) {
    return [&operands, mod, n_strike, r2, N]() -> Coeff {
        Coeff acc = operands[0];
        for (int i = 0; i < N; ++i) {
            const Coeff b = operands[(i + 1) % operands.size()];
            acc = mulmodmontgomery(acc, b, mod, n_strike, r2);
        }
        return acc;
    };
}


int main(int argc, char** argv) {

    std::string tag = "mod_arith_server_2808"; // kennzeichen fürn dateinamen
    if (argc > 1) tag = argv[1];

    // mod von dilithium, am realistischsten
    constexpr Coeff mod = 8380417;

    // anzahl verschiedener zahlen die im kreis verwendet werden - realistische
    // ntt-twiddle-tabellengröße (z.b. dilithium n=256)
    constexpr std::size_t distinct_ops = 256;

    // messschema-konstanten (konsistent benannt mit ntt_overview.cpp und
    // dilithium_calls.cpp): warmup_calls = phase 1, ungemessene ketten zum
    // aufwärmen. target_batch_ns = phase 2, ziel-gesamtzeit für nen batch, daraus
    // wird calls_per_batch berechnet. max_single_call_ns = sicherheitsnetz, gilt
    // NUR in phase 2. batch_repetitions = phase 3, wie viele frische batches für
    // die statistik gemessen werden, FEST. max_calls_per_batch = deckel nach oben.

    // für schnelle testläufe (laufzeit ca. 1 min):
    // ReSharper disable once CppTooWideScope
    //constexpr int warmup_calls          = 5;           // (anpassen)
    // ReSharper disable once CppTooWideScope
    //constexpr double target_batch_ns    = 2.0e8;       // 0.2 s pro batch (anpassen)
    //constexpr int batch_repetitions     = 10;          // (anpassen)
    // ReSharper disable once CppTooWideScope
    //constexpr int max_calls_per_batch   = 10'000'000;  // (anpassen)
    // ReSharper disable once CppTooWideScope
    //constexpr double max_single_call_ns = 5.0e9;       // 5 sekunden (anpassen)

    // für den richtigen lauf auf dem server (anpassen):
    constexpr int warmup_calls          = 5;
    constexpr double target_batch_ns    = 8.0e9;      // 8 s pro batch
    constexpr int batch_repetitions     = 40;
    constexpr int max_calls_per_batch   = 10'000'000;
    constexpr double max_single_call_ns = 120.0e9;     // 120 sekunden

    // N-werte: fein aufgelöst im kleinen bereich, gröber im großen bereich
    const std::vector<int> Ns = {
        1, 2, 3, 4, 5, 6, 7, 8, 10,
        15, 20, 30, 50, 70, 100,
        150, 200, 300, 500, 700, 1000,
        1500, 2000, 3000, 5000, 7000, 10000,
        20000, 35000, 50000, 75000, 100000,
        200000,400000,600000,800000, 1000000
    };

    // zufallszahlen erzeugen (fester seed damits reproduzierbar bleibt)
    std::mt19937_64 rng(42);
    std::uniform_int_distribution<Coeff> dist(2, mod - 1);
    std::vector<Coeff> operands(distinct_ops);
    for (auto& v : operands) v = dist(rng);

    // montgomery-setup für die "direkt"-variante: n_strike und r2 hängen nur vom
    // modulus ab, kommen hier also von aussen fertig rein
    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    // wiederverwendeter puffer für die montgomery-operanden - wird in den
    // chain-erzeugern per referenz erfasst, damit nich bei jeder kette neuer
    // speicher angefordert wird (das würde die messung verfälschen)
    std::vector<Coeff> operands_bar_buffer(distinct_ops);

    const std::string filename = "benchmark_" + tag + ".csv";
    std::ofstream out(filename);
    out << "N,"
        << "naive_mean_ns,naive_median_ns,naive_std_ns,naive_calls_per_batch,"
        << "montgomery_setup_mean_ns,montgomery_setup_median_ns,montgomery_setup_std_ns,montgomery_setup_calls_per_batch,"
        << "montgomery_direct_mean_ns,montgomery_direct_median_ns,montgomery_direct_std_ns,montgomery_direct_calls_per_batch\n";

    std::cout << "Modulus:      " << mod << "\n";
    std::cout << "batch_repetitions je N: " << batch_repetitions << "\n";
    std::cout << "Starte Messung ueber " << Ns.size() << " verschiedene N-Werte...\n\n";

    // hauptschleife: für jedes N alle drei varianten durchmessen und als eine
    // csv-zeile rausschreiben
    for (const int N : Ns) {
        std::cout << "=== N = " << N << " ===\n";
        out << N;

        const ChainCall naive_call = make_naive_chain(mod, operands, N);
        const MeasurementResult naive_result =
            measure_chain(naive_call, warmup_calls, target_batch_ns, batch_repetitions,
                          max_calls_per_batch, max_single_call_ns);
        write_result(out, "naiv", naive_result, max_single_call_ns);

        const ChainCall montgomery_setup_call =
            make_montgomery_chain_with_setup(mod, operands, operands_bar_buffer, N);
        const MeasurementResult montgomery_setup_result =
            measure_chain(montgomery_setup_call, warmup_calls, target_batch_ns, batch_repetitions,
                          max_calls_per_batch, max_single_call_ns);
        write_result(out, "montgomery+setup", montgomery_setup_result, max_single_call_ns);

        const ChainCall montgomery_direct_call =
            make_montgomery_direct_chain(mod, n_strike, r2, operands, N);
        const MeasurementResult montgomery_direct_result =
            measure_chain(montgomery_direct_call, warmup_calls, target_batch_ns, batch_repetitions,
                          max_calls_per_batch, max_single_call_ns);
        write_result(out, "montgomery_direkt", montgomery_direct_result, max_single_call_ns);

        // kurzer hinweis auf der konsole falls sich montgomery (inkl. setup) hier
        // schon lohnt, nur zur groben orientierung beim mitlesen
        if (!naive_result.skip && !montgomery_setup_result.skip &&
            montgomery_setup_result.stats.median < naive_result.stats.median) {
            std::cout << "  -> Montgomery (inkl. Setup) schneller (am Median gemessen)\n";
        }

        out << "\n";
        std::cout << "\n";
    }

    out.close();
    std::cout << "Fertig! Ergebnisse stehen in: " << filename << "\n";

    return 0;
}