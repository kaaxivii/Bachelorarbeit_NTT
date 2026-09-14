//benchmark_pretwiddle_amortized
#include "getter_functions.h"
#include "poly_types.h"
#include "mod_arith_naive.h"
#include "mod_arith_montgomery.h"
#include "INTT_psi_butterfly_montgomery_inplace.h"
#include "INTT_psi_butterfly_montgomery_inplace_pretwiddle.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

// hier gehts drum ob sich der einmalige aufbau der twiddle-tabelle beim pretwiddle-trick
// überhaupt lohnt (inplace variante). drei varianten werden verglichen: "kalt" (tabelle wird
// bei jedem einzelnen aufruf neu gebaut, genau das was die anderen benchmark dateien eh schon
// machen), "warm" (tabelle + n_strike/r2/psi_bar einmal vor ner ganzen kette gebaut und dann
// wiederverwendet, so wie mans in ner echten anwendung mit festem n und q machen würde, z.b.
// dilithium) und "ohne" als referenz ganz ohne pretwiddle. untersuchter parameter ist NICHT n
// (n bleibt fest, sieh dilithium_calls.cpp) sondern N = wie oft hintereinander (i)ntt
// aufgerufen wird bevor neu kalibriert wird - selbe grundidee wie in benchmark_mod_arith.cpp,
// nur is da ne kette N modulare multiplikationen und hier N ganze ntt/intt aufrufe. messschema:
// erst warmup (ungemessene ketten), dann kalibrierung (eine kette messen um calls_per_batch
// abzuschätzen, sicherheitsnetz max_single_call_ns gilt NUR hier), dann die eigentliche messung
// mit fester batch_repetitions ohne netz mehr. pool aus zufälligen polynomen statt nem festen
// festen polynom, sonst wär alles im cache und die messung zu optimistisch.

using Clock = std::chrono::steady_clock;

// müllheimer-variable, sonst frisst der compiler die ganzen aufrufe als dead code weg
namespace {
volatile Coeff sink = 0;
}

// assembly barrier - verhindert dass der compiler den call im batch wegoptimiert oder umsortiert
inline void memory_barrier() {
    asm volatile("" : : : "memory");
}

// bitreverse_permute in INTT_psi_butterfly_montgomery_inplace_pretwiddle.cpp ist "static"
// (nur innerhalb der einen translation unit sichtbar), von hier aus also nicht aufrufbar.
// deshalb als exakte kopie dupliziert, ebenfalls in nem anonymen namespace (=static), damit
// es keine namenskollision mit dem original gibt.
namespace {
void bitreverse_permute_local(Poly& arr, std::size_t n) {
    // log2(n) bestimmen, brauch ich für die bit-breite der indizes
    std::size_t log2n = 0;
    while ((std::size_t{1} << log2n) < n) {
        ++log2n;
    }
    for (std::size_t i = 0; i < n; ++i) {
        // bits von i spiegeln -> j ist der bit-reversed index
        std::size_t j = 0;
        std::size_t x = i;
        for (std::size_t b = 0; b < log2n; ++b) {
            j = (j << 1) | (x & 1);
            x >>= 1;
        }
        // nur tauschen wenn i<j, sonst tauscht man zweimal (einmal hin, einmal zurück)
        if (i < j) {
            const Coeff temp = arr[i];
            arr[i] = arr[j];
            arr[j] = temp;
        }
    }
}
}  // namespace

// "warme" ntt: n_strike, r2 und die twiddle-tabelle kommen fertig von aussen rein statt bei
// jedem aufruf neu berechnet zu werden. rechenlogik ist schritt für schritt identisch zu
// NTT_psi_Butterfly_Montgomery_inplace_pretwiddle(...) im original, nur die lebensdauer
// von den drei vorberechnungen ändert sich.
Poly ntt_pretwiddle_warm(std::size_t n, Coeff mod, const Poly& a, Coeff n_strike, Coeff r2,
                          const std::vector<Coeff>& twiddles) {
    Poly result = a;

    // (1) eingabe in die montgomery-domäne überführen
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }

    // (2) einmalige bit-reversal-permutation (wie im original)
    bitreverse_permute_local(result, n);

    // (3) eigentliche rekursion - exakt dieselbe funktion wie im original, kriegt die
    // twiddle-tabelle hier aber schon fertig übergeben statt sie selbst zu bauen
    NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(result, 0, n, n, mod, twiddles, n_strike);

    // (4) ergebnis wieder aus der montgomery-domäne rausholen
    for (std::size_t j = 0; j < n; ++j) {
        result[j] = monpro(result[j], 1, mod, n_strike);
    }

    return result;
}

// "warme" intt: n_strike, r2, n_inverse_bar und die twiddle-tabelle kommen fertig von aussen.
// rechenlogik identisch zu INTT_psi_Butterfly_Montgomery_inplace_pretwiddle(...) im original.
Poly intt_pretwiddle_warm(std::size_t n, Coeff mod, const Poly& a, Coeff n_strike, Coeff r2,
                           Coeff n_inverse_bar, const std::vector<Coeff>& twiddles) {
    Poly result = a;

    // eingabe in montgomery-domäne
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }

    INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(result, 0, n, n, mod, twiddles, n_strike);

    // bei intt kommt die bit-reversal-permutation NACH der rekursion (siehe original) - die
    // eingabe war schon "normal" sortiert, die ausgabe der rekursion liegt bit-reversed vor
    // und wird hier zurücksortiert
    bitreverse_permute_local(result, n);

    // skalierung mit 1/n und rausholen aus der montgomery-domäne
    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(result[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }

    return result;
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

    // standardabweichung über die summe der quadr. abweichungen vom mittelwert
    double sq_sum = 0.0;
    for (double v : values) {
        const double diff = v - s.mean;
        sq_sum += diff * diff;
    }
    s.stddev = std::sqrt(sq_sum / static_cast<double>(n));

    return s;
}

// pool-größe hier bewusst konstant statt über compute_pool_size(...) hergeleitet wie in
// den anderen dateien, weil n hier fest ist (n=256, wie in dilithium_calls.cpp) und deshalb
// kein speicher-limit greifen kann das die pool-größe runterkorrigieren müsste
constexpr std::size_t pool_size = 64;

// pool aus zufällig generierten polynomen, wird reihum durchrotiert damit nich immer
// dasselbe polynom im cache hängt und die messung verfälscht
std::vector<Poly> generate_pool(std::size_t n, Coeff mod) {
    std::vector<Poly> pool;
    pool.reserve(pool_size);
    for (std::size_t i = 0; i < pool_size; ++i) {
        pool.push_back(getrandompoly(n, mod));
    }
    return pool;
}

// eine ChainCall führt GENAU EINE kette aus (N vollständige ntt- oder intt-aufrufe, mit
// rotierenden polynomen aus dem pool). N steckt dabei schon in der kette drin (siehe die
// make_..._chain()-funktionen weiter unten) - analog zu ChainCall in benchmark_mod_arith.cpp,
// wo N ebenfalls beim erzeugen der kette und nicht bei jedem aufruf übergeben wird
using ChainCall = std::function<void()>;

// führt "call" (eine komplette kette) genau "reps" mal hintereinander aus, gibt die
// GESAMTZEIT des batches zurück (nicht pro kette!), in nanosekunden
double time_batch_ns(const ChainCall& call, int reps) {
    const auto start = Clock::now();
    for (int i = 0; i < reps; ++i) {
        memory_barrier();
        call();
    }
    const auto end = Clock::now();
    return std::chrono::duration<double, std::nano>(end - start).count();
}

// phase 1: warmup. führt warmup_calls ungemessene ketten aus, damit branch predictor/cache
// nicht die erste echte messung verfälschen
void warmup(const ChainCall& call, int warmup_calls) {
    for (int i = 0; i < warmup_calls; ++i) {
        call();
    }
}

// ergebnis der kalibrierung: entweder ein zeit-schätzwert für EINE kette, oder die info
// dass diese messzelle lieber übersprungen wird
struct CalibrationResult {
    bool skip;
    double single_call_ns;
};

// phase 2: kalibrierung. schätzt wie lange EINE kette dauert und bricht früzeitig ab
// falls schon die allererste kette länger als max_single_call_ns braucht. das sicherheitsnetz
// gilt NUR hier, die anschließende messung (phase 3) hat bewusst keins mehr
CalibrationResult calibrate(const ChainCall& call, double max_single_call_ns) {
    const double t1 = time_batch_ns(call, 1);
    if (t1 > max_single_call_ns) {
        return {true, t1};
    }
    // falls die erste kette verdächtig schnell war, noch ein paar extra-messungen
    // dazunehmen für nen stabileren schätzwert
    if (t1 < max_single_call_ns / 20.0) {
        constexpr int extra_probes = 4;
        const double t_extra = time_batch_ns(call, extra_probes);
        const double estimate = (t1 + t_extra) / (1 + extra_probes);
        return {false, estimate};
    }
    return {false, t1};
}

// ergebnis einer einzelnen messzelle (z.b. "ntt warm, N=100"): entweder übersprungen,
// oder stats + die dabei tatsächlich verwendete calls_per_batch
struct MeasurementResult {
    bool skip;
    double single_call_estimate_ns; // auch bei skip==true gefüllt, für die meldung
    Stats stats;
    int calls_per_batch;
};

// führt phase 1 (warmup), phase 2 (kalibrierung -> calls_per_batch) und phase 3 (messung
// mit fester batch_repetitions) für eine einzelne ChainCall aus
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
        per_call_ns[r] = total_ns / calls_per_batch; // zeit PRO KETTE in diesem batch
    }

    return MeasurementResult{false, single_call_ns, compute_stats(per_call_ns), calls_per_batch};
}

// schreibt ein MeasurementResult als 4 csv-spalten (mean, median, std, calls_per_batch)
// bzw. "NA,NA,NA,NA" falls übersprungen, und gibt ne statuszeile auf std::cout aus.
// bekommt hier zusätzlich N mit rein, nur für die konsolenausgabe (ns/aufruf zur kontrolle)
void write_result(std::ofstream& out, const std::string& label, const MeasurementResult& r,
                   int N, double max_single_call_ns) {
    if (r.skip) {
        out << ",NA,NA,NA,NA";
        std::cout << "  " << label << " (N=" << N << "): UEBERSPRUNGEN (eine einzelne Kette brauchte ~"
                   << (r.single_call_estimate_ns / 1e9) << " s, mehr als das Limit von "
                   << (max_single_call_ns / 1e9) << " s)\n";
        return;
    }
    out << "," << r.stats.mean << "," << r.stats.median << "," << r.stats.stddev << "," << r.calls_per_batch;
    std::cout << "  " << label << " (N=" << N << "): ~" << r.stats.median << " ns/Kette"
               << "  (~" << (r.stats.median / N) << " ns/Aufruf, calls_per_batch=" << r.calls_per_batch << ")\n";
}

// ab hier die ChainCall-erzeuger: bauen aus (n, mod, ..., N) eine funktion die GENAU EINE
// kette ausführt (N vollständige ntt-/intt-aufrufe, rotierend durch den pool). je nach
// methode (ohne/kalt/warm) anderer lambda-körper + teils eigenes setup pro kette, nicht
// jede einzeln bis ins letzte detail kommentiert - nur an den auffälligen stellen (warm)
// gibts extra notizen

// ntt ohne pretwiddle (referenz)
ChainCall make_ntt_none_chain(std::size_t n, Coeff mod, Coeff psi, const std::vector<Poly>& pool, int N) {
    return [&pool, n, mod, psi, N]() {
        for (int i = 0; i < N; ++i) {
            const std::size_t idx = static_cast<std::size_t>(i) % pool_size;
            const Poly r = NTT_psi_Butterfly_Montgomery_inplace(n, mod, pool[idx], psi);
            sink = r.empty() ? Coeff{0} : r[0]; // ergebnis "verbrauchen" gegen dead code elim
        }
    };
}

// ntt, pretwiddle "kalt" (tabelle wird bei jedem aufruf neu gebaut)
ChainCall make_ntt_cold_chain(std::size_t n, Coeff mod, Coeff psi, const std::vector<Poly>& pool, int N) {
    return [&pool, n, mod, psi, N]() {
        for (int i = 0; i < N; ++i) {
            const std::size_t idx = static_cast<std::size_t>(i) % pool_size;
            const Poly r = NTT_psi_Butterfly_Montgomery_inplace_pretwiddle(n, mod, pool[idx], psi);
            sink = r.empty() ? Coeff{0} : r[0];
        }
    };
}

// ntt, pretwiddle "warm" - setup passiert einmal PRO KETTE (nicht einmal für den ganzen
// programmlauf, sonst gäb's keinen fairen vergleichspunkt zu "kalt" und der break-even
// wär strukturell unmöglich zu finden)
ChainCall make_ntt_warm_chain(std::size_t n, Coeff mod, Coeff psi, const std::vector<Poly>& pool, int N) {
    return [&pool, n, mod, psi, N]() {
        // setup: einmal je kette, dann für alle N aufrufe dieser kette wiederverwendet
        const Coeff n_strike = getnstrike(mod);
        const Coeff r2 = getr2(mod, n_strike);
        const Coeff psi_bar = monpro(psi, r2, mod, n_strike);
        const std::vector<Coeff> twiddles = precompute_twiddles_montgomery_inplace(n, mod, psi_bar, n_strike);

        for (int i = 0; i < N; ++i) {
            const std::size_t idx = static_cast<std::size_t>(i) % pool_size;
            const Poly r = ntt_pretwiddle_warm(n, mod, pool[idx], n_strike, r2, twiddles);
            sink = r.empty() ? Coeff{0} : r[0];
        }
    };
}

// intt ohne pretwiddle (referenz)
ChainCall make_intt_none_chain(std::size_t n, Coeff mod, Coeff psi, const std::vector<Poly>& pool, int N) {
    return [&pool, n, mod, psi, N]() {
        for (int i = 0; i < N; ++i) {
            const std::size_t idx = static_cast<std::size_t>(i) % pool_size;
            const Poly r = INTT_psi_Butterfly_Montgomery_inplace_without_powmodnaive(n, mod, pool[idx], psi);
            sink = r.empty() ? Coeff{0} : r[0];
        }
    };
}

// intt, pretwiddle "kalt"
ChainCall make_intt_cold_chain(std::size_t n, Coeff mod, Coeff psi, const std::vector<Poly>& pool, int N) {
    return [&pool, n, mod, psi, N]() {
        for (int i = 0; i < N; ++i) {
            const std::size_t idx = static_cast<std::size_t>(i) % pool_size;
            const Poly r = INTT_psi_Butterfly_Montgomery_inplace_pretwiddle(n, mod, pool[idx], psi);
            sink = r.empty() ? Coeff{0} : r[0];
        }
    };
}

// intt, pretwiddle "warm" (analog zu ntt warm: setup einmal pro kette). hier brauchts
// zusätzlich noch psi_inverse und n_inverse (über powmodnaive), weil intt ja rückwärts
// rechnet und durch n skaliert werden muss
ChainCall make_intt_warm_chain(std::size_t n, Coeff mod, Coeff psi, const std::vector<Poly>& pool, int N) {
    return [&pool, n, mod, psi, N]() {
        const Coeff n_strike = getnstrike(mod);
        const Coeff r2 = getr2(mod, n_strike);
        const Coeff psi_inverse = powmodnaive(psi, mod - 2, mod);
        const Coeff n_inverse = powmodnaive(static_cast<Coeff>(n), mod - 2, mod);
        const Coeff psi_inverse_bar = monpro(psi_inverse, r2, mod, n_strike);
        const Coeff n_inverse_bar = monpro(n_inverse, r2, mod, n_strike);
        const std::vector<Coeff> twiddles = precompute_twiddles_montgomery_inplace(n, mod, psi_inverse_bar, n_strike);

        for (int i = 0; i < N; ++i) {
            const std::size_t idx = static_cast<std::size_t>(i) % pool_size;
            const Poly r = intt_pretwiddle_warm(n, mod, pool[idx], n_strike, r2, n_inverse_bar, twiddles);
            sink = r.empty() ? Coeff{0} : r[0];
        }
    };
}

int main(int argc, char** argv) {

    // tag fürn dateinamen, per kommandozeile überschreibbar (praktisch fürn server-lauf)
    std::string tag = "pretwiddle_amortized_test_jannik";
    if (argc > 1) tag = argv[1];

    // n und mod fest, wie bei dilithium (n=256)
    constexpr std::size_t n = 256;
    constexpr Coeff mod = 8380417;

    // für lauf auf server: (anpassen)
    //const std::vector<int> Ns = {1, 2, 3, 4, 5, 6, 7, 8, 10,
    //    15, 20, 30, 50, 70, 100, 150, 200, 300, 500,
    //    700, 1000, 1500, 2000, 3000, 5000, 7000, 10000,
    //    20000, 35000, 50000, 75000, 100000, 1000000};
    //constexpr int warmup_calls = 5;
    //constexpr double target_batch_ns = 8.0e9;   // 8 sekunden pro batch
    //constexpr int batch_repetitions = 40;

    // ReSharper disable once CppTooWideScope
    constexpr int max_calls_per_batch = 10'000'000;
    constexpr double max_single_call_ns = 120.0 * 1.0e9; // 120 sekunden (anpassen)

    // für testlauf kurz: (anpassen)
    const std::vector<int> Ns = {1, 2, 5, 10, 25, 50, 100, 250, 1000, 10000};
    constexpr int warmup_calls = 5;
    constexpr double target_batch_ns = 5.0e8;   // 0.5 s statt 8 s pro batch
    constexpr int batch_repetitions = 10;

    const Coeff psi = getpsi(n, mod);
    const std::vector<Poly> pool = generate_pool(n, mod);

    // n_strike/r2/twiddles usw. werden hier NICHT global vorberechnet - das passiert pro
    // kette innerhalb von make_ntt_warm_chain/make_intt_warm_chain, damit "warm" einen
    // fairen (amortisierten) setup-preis zahlt statt gar keinen. für "warm" wird ab hier
    // nur noch psi gebraucht

    const std::string filename = "benchmark_" + tag + ".csv";
    std::ofstream out(filename);

    // csv-header: pro variante 4 spalten (mean, median, std, calls_per_batch)
    out << "N"
        << ",ntt_none_mean_ns_per_chain,ntt_none_median_ns_per_chain,ntt_none_std_ns_per_chain,ntt_none_calls_per_batch"
        << ",ntt_cold_mean_ns_per_chain,ntt_cold_median_ns_per_chain,ntt_cold_std_ns_per_chain,ntt_cold_calls_per_batch"
        << ",ntt_warm_mean_ns_per_chain,ntt_warm_median_ns_per_chain,ntt_warm_std_ns_per_chain,ntt_warm_calls_per_batch"
        << ",intt_none_mean_ns_per_chain,intt_none_median_ns_per_chain,intt_none_std_ns_per_chain,intt_none_calls_per_batch"
        << ",intt_cold_mean_ns_per_chain,intt_cold_median_ns_per_chain,intt_cold_std_ns_per_chain,intt_cold_calls_per_batch"
        << ",intt_warm_mean_ns_per_chain,intt_warm_median_ns_per_chain,intt_warm_std_ns_per_chain,intt_warm_calls_per_batch"
        << "\n";

    std::cout << "n=" << n << ", mod=" << mod << ", psi=" << psi << ", pool_size=" << pool_size << "\n";
    std::cout << "warmup_calls=" << warmup_calls << ", target_batch_ns=" << target_batch_ns / 1e9
              << " s, batch_repetitions=" << batch_repetitions << "\n\n";

    // hauptschleife: für jedes N alle 6 varianten (ntt/intt x ohne/kalt/warm) durchmessen
    // und als eine csv-zeile rausschreiben
    for (const int N : Ns) {
        std::cout << "=== N = " << N << " ===\n";
        out << N;

        // --- ntt, ohne pretwiddle (referenz) ---
        {
            const ChainCall call = make_ntt_none_chain(n, mod, psi, pool, N);
            const MeasurementResult res = measure_chain(call, warmup_calls, target_batch_ns,
                                                          batch_repetitions, max_calls_per_batch, max_single_call_ns);
            write_result(out, "NTT ohne Pretwiddle", res, N, max_single_call_ns);
        }

        // --- ntt, pretwiddle "kalt" (tabelle wird bei jedem aufruf neu gebaut) ---
        {
            const ChainCall call = make_ntt_cold_chain(n, mod, psi, pool, N);
            const MeasurementResult res = measure_chain(call, warmup_calls, target_batch_ns,
                                                          batch_repetitions, max_calls_per_batch, max_single_call_ns);
            write_result(out, "NTT Pretwiddle kalt ", res, N, max_single_call_ns);
        }

        // --- ntt, pretwiddle "warm" (tabelle einmal PRO KETTE gebaut) ---
        {
            const ChainCall call = make_ntt_warm_chain(n, mod, psi, pool, N);
            const MeasurementResult res = measure_chain(call, warmup_calls, target_batch_ns,
                                                          batch_repetitions, max_calls_per_batch, max_single_call_ns);
            write_result(out, "NTT Pretwiddle warm ", res, N, max_single_call_ns);
        }

        // --- intt, ohne pretwiddle (referenz) ---
        {
            const ChainCall call = make_intt_none_chain(n, mod, psi, pool, N);
            const MeasurementResult res = measure_chain(call, warmup_calls, target_batch_ns,
                                                          batch_repetitions, max_calls_per_batch, max_single_call_ns);
            write_result(out, "INTT ohne Pretwiddle", res, N, max_single_call_ns);
        }

        // --- intt, pretwiddle "kalt" ---
        {
            const ChainCall call = make_intt_cold_chain(n, mod, psi, pool, N);
            const MeasurementResult res = measure_chain(call, warmup_calls, target_batch_ns,
                                                          batch_repetitions, max_calls_per_batch, max_single_call_ns);
            write_result(out, "INTT Pretwiddle kalt", res, N, max_single_call_ns);
        }

        // --- intt, pretwiddle "warm" ---
        {
            const ChainCall call = make_intt_warm_chain(n, mod, psi, pool, N);
            const MeasurementResult res = measure_chain(call, warmup_calls, target_batch_ns,
                                                          batch_repetitions, max_calls_per_batch, max_single_call_ns);
            write_result(out, "INTT Pretwiddle warm", res, N, max_single_call_ns);
        }

        out << "\n";
        std::cout << "\n";
    }

    out.close();
    std::cout << "Fertig! Ergebnisse stehen in: " << filename << "\n";

    return 0;
}