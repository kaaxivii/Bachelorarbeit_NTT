//benchmark_overview_all
#include "getter_functions.h"
#include "INTT_psi_naive.h"
#include "INTT_psi_montgomery_naive.h"
#include "INTT_psi_butterfly_naive.h"
#include "INTT_psi_butterfly_naive_pretwiddle.h"
#include "INTT_psi_butterfly_montgomery.h"
#include "INTT_psi_butterfly_montgomery_pretwiddle.h"
#include "INTT_psi_butterfly_montgomery_inplace.h"
#include "INTT_psi_butterfly_montgomery_inplace_pretwiddle.h"
#include "INTT_psi_butterfly_montgomery_inplace_pretwiddle_BONO.h"
#include "multiply_naive.h"
#include "multiply_NTT.h"
// brauch ich weil die warmen wrapper unten direkt monpro/getnstrike/getr2/
// powmodnaive/mulmodnaive/addmodnaive benutzen. sind nur inline header,
// also kein neues target in cmake nötig
#include "mod_arith_naive.h"
#include "mod_arith_montgomery.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

// misst ALLE bausteine (setup-tiers, ntt, intt, ptw, add) für alle methoden über
// den ganzen n-bereich, einzeln und "warm". daraus kann man dann in matlab sowohl
// die kalten kosten als auch die break-even kurve (num_calls) nachträglich
// zusammenrechnen statt alles nochmal einzeln zu messen - diese datei liefert nur
// die rohbausteine, die .m skripte bauen die eigentlichen plots draus. setup wird
// fein zerlegt statt in 2 große blöcke (ntt/intt brauchen unterschiedliche
// teilmengen, sonst zählt man doppelt):
//   A psi_setup | B psi_inverse_setup (intt) | C n_inverse_setup (intt)
//   D montgomery_common_setup (n',r^2) | E psi_bar_setup (ntt) | F psi_inverse_bar_setup (intt)
//   G n_inverse_bar_setup (intt) | H ntt_setup/intt_setup (methodenspez. tabelle)
// global_basic_setup/global_montgomery_setup werden trotzdem noch genauso
// gemessen wie in den alten dilithium plots (nicht aus A-G addiert, median von
// summen ist ja nicht summe von medianen). twiddle tabellen (tier H) werden GENAU
// einmal pro n gebaut, nicht pro aufruf/kette, dann per referenz an die warmen
// lambdas gereicht - "aufruf wenn tabelle schon steht" bewusst getrennt von
// "tabelle bauen" (measure_setup_stats baut die immer frisch). pool_a_hat/
// pool_b_hat sind KEINE echten ntt-ausgaben sondern einfach nochmal zufällige
// polynome (ntt von uniform-zufällig ist wieder uniform-zufällig, spart
// rechenzeit und passt zu dilithium wo matrix A direkt in ntt-domäne gesampled wird)

using Clock = std::chrono::steady_clock;

// müllleimer gegen dead code elimination vom compiler
namespace {
volatile Coeff sink = 0;
}

// assembly barrier, damit der compiler die schleife nicht wegoptimiert
inline void memory_barrier() {
    asm volatile("" : : : "memory");
}

// statistik: mittelwert, median, std
struct Stats {
    double mean;
    double median;
    double stddev;
};

Stats compute_stats(std::vector<double> values) {
    Stats s{};
    const size_t n = values.size();

    // mittelwert ganz normal
    const double sum = std::accumulate(values.begin(), values.end(), 0.0);
    s.mean = sum / static_cast<double>(n);

    // für median muss sortiert werden
    std::ranges::sort(values);
    if (n % 2 == 0) {
        s.median = (values[n / 2 - 1] + values[n / 2]) / 2.0;
    } else {
        s.median = values[n / 2];
    }

    // und noch die streuung übers mittel
    double sq_sum = 0.0;
    for (double v : values) {
        const double diff = v - s.mean;
        sq_sum += diff * diff;
    }
    s.stddev = std::sqrt(sq_sum / static_cast<double>(n));

    return s;
}

// primzahl pro n, fest hinterlegt (eine tabelle, kein berechnen zur laufzeit)
constexpr int prime_table_k_min = 4;
constexpr int prime_table_k_max = 20;
constexpr Coeff prime_table[prime_table_k_max - prime_table_k_min + 1] = {
    97,        // k=4,  n=16
    193,       // k=5,  n=32
    257,       // k=6,  n=64
    257,       // k=7,  n=128
    8380417,   // k=8,  n=256 //dilithium wert für q, extra
    12289,     // k=9,  n=512
    12289,     // k=10, n=1024
    12289,     // k=11, n=2048
    40961,     // k=12, n=4096
    65537,     // k=13, n=8192
    65537,     // k=14, n=16384
    65537,     // k=15, n=32768
    786433,    // k=16, n=65536
    786433,    // k=17, n=131072
    5767169,   // k=18, n=262144
    7340033,   // k=19, n=524288
    23068673,  // k=20, n=1048576
};

// holt sich einfach den passenden eintrag über k = log2(n)
Coeff get_ntt_prime(std::size_t n) {
    const int k = static_cast<int>(ilog2(n));
    return prime_table[k - prime_table_k_min];
}

// polynom-pool, damit man beim messen nicht immer das gleiche polynom nimmt
// (branch predictor / caching würde da sonst tricksen)
std::size_t compute_pool_size(std::size_t n, std::size_t default_pool_size,
                               std::size_t min_pool_size, std::size_t max_pool_bytes) {
    const std::size_t bytes_per_poly = n * sizeof(Coeff);
    const std::size_t size_by_memory = std::max<std::size_t>(1, max_pool_bytes / bytes_per_poly);
    return std::clamp(size_by_memory, min_pool_size, default_pool_size);
}

std::vector<Poly> generate_pool(std::size_t n, Coeff mod, std::size_t pool_size) {
    std::vector<Poly> pool;
    pool.reserve(pool_size);
    for (std::size_t i = 0; i < pool_size; ++i) {
        pool.push_back(getrandompoly(n, mod));
    }
    return pool;
}

// generische mess-infra für "N aufrufe von PoolCall"
using PoolCall = std::function<Poly(std::size_t)>;

// eine einzige clock-messung für "reps" aufrufe, nicht pro aufruf einzeln stoppen
double time_batch_ns(const PoolCall& call, int reps, std::size_t pool_size,
                      std::size_t start_offset = 0) {
    const auto start = Clock::now();
    for (int i = 0; i < reps; ++i) {
        memory_barrier();
        const std::size_t idx = (start_offset + static_cast<std::size_t>(i)) % pool_size;
        const Poly result = call(idx);
        sink = result.empty() ? Coeff{0} : result[0]; // gegen wegoptimieren
    }
    const auto end = Clock::now();
    return std::chrono::duration<double, std::nano>(end - start).count();
}

// paar aufrufe vorher, damit branch predictor/cache warm sind bevor gemessen wird
void warmup(const PoolCall& call, std::size_t pool_size, int warmup_calls) {
    for (int i = 0; i < warmup_calls; ++i) {
        const Poly r = call(static_cast<std::size_t>(i) % pool_size);
        sink = r.empty() ? Coeff{0} : r[0];
    }
}

struct CalibrationResult {
    bool skip;
    double single_call_ns;
};

// schätzt erstmal grob ab wie teuer EIN aufruf ist, bevor die richtige messung losgeht.
// max_single_call_ns gilt nur hier zur kalibrierung, nicht in der eigentlichen messung danach
CalibrationResult calibrate(const PoolCall& call, std::size_t pool_size,
                             double max_single_call_ns) {
    const double t1 = time_batch_ns(call, 1, pool_size);
    if (t1 > max_single_call_ns) {
        // viel zu teuer, gleich abbrechen statt ewig zu warten
        return {true, t1};
    }
    if (t1 < max_single_call_ns / 20.0) {
        // sehr schnell -> noch ein paar mehr proben für bessere schätzung
        constexpr int extra_probes = 4;
        const double t_extra = time_batch_ns(call, extra_probes, pool_size);
        const double estimate = (t1 + t_extra) / (1 + extra_probes);
        return {false, estimate};
    }
    return {false, t1};
}

struct MeasurementResult {
    bool skip;
    double single_call_estimate_ns;
    Stats stats;
    int calls_per_batch;
};

// die eigentliche messfunktion: warmup, kalibrieren, dann batch_repetitions viele
// batches messen und daraus die stats bauen
MeasurementResult measure_calls(const PoolCall& call, std::size_t pool_size,
                                 int warmup_calls, double target_batch_ns,
                                 int batch_repetitions, int max_calls_per_batch,
                                 double max_single_call_ns) {
    warmup(call, pool_size, warmup_calls);

    const CalibrationResult cal = calibrate(call, pool_size, max_single_call_ns);
    if (cal.skip) {
        return MeasurementResult{true, cal.single_call_ns, Stats{}, 0};
    }

    double single_call_ns = cal.single_call_ns;
    if (single_call_ns <= 0.0) single_call_ns = 1.0; // gegen division durch 0

    // aus der schätzung ausrechnen wie viele aufrufe in einen batch passen,
    // damit der batch ungefähr target_batch_ns lang dauert
    int calls_per_batch = static_cast<int>(target_batch_ns / single_call_ns);
    calls_per_batch = std::clamp(calls_per_batch, 1, max_calls_per_batch);

    std::vector<double> per_call_ns(batch_repetitions);
    for (int r = 0; r < batch_repetitions; ++r) {
        // offset rotiert durch den pool, damit nicht jeder batch mit dem gleichen poly anfängt
        const std::size_t offset = static_cast<std::size_t>(r) % pool_size;
        const double total_ns = time_batch_ns(call, calls_per_batch, pool_size, offset);
        per_call_ns[r] = total_ns / calls_per_batch;
    }

    return MeasurementResult{false, single_call_ns, compute_stats(per_call_ns), calls_per_batch};
}

// schreibt eine messung in die csv (oder NA falls übersprungen)
void write_result(std::ofstream& out, const std::string& label, const MeasurementResult& r,
                   double max_single_call_ns, bool print_status = true) {
    if (r.skip) {
        out << ",NA,NA,NA,NA";
        if (print_status) {
            std::cout << "  " << label << ": UEBERSPRUNGEN (ein einzelner Aufruf brauchte ~"
                       << (r.single_call_estimate_ns / 1e9) << " s, mehr als das Limit von "
                       << (max_single_call_ns / 1e9) << " s)\n";
        }
        return;
    }
    out << "," << r.stats.mean << "," << r.stats.median << "," << r.stats.stddev << "," << r.calls_per_batch;
    if (print_status) {
        std::cout << "  " << label << ": ~" << r.stats.median << " ns/Aufruf"
                   << " (calls_per_batch=" << r.calls_per_batch << ")\n";
    }
}

// setup kosten separat messen, gebatcht genau wie oben bei den warmen
// aufrufen (eine clock messung für viele aufrufe zusammen), sonst dominiert
// bei billigen setups der overhead von clock::now() selbst die messung
using SetupCall = std::function<Coeff()>;

// eine clock messung für "reps" aufrufe. ergebnis wird per xor
// akkumuliert, sonst wirft der compiler evtl einzelne aufrufe im batch weg
double time_setup_batch_ns(const SetupCall& call, int reps) {
    const auto start = Clock::now();
    Coeff acc = 0;
    for (int i = 0; i < reps; ++i) {
        memory_barrier();
        acc ^= call();
    }
    sink = acc;
    const auto end = Clock::now();
    return std::chrono::duration<double, std::nano>(end - start).count();
}

struct SetupCalibrationResult {
    bool skip;
    double single_call_ns;
};

struct SetupMeasurementResult {
    bool skip;
    double single_call_estimate_ns;
    Stats stats;
};

// genau die gleiche kalibrierungslogik wie oben bei calibrate(), nur ohne pool
SetupCalibrationResult calibrate_setup(const SetupCall& call, double max_single_call_ns) {
    const double t1 = time_setup_batch_ns(call, 1);
    if (t1 > max_single_call_ns) {
        return {true, t1};
    }
    if (t1 < max_single_call_ns / 20.0) {
        constexpr int extra_probes = 4;
        const double t_extra = time_setup_batch_ns(call, extra_probes);
        const double estimate = (t1 + t_extra) / (1 + extra_probes);
        return {false, estimate};
    }
    return {false, t1};
}

// signatur absichtlich gleich wie measure_calls(), gleiche konstanten
// werden an beiden stellen durchgereicht damit das messsystem für setup
// und warme kosten identisch bleibt
SetupMeasurementResult measure_setup_stats(const SetupCall& call, int warmup_calls, double target_batch_ns,
                                            int batch_repetitions, int max_calls_per_batch,
                                            double max_single_call_ns) {
    Coeff warmup_acc = 0;
    for (int i = 0; i < warmup_calls; ++i) {
        warmup_acc ^= call();
    }
    sink = warmup_acc;

    const SetupCalibrationResult cal = calibrate_setup(call, max_single_call_ns);
    if (cal.skip) {
        return SetupMeasurementResult{true, cal.single_call_ns, Stats{}};
    }

    double single_call_ns = cal.single_call_ns;
    if (single_call_ns <= 0.0) single_call_ns = 1.0;

    int calls_per_batch = static_cast<int>(target_batch_ns / single_call_ns);
    calls_per_batch = std::clamp(calls_per_batch, 1, max_calls_per_batch);

    std::vector<double> per_call_ns(batch_repetitions);
    for (int r = 0; r < batch_repetitions; ++r) {
        const double total_ns = time_setup_batch_ns(call, calls_per_batch);
        per_call_ns[r] = total_ns / calls_per_batch;
    }
    return SetupMeasurementResult{false, single_call_ns, compute_stats(per_call_ns)};
}

// analog zu write_result, nur eben für die setup-messungen (3 werte statt 4,
// kein calls_per_batch in der csv)
void write_setup_result(std::ofstream& out, const std::string& label, bool has_setup,
                         const SetupMeasurementResult& r, double max_single_call_ns,
                         bool print_status = true) {
    if (!has_setup) {
        // methode braucht dieses setup gar nicht -> einfach NA reinschreiben
        out << ",NA,NA,NA";
        return;
    }
    if (r.skip) {
        out << ",NA,NA,NA";
        if (print_status) {
            std::cout << "  " << label << ": UEBERSPRUNGEN (ein einzelner Aufruf brauchte ~"
                       << (r.single_call_estimate_ns / 1e9) << " s, mehr als das Limit von "
                       << (max_single_call_ns / 1e9) << " s)\n";
        }
        return;
    }
    out << "," << r.stats.mean << "," << r.stats.median << "," << r.stats.stddev;
    if (print_status) {
        std::cout << "  " << label << ": ~" << r.stats.median << " ns\n";
    }
}

// ptw + add, methodenunabhängig (gilt für alle 9 methoden gleich)
Poly pointwise_multiply_montgomery(std::size_t n, const Poly& a_bar, const Poly& b_bar,
                                    Coeff mod, Coeff n_strike) {
    Poly result(n);
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(a_bar[i], b_bar[i], mod, n_strike);
    }
    return result;
}

Poly pointwise_add(std::size_t n, const Poly& a, const Poly& b, Coeff mod) {
    Poly result(n);
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = addmodnaive(a[i], b[i], mod);
    }
    return result;
}

// "warme" pipeline funktionen, roh->bar einmal vor erster ntt, bar->roh
// einmal nach letzter intt, ptw direkt in bar-form via monpro. n ist
// überall schon parameter, also für den n-sweep direkt so verwendbar
std::vector<Coeff> precompute_twiddles_naive(std::size_t n, Coeff mod, Coeff base);
void NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(Poly& arr, std::size_t offset, std::size_t size, std::size_t n, Coeff mod, const std::vector<Coeff>& twiddles, Coeff n_strike);
void INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(Poly& arr, std::size_t offset, std::size_t size, std::size_t n, Coeff mod, const std::vector<Coeff>& twiddles, Coeff n_strike);

// --- naive pretwiddle, warm ---
Poly ntt_naive_pretwiddle_warm(std::size_t n, Coeff mod, const Poly& a, const std::vector<Coeff>& twiddles) {
    return NTT_psi_Butterfly_rec(n, n, mod, a, twiddles);
}
Poly intt_naive_pretwiddle_warm(std::size_t n, Coeff mod, const Poly& a, const std::vector<Coeff>& twiddles, Coeff n_inverse) {
    const Poly unskaliert = INTT_psi_Butterfly_unscaled(n, n, mod, a, twiddles);
    Poly result(n);
    // am ende noch mit 1/n durchmultiplizieren, sonst ist das ergebnis skaliert
    for (std::size_t j = 0; j < n; ++j) {
        result[j] = mulmodnaive(unskaliert[j], n_inverse, mod);
    }
    return result;
}

// --- montgomery pretwiddle (nicht inplace), warm ---
Poly ntt_montgomery_pretwiddle_warm(std::size_t n, Coeff mod, const Poly& a, Coeff n_strike, Coeff r2, const std::vector<Coeff>& twiddles) {
    // erstmal alle koeffizienten in die montgomery-domäne (bar-form) bringen
    Poly a_bar(n);
    for (std::size_t i = 0; i < n; ++i) {
        a_bar[i] = monpro(a[i], r2, mod, n_strike);
    }
    return NTT_psi_Butterfly_Montgomery_bar(n, n, mod, a_bar, twiddles, n_strike);
}
Poly intt_montgomery_pretwiddle_warm(std::size_t n, Coeff mod, const Poly& a_bar, Coeff n_strike, Coeff n_inverse_bar, const std::vector<Coeff>& twiddles) {
    const Poly unskaliert_bar = INTT_psi_Butterfly_Montgomery_unscaled(n, n, mod, a_bar, twiddles, n_strike);
    Poly result(n);
    // erst mit 1/n_bar skalieren, dann einmal aus der bar-form zurück in die normale domäne
    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(unskaliert_bar[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }
    return result;
}

// --- montgomery inplace pretwiddle, warm ---
Poly ntt_inplace_pretwiddle_warm(std::size_t n, Coeff mod, const Poly& a, Coeff n_strike, Coeff r2, const std::vector<Coeff>& twiddles) {
    Poly result = a;
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }
    // bitreversal einmal vorweg, danach läuft die rekursion inplace durch
    bitreverse_permute(result, n);
    NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(result, 0, n, n, mod, twiddles, n_strike);
    return result; // bleibt absichtlich in bar-form
}
Poly intt_inplace_pretwiddle_warm(std::size_t n, Coeff mod, const Poly& a_bar, Coeff n_strike, Coeff n_inverse_bar, const std::vector<Coeff>& twiddles) {
    Poly result = a_bar;
    INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(result, 0, n, n, mod, twiddles, n_strike);
    bitreverse_permute(result, n);
    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(result[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }
    return result;
}

// --- bono variante, warm (BO/NO trick = keine extra bitreversal-permutation nötig) ---
Poly ntt_bono_pretwiddle_warm(std::size_t n, Coeff mod, const Poly& a, Coeff n_strike, Coeff r2, const std::vector<Coeff>& twiddles) {
    Poly result = a;
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }
    // kein bitreverse_permute hier, das ist ja genau der bono trick
    NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(result, 0, n, n, mod, twiddles, n_strike);
    return result; // bleibt absichtlich in bar-form
}
Poly intt_bono_pretwiddle_warm(std::size_t n, Coeff mod, const Poly& a_bar, Coeff n_strike, Coeff n_inverse_bar, const std::vector<Coeff>& twiddles) {
    Poly result = a_bar;
    INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(result, 0, n, n, mod, twiddles, n_strike);
    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(result[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }
    return result;
}

// --- butterfly_montgomery (nicht inplace, nicht pretwiddle), warm ---
Poly ntt_butterfly_montgomery_warm(std::size_t n, Coeff mod, const Poly& a,
                                    Coeff n_strike, Coeff r2, Coeff psi_bar) {
    Poly a_bar(n);
    for (std::size_t i = 0; i < n; ++i) {
        a_bar[i] = monpro(a[i], r2, mod, n_strike);
    }
    return NTT_psi_Butterfly_Montgomery_bar(n, mod, a_bar, psi_bar, n_strike);
}
Poly intt_butterfly_montgomery_warm(std::size_t n, Coeff mod, const Poly& a_bar,
                                     Coeff n_strike, Coeff psi_inverse_bar, Coeff n_inverse_bar) {
    const Poly unskaliert_bar = INTT_psi_Butterfly_Montgomery_unscaled(n, mod, a_bar, psi_inverse_bar, n_strike);
    Poly result(n);
    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(unskaliert_bar[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }
    return result;
}

// --- butterfly_montgomery_inplace, warm ---
Poly ntt_inplace_montgomery_warm(std::size_t n, Coeff mod, const Poly& a,
                                  Coeff n_strike, Coeff r2, Coeff psi_bar) {
    Poly result = a;
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }
    bitreverse_permute(result, n);
    NTT_psi_Butterfly_Montgomery_inplace_rec(result, 0, n, mod, psi_bar, n_strike);
    return result; // bleibt absichtlich in bar-form
}
Poly intt_inplace_montgomery_warm(std::size_t n, Coeff mod, const Poly& a_bar,
                                   Coeff n_strike, Coeff psi_inverse_bar, Coeff n_inverse_bar) {
    Poly result = a_bar;
    INTT_psi_Butterfly_Montgomery_inplace_rec(result, 0, n, mod, psi_inverse_bar, n_strike);
    bitreverse_permute(result, n);
    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(result[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }
    return result;
}

// --- plain montgomery (kein butterfly, ganz normal O(n^2)), warm ---
Poly ntt_montgomery_naive_warm(std::size_t n, Coeff mod, const Poly& a,
                                Coeff n_strike, Coeff r2, const std::vector<Coeff>& psi_table_bar) {
    Poly a_bar(n);
    for (std::size_t i = 0; i < n; ++i) {
        a_bar[i] = monpro(a[i], r2, mod, n_strike);
    }
    Poly result(n, 0);
    // doppelschleife, klassisches schulbuch-schema nur eben mit monpro statt %
    for (std::size_t j = 0; j < n; ++j) {
        Coeff sum_bar = 0;
        for (std::size_t i = 0; i < n; ++i) {
            std::size_t m = addmodnaive(mulmodnaive(mulmodnaive(2, i, 2*n), j, 2*n), i, 2*n);
            sum_bar = addmodnaive(sum_bar, monpro(a_bar[i], psi_table_bar[m], mod, n_strike), mod);
        }
        result[j] = sum_bar; // bleibt absichtlich in bar-form
    }
    return result;
}
Poly intt_montgomery_naive_warm(std::size_t n, Coeff mod, const Poly& a_bar,
                                 Coeff n_strike, Coeff n_inverse_bar,
                                 const std::vector<Coeff>& psi_exponent_table_bar) {
    Poly result(n, 0);
    for (std::size_t j = 0; j < n; ++j) {
        Coeff sum_bar = 0;
        for (std::size_t i = 0; i < n; ++i) {
            std::size_t m = addmodnaive(mulmodnaive(mulmodnaive(2, i, 2*n), j, 2*n), j, 2*n);
            sum_bar = addmodnaive(sum_bar, monpro(a_bar[i], psi_exponent_table_bar[m], mod, n_strike), mod);
        }
        // am schluss noch skalieren und aus der bar-form rausholen
        const Coeff result_bar = monpro(sum_bar, n_inverse_bar, mod, n_strike);
        result[j] = monpro(result_bar, 1, mod, n_strike);
    }
    return result;
}

// methodentabelle, eine zeile pro variante die verglichen wird
using PolyFunc = std::function<Poly(std::size_t, Coeff, const Poly&, Coeff)>;
struct NTTMethod {
    std::string name;
    PolyFunc ntt_fn;         // "kalte" fallback funktion, nur für naive/butterfly_naive
                              // gebraucht (die haben kein eigenes montgomery-setup)
    PolyFunc intt_fn;
    bool uses_montgomery;
    bool is_quadratic;       // O(n^2) -> wird oberhalb von max_n_for_quadratic_methods übersprungen
};

int main(int argc, char** argv) {

    // tag kommt optional als kommandozeilenargument, sonst default
    std::string tag = "overview_all_server_2808";
    if (argc > 1) tag = argv[1];

    // strukturelle grenzen (speicher, O(n^2) explosion), bleiben in beiden
    // modi (kurztest/server) gleich
    constexpr int max_calls_per_batch = 10'000'000;
    constexpr std::size_t max_pool_bytes = 400ull * 1024 * 1024; // 400 mb pro pool
    constexpr std::size_t max_n_for_quadratic_methods = 16384;
    constexpr std::size_t default_pool_size = 100;
    constexpr std::size_t min_pool_size = 4;

    // --- kurzer testlauf, ca 3-6 min, n bis 1024 ---
    //constexpr int k_min = 4;
    //constexpr int k_max = 10;
    //constexpr double target_batch_ns = 2.0e8;      // 0.2 s ziel-batch-zeit
    //constexpr double max_single_call_ns = 5.0e9;   // 5 s sicherheitsnetz (nur kalibrierung)
    //constexpr int warmup_calls = 5;
    //constexpr int batch_repetitions = 5;
    //constexpr int setup_warmup_reps = 3;
    //constexpr int setup_measure_reps = 10;

    // --- langer lauf auf dem server (zum wechseln: kommentare tauschen) ---
    constexpr int k_min = 4;
    constexpr int k_max = 20;                      // n bis 1'048'576
    constexpr double target_batch_ns = 2.0e9;      // 2 s ziel-batch-zeit
    constexpr double max_single_call_ns = 120.0e9; // 120 s sicherheitsnetz
    constexpr int warmup_calls = 5;
    constexpr int batch_repetitions = 100;
    constexpr int setup_warmup_reps = 5;
    constexpr int setup_measure_reps = 50;

    // alle 9 varianten mit ihren funktionszeigern und flags
    const std::vector<NTTMethod> methods = {
        {"naive",                                        NTT_psi_naive,                                        INTT_psi_naive,                                        false, true},
        {"montgomery",                                    NTT_psi_montgomery,                                   INTT_psi_montgomery,                                   true,  true},
        {"butterfly_naive",                               NTT_psi_Butterfly,                                    INTT_psi_Butterfly,                                    false, false},
        {"butterfly_naive_pretwiddle",                    NTT_psi_Butterfly_pretwiddle,                         INTT_psi_Butterfly_pretwiddle,                         false, false},
        {"butterfly_montgomery",                          NTT_psi_Butterfly_Montgomery,                         INTT_psi_Butterfly_Montgomery,                         true,  false},
        {"butterfly_montgomery_pretwiddle",                NTT_psi_butterfly_montgomery_pretwiddle,              INTT_psi_butterfly_montgomery_pretwiddle,              true,  false},
        {"butterfly_montgomery_inplace",                   NTT_psi_Butterfly_Montgomery_inplace,                 INTT_psi_Butterfly_Montgomery_inplace,                 true,  false},
        {"butterfly_montgomery_inplace_pretwiddle",         NTT_psi_Butterfly_Montgomery_inplace_pretwiddle,      INTT_psi_Butterfly_Montgomery_inplace_pretwiddle,      true,  false},
        {"butterfly_montgomery_inplace_pretwiddle_BONO",    NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, true,  false},
    };

    const std::string filename = "benchmark_" + tag + ".csv";
    std::ofstream out(filename);

    // csv im lang-format: eine zeile pro (n, methode), damit die alten
    // dilithium plotskripte (die pro methode eine zeile erwarten) fast
    // unverändert bleiben können, muss nur zusätzlich nach n gefiltert werden
    out << "n,method,uses_montgomery,is_quadratic"
        << ",psi_setup_mean_ns,psi_setup_median_ns,psi_setup_std_ns"
        << ",psi_inverse_setup_mean_ns,psi_inverse_setup_median_ns,psi_inverse_setup_std_ns"
        << ",n_inverse_setup_mean_ns,n_inverse_setup_median_ns,n_inverse_setup_std_ns"
        << ",montgomery_common_setup_mean_ns,montgomery_common_setup_median_ns,montgomery_common_setup_std_ns"
        << ",psi_bar_setup_mean_ns,psi_bar_setup_median_ns,psi_bar_setup_std_ns"
        << ",psi_inverse_bar_setup_mean_ns,psi_inverse_bar_setup_median_ns,psi_inverse_bar_setup_std_ns"
        << ",n_inverse_bar_setup_mean_ns,n_inverse_bar_setup_median_ns,n_inverse_bar_setup_std_ns"
        << ",global_basic_setup_mean_ns,global_basic_setup_median_ns,global_basic_setup_std_ns"
        << ",global_montgomery_setup_mean_ns,global_montgomery_setup_median_ns,global_montgomery_setup_std_ns"
        << ",ntt_mean_ns_per_call,ntt_median_ns_per_call,ntt_std_ns_per_call,ntt_calls_per_batch"
        << ",ntt_setup_mean_ns,ntt_setup_median_ns,ntt_setup_std_ns"
        << ",intt_mean_ns_per_call,intt_median_ns_per_call,intt_std_ns_per_call,intt_calls_per_batch"
        << ",intt_setup_mean_ns,intt_setup_median_ns,intt_setup_std_ns"
        << ",ptw_mean_ns_per_call,ptw_median_ns_per_call,ptw_std_ns_per_call,ptw_calls_per_batch"
        << ",add_mean_ns_per_call,add_median_ns_per_call,add_std_ns_per_call,add_calls_per_batch"
        << ",naive_mult_mean_ns_per_call,naive_mult_median_ns_per_call,naive_mult_std_ns_per_call,naive_mult_calls_per_batch"
        << "\n";

    std::cout << "k_min=" << k_min << ", k_max=" << k_max
              << ", target_batch_ns=" << target_batch_ns
              << ", warmup_calls=" << warmup_calls
              << ", batch_repetitions=" << batch_repetitions << "\n\n";

    // äußere schleife: einmal über alle n = 2^k
    for (int k = k_min; k <= k_max; ++k) {
        const std::size_t n = std::size_t{1} << k;
        const Coeff mod = get_ntt_prime(n);
        std::cout << "=== n = " << n << "  (q = " << mod << ") ===\n";

        // rohe konstanten für dieses n, einmal "echt" berechnet, gehen dann
        // als fertige parameter an die warmen funktionen weiter
        const Coeff psi = getpsi(n, mod);
        const Coeff n_strike = getnstrike(mod);
        const Coeff r2 = getr2(mod, n_strike);
        const Coeff psi_bar = monpro(psi, r2, mod, n_strike);
        const Coeff psi_inverse = powmodnaive(psi, mod - 2, mod);
        const Coeff n_inverse = powmodnaive(static_cast<Coeff>(n), mod - 2, mod);
        const Coeff psi_inverse_bar = monpro(psi_inverse, r2, mod, n_strike);
        const Coeff n_inverse_bar = monpro(n_inverse, r2, mod, n_strike);

        // setup-tiers A-G, einmal pro n gemessen, methodenunabhängig.
        // jede lambda berechnet ihren anteil nochmal lokal, nur für die
        // zeitmessung - measure_setup_stats ruft den call ja mehrfach frisch auf
        const SetupCall psi_setup_call = [&]() -> Coeff {
            return getpsi(n, mod);
        };
        const SetupMeasurementResult psi_setup_stats = measure_setup_stats(psi_setup_call, setup_warmup_reps, target_batch_ns,
                                                            setup_measure_reps, max_calls_per_batch, max_single_call_ns);

        const SetupCall psi_inverse_setup_call = [&]() -> Coeff {
            return powmodnaive(psi, mod - 2, mod);
        };
        const SetupMeasurementResult psi_inverse_setup_stats = measure_setup_stats(psi_inverse_setup_call, setup_warmup_reps, target_batch_ns,
                                                                    setup_measure_reps, max_calls_per_batch, max_single_call_ns);

        const SetupCall n_inverse_setup_call = [&]() -> Coeff {
            return powmodnaive(static_cast<Coeff>(n), mod - 2, mod);
        };
        const SetupMeasurementResult n_inverse_setup_stats = measure_setup_stats(n_inverse_setup_call, setup_warmup_reps, target_batch_ns,
                                                                  setup_measure_reps, max_calls_per_batch, max_single_call_ns);

        const SetupCall montgomery_common_setup_call = [&]() -> Coeff {
            const Coeff local_n_strike = getnstrike(mod);
            return getr2(mod, local_n_strike);
        };
        const SetupMeasurementResult montgomery_common_setup_stats = measure_setup_stats(montgomery_common_setup_call, setup_warmup_reps, target_batch_ns,
                                                                          setup_measure_reps, max_calls_per_batch, max_single_call_ns);

        const SetupCall psi_bar_setup_call = [&]() -> Coeff {
            // n_strike/r2 gelten hier als schon bekannt (das misst ja
            // montgomery_common_setup oben schon extra), sonst zählt man doppelt
            return monpro(psi, r2, mod, n_strike);
        };
        const SetupMeasurementResult psi_bar_setup_stats = measure_setup_stats(psi_bar_setup_call, setup_warmup_reps, target_batch_ns,
                                                                setup_measure_reps, max_calls_per_batch, max_single_call_ns);

        const SetupCall psi_inverse_bar_setup_call = [&]() -> Coeff {
            return monpro(psi_inverse, r2, mod, n_strike);
        };
        const SetupMeasurementResult psi_inverse_bar_setup_stats = measure_setup_stats(psi_inverse_bar_setup_call, setup_warmup_reps, target_batch_ns,
                                                                        setup_measure_reps, max_calls_per_batch, max_single_call_ns);

        const SetupCall n_inverse_bar_setup_call = [&]() -> Coeff {
            return monpro(n_inverse, r2, mod, n_strike);
        };
        const SetupMeasurementResult n_inverse_bar_setup_stats = measure_setup_stats(n_inverse_bar_setup_call, setup_warmup_reps, target_batch_ns,
                                                                      setup_measure_reps, max_calls_per_batch, max_single_call_ns);

        // gebündelt, GENAUSO wie im alten dilithium_calls.cpp (für 1:1
        // vergleichbarkeit beim validieren), bewusst nicht aus A-G addiert
        const SetupCall global_basic_setup_call = [&]() -> Coeff {
            const Coeff local_psi = getpsi(n, mod);
            return powmodnaive(local_psi, mod - 2, mod);
        };
        const SetupMeasurementResult global_basic_setup_stats = measure_setup_stats(global_basic_setup_call, setup_warmup_reps, target_batch_ns,
                                                                     setup_measure_reps, max_calls_per_batch, max_single_call_ns);

        const SetupCall global_montgomery_setup_call = [&]() -> Coeff {
            const Coeff local_n_strike = getnstrike(mod);
            const Coeff local_r2 = getr2(mod, local_n_strike);
            const Coeff local_psi_bar = monpro(psi, local_r2, mod, local_n_strike);
            const Coeff local_psi_inverse_bar = monpro(psi_inverse, local_r2, mod, local_n_strike);
            return local_psi_bar ^ local_psi_inverse_bar;
        };
        const SetupMeasurementResult global_montgomery_setup_stats = measure_setup_stats(global_montgomery_setup_call, setup_warmup_reps, target_batch_ns,
                                                                          setup_measure_reps, max_calls_per_batch, max_single_call_ns);

        std::cout << "  Setup-Tiers gemessen (psi=" << psi_setup_stats.stats.median
                  << "ns, psi_inv=" << psi_inverse_setup_stats.stats.median
                  << "ns, n_inv=" << n_inverse_setup_stats.stats.median
                  << "ns, mont_common=" << montgomery_common_setup_stats.stats.median << "ns)\n";

        // twiddle-/psi-tabellen, echt gebaut, gehen per referenz an alle
        // warmen ntt/intt lambdas dieses n
        const std::vector<Coeff> twiddles_naive_ntt    = precompute_twiddles_naive(n, mod, psi);
        const std::vector<Coeff> twiddles_naive_intt   = precompute_twiddles_naive(n, mod, psi_inverse);
        const std::vector<Coeff> twiddles_mont_ntt     = precompute_twiddles_montgomery(n, mod, psi_bar, n_strike);
        const std::vector<Coeff> twiddles_mont_intt    = precompute_twiddles_montgomery(n, mod, psi_inverse_bar, n_strike);
        const std::vector<Coeff> twiddles_inplace_ntt  = precompute_twiddles_montgomery_inplace(n, mod, psi_bar, n_strike);
        const std::vector<Coeff> twiddles_inplace_intt = precompute_twiddles_montgomery_inplace(n, mod, psi_inverse_bar, n_strike);
        const std::vector<Coeff> twiddles_bono_ntt     = precompute_twiddles_bono(n, mod, psi_bar, n_strike);
        const std::vector<Coeff> twiddles_bono_intt    = precompute_twiddles_bono(n, mod, psi_inverse_bar, n_strike);

        // eigene tabellen für die plain-montgomery variante (die braucht kein
        // twiddle sondern eine einfache potenztabelle von psi_bar)
        std::vector<Coeff> psi_table_bar_montgomery(2 * n);
        psi_table_bar_montgomery[0] = monpro(1, r2, mod, n_strike);
        for (std::size_t kk = 1; kk < 2 * n; ++kk) {
            psi_table_bar_montgomery[kk] = monpro(psi_table_bar_montgomery[kk - 1], psi_bar, mod, n_strike);
        }
        std::vector<Coeff> psi_exponent_table_bar_montgomery(2 * n);
        psi_exponent_table_bar_montgomery[0] = monpro(1, r2, mod, n_strike);
        for (std::size_t kk = 1; kk < 2 * n; ++kk) {
            psi_exponent_table_bar_montgomery[kk] = monpro(psi_exponent_table_bar_montgomery[kk - 1], psi_inverse_bar, mod, n_strike);
        }

        // pools: pool_a (roh, ntt eingabe), pool_a_hat/pool_b_hat (stand-in
        // für "schon transformiert", intt eingabe bzw ptw operand), pool_b_raw
        // (roh, zweiter operand für die schulbuch referenz naive_mult)
        const std::size_t pool_size = compute_pool_size(n, default_pool_size, min_pool_size, max_pool_bytes);
        std::cout << "  Pool-Groesse: " << pool_size << " Polynome\n";

        const std::vector<Poly> pool_a     = generate_pool(n, mod, pool_size);
        const std::vector<Poly> pool_a_hat = generate_pool(n, mod, pool_size);
        const std::vector<Poly> pool_b_hat = generate_pool(n, mod, pool_size);
        const std::vector<Poly> pool_b_raw = generate_pool(n, mod, pool_size);

        // geteilte, methodenunabhängige messungen: ptw (2 varianten), add,
        // naive_mult (schulbuch referenz)
        const PoolCall ptw_naive_call = [&](std::size_t idx) {
            return pointwise_multiply(pool_a_hat[idx], pool_b_hat[idx], mod);
        };
        const MeasurementResult ptw_naive_result = measure_calls(ptw_naive_call, pool_size, warmup_calls, target_batch_ns,
                                                                   batch_repetitions, max_calls_per_batch, max_single_call_ns);

        const PoolCall ptw_montgomery_call = [&](std::size_t idx) {
            return pointwise_multiply_montgomery(n, pool_a_hat[idx], pool_b_hat[idx], mod, n_strike);
        };
        const MeasurementResult ptw_montgomery_result = measure_calls(ptw_montgomery_call, pool_size, warmup_calls, target_batch_ns,
                                                                        batch_repetitions, max_calls_per_batch, max_single_call_ns);

        const PoolCall add_call = [&](std::size_t idx) {
            return pointwise_add(n, pool_a_hat[idx], pool_b_hat[idx], mod);
        };
        const MeasurementResult add_result = measure_calls(add_call, pool_size, warmup_calls, target_batch_ns,
                                                             batch_repetitions, max_calls_per_batch, max_single_call_ns);

        // naive_mult (O(n^2) schulbuch) nur bis zur grenze messen, sonst dauert das ewig
        const bool skip_naive_mult = (n > max_n_for_quadratic_methods);
        MeasurementResult naive_mult_result{true, 0.0, Stats{}, 0};
        if (!skip_naive_mult) {
            const PoolCall naive_mult_call = [&](std::size_t idx) {
                return multiply_naive_negacyclic(pool_a[idx], pool_b_raw[idx], mod);
            };
            naive_mult_result = measure_calls(naive_mult_call, pool_size, warmup_calls, target_batch_ns,
                                               batch_repetitions, max_calls_per_batch, max_single_call_ns);
        } else {
            std::cout << "  naive_mult (Schulbuch): UEBERSPRUNGEN (n=" << n
                      << " > Grenze " << max_n_for_quadratic_methods << ")\n";
        }

        // jetzt pro methode: tier-2-setup (falls pretwiddle) + warme ntt/intt messen
        for (const auto& method : methods) {
            std::cout << "  --- " << method.name << " ---\n";
            out << n << "," << method.name << "," << (method.uses_montgomery ? 1 : 0) << "," << (method.is_quadratic ? 1 : 0);

            // die basis-setups A-G schreiben, je nachdem ob die methode montgomery braucht oder nicht
            write_setup_result(out, "psi_setup", true, psi_setup_stats, max_single_call_ns, false);
            write_setup_result(out, "psi_inverse_setup", true, psi_inverse_setup_stats, max_single_call_ns, false);
            write_setup_result(out, "n_inverse_setup", true, n_inverse_setup_stats, max_single_call_ns, false);
            write_setup_result(out, "montgomery_common_setup", method.uses_montgomery, montgomery_common_setup_stats, max_single_call_ns, false);
            write_setup_result(out, "psi_bar_setup", method.uses_montgomery, psi_bar_setup_stats, max_single_call_ns, false);
            write_setup_result(out, "psi_inverse_bar_setup", method.uses_montgomery, psi_inverse_bar_setup_stats, max_single_call_ns, false);
            write_setup_result(out, "n_inverse_bar_setup", method.uses_montgomery, n_inverse_bar_setup_stats, max_single_call_ns, false);
            write_setup_result(out, method.name + " Global-Basis-Setup", true, global_basic_setup_stats, max_single_call_ns);
            write_setup_result(out, method.name + " Global-Montgomery-Setup", method.uses_montgomery, global_montgomery_setup_stats, max_single_call_ns);

            const bool skip_method_quadratic = method.is_quadratic && n > max_n_for_quadratic_methods;

            if (skip_method_quadratic) {
                // O(n^2) methode und n ist zu groß, einfach NA reinschreiben
                out << ",NA,NA,NA,NA,NA,NA,NA";  // ntt + ntt_setup
                out << ",NA,NA,NA,NA,NA,NA,NA";  // intt + intt_setup
                std::cout << "    NTT/INTT: UEBERSPRUNGEN (O(n^2)-Methode, n=" << n
                          << " > Grenze " << max_n_for_quadratic_methods << ")\n";
            } else {
                bool has_ntt_setup = false;
                bool has_intt_setup = false;
                SetupMeasurementResult ntt_setup_stats{};
                SetupMeasurementResult intt_setup_stats{};

                // --- NTT ---
                // je nach methode wird ein anderer warmer lambda gebaut, und
                // teils gibt's noch ein eigenes twiddle-tabelle-setup dazu
                PoolCall ntt_call;
                if (method.name == "butterfly_naive_pretwiddle") {
                    ntt_call = [&](std::size_t idx) {
                        return ntt_naive_pretwiddle_warm(n, mod, pool_a[idx], twiddles_naive_ntt);
                    };
                    has_ntt_setup = true;
                    const SetupCall setup_call = [&]() -> Coeff {
                        const std::vector<Coeff> tw = precompute_twiddles_naive(n, mod, psi);
                        return tw.empty() ? Coeff{0} : tw[0];
                    };
                    ntt_setup_stats = measure_setup_stats(setup_call, setup_warmup_reps, target_batch_ns,
                                                           setup_measure_reps, max_calls_per_batch, max_single_call_ns);
                } else if (method.name == "butterfly_montgomery_pretwiddle") {
                    ntt_call = [&](std::size_t idx) {
                        return ntt_montgomery_pretwiddle_warm(n, mod, pool_a[idx], n_strike, r2, twiddles_mont_ntt);
                    };
                    has_ntt_setup = true;
                    const SetupCall setup_call = [&]() -> Coeff {
                        const std::vector<Coeff> tw = precompute_twiddles_montgomery(n, mod, psi_bar, n_strike);
                        return tw.empty() ? Coeff{0} : tw[0];
                    };
                    ntt_setup_stats = measure_setup_stats(setup_call, setup_warmup_reps, target_batch_ns,
                                                           setup_measure_reps, max_calls_per_batch, max_single_call_ns);
                } else if (method.name == "butterfly_montgomery_inplace_pretwiddle") {
                    ntt_call = [&](std::size_t idx) {
                        return ntt_inplace_pretwiddle_warm(n, mod, pool_a[idx], n_strike, r2, twiddles_inplace_ntt);
                    };
                    has_ntt_setup = true;
                    const SetupCall setup_call = [&]() -> Coeff {
                        const std::vector<Coeff> tw = precompute_twiddles_montgomery_inplace(n, mod, psi_bar, n_strike);
                        return tw.empty() ? Coeff{0} : tw[0];
                    };
                    ntt_setup_stats = measure_setup_stats(setup_call, setup_warmup_reps, target_batch_ns,
                                                           setup_measure_reps, max_calls_per_batch, max_single_call_ns);
                } else if (method.name == "butterfly_montgomery_inplace_pretwiddle_BONO") {
                    ntt_call = [&](std::size_t idx) {
                        return ntt_bono_pretwiddle_warm(n, mod, pool_a[idx], n_strike, r2, twiddles_bono_ntt);
                    };
                    has_ntt_setup = true;
                    const SetupCall setup_call = [&]() -> Coeff {
                        const std::vector<Coeff> tw = precompute_twiddles_bono(n, mod, psi_bar, n_strike);
                        return tw.empty() ? Coeff{0} : tw[0];
                    };
                    ntt_setup_stats = measure_setup_stats(setup_call, setup_warmup_reps, target_batch_ns,
                                                           setup_measure_reps, max_calls_per_batch, max_single_call_ns);
                } else if (method.name == "butterfly_montgomery") {
                    ntt_call = [&](std::size_t idx) {
                        return ntt_butterfly_montgomery_warm(n, mod, pool_a[idx], n_strike, r2, psi_bar);
                    };
                    // kein eigenes setup hier: einziger posten war psi_bar, das steckt schon in tier E/global_montgomery
                } else if (method.name == "butterfly_montgomery_inplace") {
                    ntt_call = [&](std::size_t idx) {
                        return ntt_inplace_montgomery_warm(n, mod, pool_a[idx], n_strike, r2, psi_bar);
                    };
                } else if (method.name == "montgomery") {
                    ntt_call = [&](std::size_t idx) {
                        return ntt_montgomery_naive_warm(n, mod, pool_a[idx], n_strike, r2, psi_table_bar_montgomery);
                    };
                    has_ntt_setup = true;
                    const SetupCall setup_call = [&]() -> Coeff {
                        std::vector<Coeff> tbl(2 * n);
                        tbl[0] = monpro(1, r2, mod, n_strike);
                        for (std::size_t kk = 1; kk < 2 * n; ++kk) {
                            tbl[kk] = monpro(tbl[kk - 1], psi_bar, mod, n_strike);
                        }
                        return tbl[2 * n - 1];
                    };
                    ntt_setup_stats = measure_setup_stats(setup_call, setup_warmup_reps, target_batch_ns,
                                                           setup_measure_reps, max_calls_per_batch, max_single_call_ns);
                } else {
                    // naive, butterfly_naive: kein montgomery-setup vorhanden, direkt die fn aus der tabelle nehmen
                    ntt_call = [&](std::size_t idx) {
                        return method.ntt_fn(n, mod, pool_a[idx], psi);
                    };
                }
                const MeasurementResult ntt_result = measure_calls(ntt_call, pool_size, warmup_calls, target_batch_ns,
                                                                     batch_repetitions, max_calls_per_batch, max_single_call_ns);
                write_result(out, method.name + " NTT", ntt_result, max_single_call_ns);
                write_setup_result(out, method.name + " NTT-Setup", has_ntt_setup, ntt_setup_stats, max_single_call_ns);

                // --- INTT, genau das gleiche schema wie oben bei NTT nur andersrum ---
                PoolCall intt_call;
                if (method.name == "butterfly_naive_pretwiddle") {
                    intt_call = [&](std::size_t idx) {
                        return intt_naive_pretwiddle_warm(n, mod, pool_a_hat[idx], twiddles_naive_intt, n_inverse);
                    };
                    has_intt_setup = true;
                    const SetupCall setup_call = [&]() -> Coeff {
                        const std::vector<Coeff> tw = precompute_twiddles_naive(n, mod, psi_inverse);
                        return tw.empty() ? Coeff{0} : tw[0];
                    };
                    intt_setup_stats = measure_setup_stats(setup_call, setup_warmup_reps, target_batch_ns,
                                                            setup_measure_reps, max_calls_per_batch, max_single_call_ns);
                } else if (method.name == "butterfly_montgomery_pretwiddle") {
                    intt_call = [&](std::size_t idx) {
                        return intt_montgomery_pretwiddle_warm(n, mod, pool_a_hat[idx], n_strike, n_inverse_bar, twiddles_mont_intt);
                    };
                    has_intt_setup = true;
                    const SetupCall setup_call = [&]() -> Coeff {
                        const std::vector<Coeff> tw = precompute_twiddles_montgomery(n, mod, psi_inverse_bar, n_strike);
                        return tw.empty() ? Coeff{0} : tw[0];
                    };
                    intt_setup_stats = measure_setup_stats(setup_call, setup_warmup_reps, target_batch_ns,
                                                            setup_measure_reps, max_calls_per_batch, max_single_call_ns);
                } else if (method.name == "butterfly_montgomery_inplace_pretwiddle") {
                    intt_call = [&](std::size_t idx) {
                        return intt_inplace_pretwiddle_warm(n, mod, pool_a_hat[idx], n_strike, n_inverse_bar, twiddles_inplace_intt);
                    };
                    has_intt_setup = true;
                    const SetupCall setup_call = [&]() -> Coeff {
                        const std::vector<Coeff> tw = precompute_twiddles_montgomery_inplace(n, mod, psi_inverse_bar, n_strike);
                        return tw.empty() ? Coeff{0} : tw[0];
                    };
                    intt_setup_stats = measure_setup_stats(setup_call, setup_warmup_reps, target_batch_ns,
                                                            setup_measure_reps, max_calls_per_batch, max_single_call_ns);
                } else if (method.name == "butterfly_montgomery_inplace_pretwiddle_BONO") {
                    intt_call = [&](std::size_t idx) {
                        return intt_bono_pretwiddle_warm(n, mod, pool_a_hat[idx], n_strike, n_inverse_bar, twiddles_bono_intt);
                    };
                    has_intt_setup = true;
                    const SetupCall setup_call = [&]() -> Coeff {
                        const std::vector<Coeff> tw = precompute_twiddles_bono(n, mod, psi_inverse_bar, n_strike);
                        return tw.empty() ? Coeff{0} : tw[0];
                    };
                    intt_setup_stats = measure_setup_stats(setup_call, setup_warmup_reps, target_batch_ns,
                                                            setup_measure_reps, max_calls_per_batch, max_single_call_ns);
                } else if (method.name == "butterfly_montgomery") {
                    intt_call = [&](std::size_t idx) {
                        return intt_butterfly_montgomery_warm(n, mod, pool_a_hat[idx], n_strike, psi_inverse_bar, n_inverse_bar);
                    };
                } else if (method.name == "butterfly_montgomery_inplace") {
                    intt_call = [&](std::size_t idx) {
                        return intt_inplace_montgomery_warm(n, mod, pool_a_hat[idx], n_strike, psi_inverse_bar, n_inverse_bar);
                    };
                } else if (method.name == "montgomery") {
                    intt_call = [&](std::size_t idx) {
                        return intt_montgomery_naive_warm(n, mod, pool_a_hat[idx], n_strike, n_inverse_bar, psi_exponent_table_bar_montgomery);
                    };
                    has_intt_setup = true;
                    const SetupCall setup_call = [&]() -> Coeff {
                        std::vector<Coeff> tbl(2 * n);
                        tbl[0] = monpro(1, r2, mod, n_strike);
                        for (std::size_t kk = 1; kk < 2 * n; ++kk) {
                            tbl[kk] = monpro(tbl[kk - 1], psi_inverse_bar, mod, n_strike);
                        }
                        return tbl[2 * n - 1];
                    };
                    intt_setup_stats = measure_setup_stats(setup_call, setup_warmup_reps, target_batch_ns,
                                                            setup_measure_reps, max_calls_per_batch, max_single_call_ns);
                } else {
                    intt_call = [&](std::size_t idx) {
                        return method.intt_fn(n, mod, pool_a_hat[idx], psi);
                    };
                }
                const MeasurementResult intt_result = measure_calls(intt_call, pool_size, warmup_calls, target_batch_ns,
                                                                      batch_repetitions, max_calls_per_batch, max_single_call_ns);
                write_result(out, method.name + " INTT", intt_result, max_single_call_ns);
                write_setup_result(out, method.name + " INTT-Setup", has_intt_setup, intt_setup_stats, max_single_call_ns);
            }

            // ptw (je nachdem normal oder montgomery variante), add, naive_mult
            // - sind ja methodenunabhängig, wurden oben schon einmal gemessen
            const MeasurementResult& ptw_result_for_method =
                method.uses_montgomery ? ptw_montgomery_result : ptw_naive_result;
            write_result(out, method.name + " ptw", ptw_result_for_method, max_single_call_ns, false);
            write_result(out, method.name + " add", add_result, max_single_call_ns, false);
            write_result(out, method.name + " naive_mult", naive_mult_result, max_single_call_ns, false);

            out << "\n";
        }

        std::cout << "\n";
    }

    out.close();
    std::cout << "Fertig! Ergebnisse stehen in: " << filename << "\n";

    return 0;
}