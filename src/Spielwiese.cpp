//Spielwiese
#include <iostream>
#include <vector>
#include <string>
#include <functional>
#include <chrono>
#include <algorithm>
#include <iomanip>

#include "getter_functions.h"
#include "multiply_naive.h"
#include "multiply_NTT.h"
#include "INTT_psi_naive.h"
#include "INTT_psi_montgomery_naive.h"
#include "INTT_psi_butterfly_naive.h"
#include "INTT_psi_butterfly_montgomery.h"
#include "INTT_psi_butterfly_montgomery_inplace.h"

//Spielwiese, was geht, was geht wie wie machen wirs?

// einfacher erster zeitvergleich, noch ohne das ganze warmup/kalibrierungs-
// gedöns aus den späteren benchmark-dateien: einfach 1000x hintereinander
// ausführen, durchschnitt bilden, sortiert nach geschwindigkeit ausgeben.
// zwei vergleiche: einmal nur die reine ntt(a)-berechnung für ein paar
// varianten, einmal die komplette polynom-multiplikation (ntt->pointwise->intt)
// gegen die schulbuch-methode

// ein benchmark besteht aus nem namen (für die ausgabe) und ner funktion,
// die bei jedem aufruf genau einen durchlauf der zu messenden berechnung ausführt
struct Benchmark {
    std::string name;
    std::function<void()> run;
};

// führt "run" genau "iterations" mal aus und liefert die durchschnittliche
// dauer eines durchlaufs in mikrosekunden
double average_duration_us(const std::function<void()> &run, const int iterations) {
    const auto start = std::chrono::steady_clock::now();
    for (int i = 0; i < iterations; ++i) {
        run();
    }
    const auto end = std::chrono::steady_clock::now();
    const auto total_us =
        std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    return static_cast<double>(total_us) / iterations;
}

// misst alle "benchmarks", sortiert sie nach geschwindigkeit (schnellste
// zuerst) und gibt ne tabelle inklusive speedup gegenüber der langsamsten
// methode aus
void run_comparison(const std::vector<Benchmark> &benchmarks, const int iterations, const std::string &title) {
    std::vector<std::pair<std::string, double>> results;
    results.reserve(benchmarks.size());

    for (const auto &b : benchmarks) {
        results.emplace_back(b.name, average_duration_us(b.run, iterations));
    }

    std::ranges::sort(results,
                      [](const auto &lhs, const auto &rhs) { return lhs.second < rhs.second; });

    const double slowest = results.back().second;

    std::cout << "\n=== " << title << " (" << iterations << " Durchlaeufe, Durchschnitt) ===\n";
    std::cout << std::left << std::setw(80) << "Methode"
              << std::right << std::setw(14) << "Zeit (us)" //us sind mikrosekunden
              << std::setw(12) << "Speedup" << "\n";

    for (const auto &[name, us] : results) {
        std::cout << std::left << std::setw(80) << name
                  << std::right << std::setw(14) << std::fixed << std::setprecision(2) << us
                  << std::setw(12) << std::fixed << std::setprecision(2) << (slowest / us) << "x\n";
    }
}

int main() {
    // parameter wie bei dilithium round 3
    constexpr std::size_t n = 256;
    constexpr Coeff mod = 8380417;

    const Coeff psi = getpsi(n, mod);
    const Poly a = getrandompoly(n, mod);
    const Poly b = getrandompoly(n, mod);

    constexpr int iterations = 1000;

    // ---------- zeitvergleich 1: reine ntt(a)-berechnung ----------
    const std::vector<Benchmark> ntt_benchmarks = {
        {"NTT naiv",                              [&] { NTT_psi_naive(n, mod, a, psi); }},
        {"NTT Montgomery",                         [&] { NTT_psi_montgomery(n, mod, a, psi); }},
        {"NTT Butterfly (naiv)",                   [&] { NTT_psi_Butterfly(n, mod, a, psi); }},
        {"NTT Butterfly + Montgomery",              [&] { NTT_psi_Butterfly_Montgomery(n, mod, a, psi); }},
        {"NTT Butterfly + Montgomery (inplace)",    [&] { NTT_psi_Butterfly_Montgomery_inplace(n, mod, a, psi); }},
    };
    run_comparison(ntt_benchmarks, iterations, "NTT(a)");

    // ---------- zeitvergleich 2: komplette polynom-multiplikation ----------
    const std::vector<Benchmark> multiply_benchmarks = {
        {"Multiplikation naiv (Schulmethode)",                        [&] { multiply_naive(a, b, mod); }},
        {"Multiplikation via NTT naiv",                               [&] { multiply_NTT(a, b, mod, psi, "naive"); }},
        {"Multiplikation via NTT Montgomery",                         [&] { multiply_NTT(a, b, mod, psi, "montgomery_naive"); }},
        {"Multiplikation via NTT Butterfly (naiv)",                   [&] { multiply_NTT(a, b, mod, psi, "butterfly_naive"); }},
        {"Multiplikation via NTT Butterfly + Montgomery",             [&] { multiply_NTT(a, b, mod, psi, "butterfly_montgomery"); }},
        {"Multiplikation via NTT Butterfly + Montgomery (inplace)",   [&] { multiply_NTT(a, b, mod, psi, "butterfly_montgomery_inplace"); }},
        {"Multiplikation via NTT Butterfly + Montgomery (inplace) + Bo/No Trick",   [&] { multiply_NTT(a, b, mod, psi, "butterfly_montgomery_inplace_BONOTrick"); }},
    };
    run_comparison(multiply_benchmarks, iterations, "Polynom-Multiplikation");

    // spielerei/schnelltest am ende, sinnlos große werte um zu schauen obs nicht crasht
    std::cout << getpsi(72057594037927936,4179340454199820289);
}