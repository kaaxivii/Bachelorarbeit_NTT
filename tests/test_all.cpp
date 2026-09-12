//test_all
#include <iostream>
#include <string>
#include <optional>
#include <functional>
#include <vector>
#include "multiply_naive.h"
#include "INTT_psi_naive.h"
#include "getter_functions.h"
#include "multiply_NTT.h"
#include "mod_arith_montgomery.h"
#include "INTT_psi_butterfly_naive.h"
#include "INTT_psi_montgomery_naive.h"
#include "INTT_psi_butterfly_montgomery.h"
#include "INTT_psi_butterfly_montgomery_inplace.h"
#include "INTT_psi_butterfly_montgomery_inplace_pretwiddle.h"
#include "INTT_psi_butterfly_montgomery_inplace_pretwiddle_BONO.h"
#include "INTT_psi_butterfly_montgomery_pretwiddle.h"
#include "INTT_psi_butterfly_naive_pretwiddle.h"

// testet alle ntt/intt varianten gegeneinander (rundreise ntt->intt) und
// prüft multiply_NTT für alle varianten gegen multiply_naive, auch mit
// wraparound. am ende wird ausgegeben wie viele tests durchgelaufen sind.

namespace {

int tests_run = 0;
int tests_failed = 0;

// alle namen der varianten, muss zu den spaltennamen im benchmark-csv passen
const std::vector<std::string> ntt_variants = {
    "naive",
    "montgomery_naive",
    "butterfly_naive",
    "butterfly_naive_pretwiddle",
    "butterfly_montgomery",
    "butterfly_montgomery_pretwiddle",
    "butterfly_montgomery_inplace",
    "butterfly_montgomery_inplace_pretwiddle",
    "butterfly_montgomery_inplace_BONOTrick"
};

// kleiner helper, zählt mit und printet ob ok oder nicht
void check(bool condition, const std::string& name) {
    ++tests_run;
    if (condition) {
        std::cout << "OK:   " << name << "\n";
    } else {
        ++tests_failed;
        std::cout << "FAIL: " << name << "\n";
    }
}

// einheitlicher funktionstyp für alle ntt/intt varianten, damit man sie
// alle über denselben test-runner schicken kann
using NTTFunc = std::function<Poly(std::size_t, Coeff, const Poly&, Coeff)>;

// ein test: optional gegen erwartetes ergebnis prüfen, und IMMER die
// rundreise prüfen (intt(ntt(a)) muss wieder a ergeben)
void run_ntt_test(const std::string& funcname,
                   const NTTFunc &ntt, const NTTFunc &intt,
                   std::size_t n, Coeff mod, Coeff psi,
                   const Poly& a,
                   const std::optional<Poly> &expected = std::nullopt) {
    const Poly out = ntt(n, mod, a, psi);
    const std::string context = ": n=" + std::to_string(n) + ", q=" + std::to_string(mod);

    if (expected.has_value()) {
        check(out == expected.value(), funcname + context);
    }
    check(intt(n, mod, out, psi) == a, "Rundreise (" + funcname + ")" + context);
}

// testet multiply_NTT für eine variante gegen multiply_naive.
// a und b müssen so klein sein, dass das ergebnis kürzer als n bleibt,
// sonst stimmt zyklisch vs linear nicht mehr überein (kein wraparound hier)
auto run_multiply_ntt_test(const std::string &whichNTT, Coeff psi,
                           const Poly &a, const Poly &b) -> void {
    std::size_t n = 256;
    Coeff mod = 8380417;
    const Poly reference = multiply_naive(a, b, mod);
    const Poly result = multiply_NTT(a, b, mod, psi, whichNTT);

    bool ok = (result.size() <= reference.size());
    for (std::size_t i = 0; ok && i < result.size(); ++i) {
        if (reference[i] != result[i]) {
            ok = false;
        }
    }
    check(ok, "multiply_NTT(\"" + whichNTT + "\") == multiply_naive, n=" + std::to_string(n));
}

// wraparound-fall: referenz ist hier multiply_NTT mit "naive", weil die
// naive ntt/intt schon anderswo per handrechnung abgesichert ist. checkt
// also nur ob alle varianten untereinander konsistent sind wenn wirklich
// umgeklappt wird
void run_multiply_ntt_wraparound_test(const std::string& whichNTT,Coeff psi,
                                        const Poly& a, const Poly& b) {
    std::size_t n = 256;
    Coeff mod = 8380417;
    const Poly reference = multiply_NTT(a, b, mod, psi, "naive");
    const Poly result = multiply_NTT(a, b, mod, psi, whichNTT);
    check(result == reference,
          "multiply_NTT(\"" + whichNTT + R"(") == multiply_NTT("naive") [Wraparound], n=)" + std::to_string(n));
}

}

int main() {
    constexpr Coeff mod = 8380417;
    constexpr std::size_t big_n = 256;

    // psi und poly einmal fest, damit alle methoden mit den exakt gleichen
    // werten verglichen werden (sonst is der vergleich nicht fair)
    const Coeff big_psi = getpsi(big_n, mod);
    const Poly big_a = getrandompoly(big_n, mod);

    // ------------------------------------------------------------------
    // NTT_psi_naive / INTT_psi_naive
    // ------------------------------------------------------------------
    // kleine handgerechnete beispiele plus einmal der große zufalls-test
    run_ntt_test("NTT_naive", NTT_psi_naive, INTT_psi_naive, 1, 5, getpsi(1, 5), Poly{3}, Poly{3});
    run_ntt_test("NTT_naive", NTT_psi_naive, INTT_psi_naive, 2, 5, 2, Poly{1, 2}, Poly{0, 2});
    run_ntt_test("NTT_naive", NTT_psi_naive, INTT_psi_naive, 2, 5, 2, Poly{3, 4}, Poly{1, 0});
    run_ntt_test("NTT_naive", NTT_psi_naive, INTT_psi_naive, 4, 17, 2, Poly{1, 2, 3, 4});
    run_ntt_test("NTT_naive", NTT_psi_naive, INTT_psi_naive, 4, 17, 2, Poly{0, 0, 0, 0}, Poly{0, 0, 0, 0});
    run_ntt_test("NTT_naive", NTT_psi_naive, INTT_psi_naive, big_n, mod, big_psi, big_a);

    // ------------------------------------------------------------------
    // NTT_psi_Butterfly / INTT_psi_Butterfly
    // ------------------------------------------------------------------
    run_ntt_test("NTT_Butterfly", NTT_psi_Butterfly, INTT_psi_Butterfly, 1, 5, getpsi(1, 5), Poly{3}, Poly{3});
    run_ntt_test("NTT_Butterfly", NTT_psi_Butterfly, INTT_psi_Butterfly, 2, 5, 2, Poly{1, 2}, Poly{0, 2});
    run_ntt_test("NTT_Butterfly", NTT_psi_Butterfly, INTT_psi_Butterfly, 2, 5, 2, Poly{3, 4}, Poly{1, 0});
    run_ntt_test("NTT_Butterfly", NTT_psi_Butterfly, INTT_psi_Butterfly, 4, 17, 2, Poly{1, 2, 3, 4});
    run_ntt_test("NTT_Butterfly", NTT_psi_Butterfly, INTT_psi_Butterfly, 4, 17, 2, Poly{0, 0, 0, 0}, Poly{0, 0, 0, 0});
    run_ntt_test("NTT_Butterfly", NTT_psi_Butterfly, INTT_psi_Butterfly, big_n, mod, big_psi, big_a);

    // ------------------------------------------------------------------
    // NTT_psi_montgomery / INTT_psi_montgomery
    // ------------------------------------------------------------------
    run_ntt_test("NTT_montgomery", NTT_psi_montgomery, INTT_psi_montgomery, 1, 5, getpsi(1, 5), Poly{3}, Poly{3});
    run_ntt_test("NTT_montgomery", NTT_psi_montgomery, INTT_psi_montgomery, 2, 5, 2, Poly{1, 2}, Poly{0, 2});
    run_ntt_test("NTT_montgomery", NTT_psi_montgomery, INTT_psi_montgomery, 2, 5, 2, Poly{3, 4}, Poly{1, 0});
    run_ntt_test("NTT_montgomery", NTT_psi_montgomery, INTT_psi_montgomery, 4, 17, 2, Poly{1, 2, 3, 4});
    run_ntt_test("NTT_montgomery", NTT_psi_montgomery, INTT_psi_montgomery, 4, 17, 2, Poly{0, 0, 0, 0}, Poly{0, 0, 0, 0});
    run_ntt_test("NTT_montgomery", NTT_psi_montgomery, INTT_psi_montgomery, big_n, mod, big_psi, big_a);

    // ------------------------------------------------------------------
    // NTT_psi_Butterfly_Montgomery / INTT_psi_Butterfly_Montgomery
    // ------------------------------------------------------------------
    run_ntt_test("NTT_Butterfly_Montgomery", NTT_psi_Butterfly_Montgomery, INTT_psi_Butterfly_Montgomery, 1, 5, getpsi(1, 5), Poly{3}, Poly{3});
    run_ntt_test("NTT_Butterfly_Montgomery", NTT_psi_Butterfly_Montgomery, INTT_psi_Butterfly_Montgomery, 2, 5, 2, Poly{1, 2}, Poly{0, 2});
    run_ntt_test("NTT_Butterfly_Montgomery", NTT_psi_Butterfly_Montgomery, INTT_psi_Butterfly_Montgomery, 2, 5, 2, Poly{3, 4}, Poly{1, 0});
    run_ntt_test("NTT_Butterfly_Montgomery", NTT_psi_Butterfly_Montgomery, INTT_psi_Butterfly_Montgomery, 4, 17, 2, Poly{1, 2, 3, 4});
    run_ntt_test("NTT_Butterfly_Montgomery", NTT_psi_Butterfly_Montgomery, INTT_psi_Butterfly_Montgomery, 4, 17, 2, Poly{0, 0, 0, 0}, Poly{0, 0, 0, 0});
    run_ntt_test("NTT_Butterfly_Montgomery", NTT_psi_Butterfly_Montgomery, INTT_psi_Butterfly_Montgomery, big_n, mod, big_psi, big_a);

    // ------------------------------------------------------------------
    // NTT_psi_Butterfly_Montgomery_inplace / INTT_psi_Butterfly_Montgomery_inplace
    // ------------------------------------------------------------------
    run_ntt_test("NTT_Butterfly_Montgomery_inplace", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace, 1, 5, getpsi(1, 5), Poly{3}, Poly{3});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace, 2, 5, 2, Poly{1, 2}, Poly{0, 2});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace, 2, 5, 2, Poly{3, 4}, Poly{1, 0});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace, 4, 17, 2, Poly{1, 2, 3, 4});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace, 4, 17, 2, Poly{0, 0, 0, 0}, Poly{0, 0, 0, 0});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace, big_n, mod, big_psi, big_a);

    // ------------------------------------------------------------------
    // NTT_psi_Butterfly_Montgomery_inplace / INTT_..._without_powmodnaive
    // ------------------------------------------------------------------
    // gleiche ntt wie oben, nur mit der intt variante ohne powmodnaive drin
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_without_powmodnaive", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace_without_powmodnaive, 1, 5, getpsi(1, 5), Poly{3}, Poly{3});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_without_powmodnaive", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace_without_powmodnaive, 2, 5, 2, Poly{1, 2}, Poly{0, 2});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_without_powmodnaive", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace_without_powmodnaive, 2, 5, 2, Poly{3, 4}, Poly{1, 0});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_without_powmodnaive", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace_without_powmodnaive, 4, 17, 2, Poly{1, 2, 3, 4});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_without_powmodnaive", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace_without_powmodnaive, 4, 17, 2, Poly{0, 0, 0, 0}, Poly{0, 0, 0, 0});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_without_powmodnaive", NTT_psi_Butterfly_Montgomery_inplace, INTT_psi_Butterfly_Montgomery_inplace_without_powmodnaive, big_n, mod, big_psi, big_a);

    // ------------------------------------------------------------------
    // NTT_psi_Butterfly_Montgomery_inplace_pretwiddle / INTT_...
    // ------------------------------------------------------------------
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_pretwiddle", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle, 1, 5, getpsi(1, 5), Poly{3}, Poly{3});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_pretwiddle", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle, 2, 5, 2, Poly{1, 2}, Poly{0, 2});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_pretwiddle", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle, 2, 5, 2, Poly{3, 4}, Poly{1, 0});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_pretwiddle", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle, 4, 17, 2, Poly{1, 2, 3, 4});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_pretwiddle", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle, 4, 17, 2, Poly{0, 0, 0, 0}, Poly{0, 0, 0, 0});
    run_ntt_test("NTT_Butterfly_Montgomery_inplace_pretwiddle", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle, big_n, mod, big_psi, big_a);

    // ------------------------------------------------------------------
    // NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO / INTT_...
    // ------------------------------------------------------------------
    run_ntt_test("NTT_..._BONO", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, 1, 5, getpsi(1, 5), Poly{3}, Poly{3});
    run_ntt_test("NTT_..._BONO", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, 2, 5, 2, Poly{1, 2}, Poly{0, 2});
    run_ntt_test("NTT_..._BONO", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, 2, 5, 2, Poly{3, 4}, Poly{1, 0});
    run_ntt_test("NTT_..._BONO", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, 4, 17, 2, Poly{1, 2, 3, 4});
    run_ntt_test("NTT_..._BONO", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, 4, 17, 2, Poly{0, 0, 0, 0}, Poly{0, 0, 0, 0});
    run_ntt_test("NTT_..._BONO", NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO, big_n, mod, big_psi, big_a);

    // ------------------------------------------------------------------
    // NTT_psi_Butterfly_pretwiddle / INTT_psi_Butterfly_pretwiddle
    // ------------------------------------------------------------------
    run_ntt_test("NTT_Butterfly_pretwiddle", NTT_psi_Butterfly_pretwiddle, INTT_psi_Butterfly_pretwiddle, 1, 5, getpsi(1, 5), Poly{3}, Poly{3});
    run_ntt_test("NTT_Butterfly_pretwiddle", NTT_psi_Butterfly_pretwiddle, INTT_psi_Butterfly_pretwiddle, 2, 5, 2, Poly{1, 2}, Poly{0, 2});
    run_ntt_test("NTT_Butterfly_pretwiddle", NTT_psi_Butterfly_pretwiddle, INTT_psi_Butterfly_pretwiddle, 2, 5, 2, Poly{3, 4}, Poly{1, 0});
    run_ntt_test("NTT_Butterfly_pretwiddle", NTT_psi_Butterfly_pretwiddle, INTT_psi_Butterfly_pretwiddle, 4, 17, 2, Poly{1, 2, 3, 4});
    run_ntt_test("NTT_Butterfly_pretwiddle", NTT_psi_Butterfly_pretwiddle, INTT_psi_Butterfly_pretwiddle, 4, 17, 2, Poly{0, 0, 0, 0}, Poly{0, 0, 0, 0});
    run_ntt_test("NTT_Butterfly_pretwiddle", NTT_psi_Butterfly_pretwiddle, INTT_psi_Butterfly_pretwiddle, big_n, mod, big_psi, big_a);

    // ------------------------------------------------------------------
    // NTT_psi_butterfly_montgomery_pretwiddle / INTT_psi_butterfly_montgomery_pretwiddle
    // ------------------------------------------------------------------
    run_ntt_test("NTT_butterfly_montgomery_pretwiddle", NTT_psi_butterfly_montgomery_pretwiddle, INTT_psi_butterfly_montgomery_pretwiddle, 1, 5, getpsi(1, 5), Poly{3}, Poly{3});
    run_ntt_test("NTT_butterfly_montgomery_pretwiddle", NTT_psi_butterfly_montgomery_pretwiddle, INTT_psi_butterfly_montgomery_pretwiddle, 2, 5, 2, Poly{1, 2}, Poly{0, 2});
    run_ntt_test("NTT_butterfly_montgomery_pretwiddle", NTT_psi_butterfly_montgomery_pretwiddle, INTT_psi_butterfly_montgomery_pretwiddle, 2, 5, 2, Poly{3, 4}, Poly{1, 0});
    run_ntt_test("NTT_butterfly_montgomery_pretwiddle", NTT_psi_butterfly_montgomery_pretwiddle, INTT_psi_butterfly_montgomery_pretwiddle, 4, 17, 2, Poly{1, 2, 3, 4});
    run_ntt_test("NTT_butterfly_montgomery_pretwiddle", NTT_psi_butterfly_montgomery_pretwiddle, INTT_psi_butterfly_montgomery_pretwiddle, 4, 17, 2, Poly{0, 0, 0, 0}, Poly{0, 0, 0, 0});
    run_ntt_test("NTT_butterfly_montgomery_pretwiddle", NTT_psi_butterfly_montgomery_pretwiddle, INTT_psi_butterfly_montgomery_pretwiddle, big_n, mod, big_psi, big_a);

    // test für die reine montgomery-multiplikation, einfach gegen normales % rechnen
    {
        Coeff n_strike = getnstrike(mod);
        Coeff r2 = getr2(mod, n_strike);
        Poly a = getrandompoly(256, mod);
        Poly b = getrandompoly(256, mod);
        check((a[0] * b[0] % mod) == mulmodmontgomery(a[0], b[0], mod, n_strike, r2), "mod_arith_montgomery, n=256");
    }

    // test: multiply_NTT (alle varianten) gegen multiply_naive, ohne wraparound
    {
        constexpr std::size_t n = 256;
        const Coeff psi = getpsi(n, mod);

        // fall 1: ganz kleine polynome, grad 1
        Poly a1(n, 0);
        a1[0] = 1;
        a1[1] = 2;
        Poly b1(n, 0);
        b1[0] = 3;
        b1[1] = 1;

        // fall 2: etwas größere polynome (grad 9), aber 2*9=18 immer noch << n=256,
        // also kein umklappen zu erwarten
        Poly a2(n, 0);
        Poly b2(n, 0);
        for (std::size_t i = 0; i < 10; ++i) {
            a2[i] = i + 1;
            b2[i] = 10 - i;
        }

        for (const auto& variant : ntt_variants) {
            run_multiply_ntt_test(variant, psi, a1, b1);
            run_multiply_ntt_test(variant, psi, a2, b2);
        }
    }

    // test: multiply_NTT (alle varianten) im wraparound-fall, gegen "naive"
    {
        constexpr std::size_t n = 256;
        const Coeff psi = getpsi(n, mod);

        // große dichte zufallspolynome, damit garantiert umgeklappt wird
        const Poly a_full = getrandompoly(n, mod);
        const Poly b_full = getrandompoly(n, mod);

        for (const auto& variant : ntt_variants) {
            run_multiply_ntt_wraparound_test(variant, psi, a_full, b_full);
        }
    }

    // ein paar einfache handgestrickte tests für multiply_naive selbst
    {
        const Poly a = {1, 2};
        const Poly b = {3, 4};
        const Poly expected = {3, 10, 8};
        check(multiply_naive(a, b, mod) == expected, "einfaches Beispiel");
    }
    {
        const Poly a = {1, 2, 3};
        const Poly b = {0};
        const Poly expected = {0, 0, 0};
        check(multiply_naive(a, b, mod) == expected, "Multiplikation mit Null");
    }
    {
        constexpr Poly a = {};
        const Poly b = {1, 2};
        check(multiply_naive(a, b, mod).empty(), "leeres Polynom");
    }
    {
        // check ob overflow bei großen werten sauber abgefangen wird
        constexpr Coeff big = mod - 1;
        const Poly a = {big};
        const Poly b = {big};
        const Poly expected = {1};
        check(multiply_naive(a, b, mod) == expected, "Overflow-Schutz bei grossen Werten");
    }
    {
        const Poly a = {5, 7, 9};
        const Poly b = {1};
        check(multiply_naive(a, b, mod) == a, "Multiplikation mit Eins-Polynom");
    }

    // zusammenfassung am ende ausgeben
    std::cout << "\n" << (tests_run - tests_failed) << "/" << tests_run
               << " Tests bestanden.\n";

    return tests_failed == 0 ? 0 : 1;
}