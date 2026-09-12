//INTT_psi_montgomery_naive
#include "INTT_psi_montgomery_naive.h"
#include "mod_arith_naive.h"       // (nur fuer Index-Rechnung)
#include "mod_arith_montgomery.h"

// ganz normale O(n^2) schulbuch-ntt/intt (doppelschleife, keine
// butterfly-rekursion), aber mit montgomery-multiplikation statt
// divisionsbasierter modulo-reduktion für die koeffizienten. mathematisch
// identisch zu NTT_psi_naive/INTT_psi_naive, nur läuft jede koeffizienten-
// multiplikation über monpro statt mulmodnaive. die index-arithmetik (das m
// in der inneren schleife) hat nix mit q zu tun und bleibt ganz normal.
// voraussetzungen wie bei den naiven varianten: mod=q prim, ungerade,
// q < 2^63, q ≡ 1 (mod 2n), psi ist ne 2n-te einheitswurzel in Z_q, a.size()==n

Poly NTT_psi_montgomery(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {
    Poly result(n, 0);

    // einmalige montgomery-vorbereitung für dieses mod
    const Coeff n_strike = getnstrike(mod);
    const Coeff r2 = getr2(mod, n_strike);

    // a in den montgomery-bereich überführen: a_bar[i] = a[i] * r mod q
    Poly a_bar(n);
    for (std::size_t i = 0; i < n; ++i) {
        a_bar[i] = monpro(a[i], r2, mod, n_strike);
    }
    const Coeff psi_bar = monpro(psi, r2, mod, n_strike);

    // tabelle psi^x im montgomery-bereich vorbereiten (x = 0..2n-1).
    // psi_table_bar[0] = montgomery-form von 1, danach jeweils *psi_bar via
    // monpro (monpro zweier montgomery-werte ergibt wieder nen korrekten
    // montgomery-wert, ohne dass man zwischendurch konvertieren müsste!)
    std::vector<Coeff> psi_table_bar(2*n);
    psi_table_bar[0] = monpro(1, r2, mod, n_strike);
    for (std::size_t k = 1; k < 2*n; ++k) {
        psi_table_bar[k] = monpro(psi_table_bar[k-1], psi_bar, mod, n_strike);
    }

    // eigentliche ntt-doppelschleife, exakt wie bei NTT_psi_naive, nur dass
    // die koeffizienten-multiplikation über monpro statt mulmodnaive läuft
    for (std::size_t j = 0; j < n; ++j) {
        Coeff sum_bar = 0;

        for (std::size_t i = 0; i < n; ++i) {
            std::size_t m = addmodnaive(mulmodnaive(mulmodnaive(
                2,i,2*n),j,2*n), i, 2*n);
            sum_bar = addmodnaive(sum_bar, monpro(a_bar[i], psi_table_bar[m], mod, n_strike), mod);
        }

        // am ende zurück aus dem montgomery-bereich konvertieren
        result[j] = monpro(sum_bar, 1, mod, n_strike);
    }

    return result;
}

Poly INTT_psi_montgomery(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {
    Poly result(n, 0);

    // einmalige montgomery-vorbereitung für dieses mod
    const Coeff n_strike = getnstrike(mod);
    const Coeff r2 = getr2(mod, n_strike);

    // psi^-1 und n^-1 per square-and-multiply (kleiner fermat) ganz normal
    // berechnen - passiert nur EINMAL, ein umweg über montgomery würde sich
    // dafür nicht lohnen. danach beide werte einmalig in den
    // montgomery-bereich überführen, damit sie in der schleife per monpro
    // verwendet werden können
    const Coeff psi_inverse = powmodnaive(psi, mod - 2, mod);
    const Coeff n_inverse   = powmodnaive(static_cast<Coeff>(n), mod - 2, mod);
    const Coeff psi_inverse_bar = monpro(psi_inverse, r2, mod, n_strike);
    const Coeff n_inverse_bar   = monpro(n_inverse, r2, mod, n_strike);

    // a in den montgomery-bereich überführen
    Poly a_bar(n);
    for (std::size_t i = 0; i < n; ++i) {
        a_bar[i] = monpro(a[i], r2, mod, n_strike);
    }

    // tabelle psi^(-x) im montgomery-bereich vorbereiten (x = 0..2n-1),
    // gleiches prinzip wie psi_table_bar in NTT_psi_montgomery, nur mit
    // psi_inverse_bar
    Poly psi_exponent_table_bar(2*n);
    psi_exponent_table_bar[0] = monpro(1, r2, mod, n_strike);
    for (std::size_t k = 1; k < 2*n; ++k) {
        psi_exponent_table_bar[k] = monpro(psi_exponent_table_bar[k-1], psi_inverse_bar, mod, n_strike);
    }

    // eigentliche intt-doppelschleife, exakt wie bei INTT_psi_naive, nur
    // dass die koeffizienten-multiplikation über monpro statt mulmodnaive läuft
    for (std::size_t j = 0; j < n; ++j) {
        Coeff sum_bar = 0;

        for (std::size_t i = 0; i < n; ++i) {
            std::size_t m = addmodnaive(mulmodnaive(mulmodnaive(
                2,i,2*n),j,2*n), j, 2*n);
            sum_bar = addmodnaive(sum_bar, monpro(a_bar[i], psi_exponent_table_bar[m], mod, n_strike), mod);
        }

        // noch mit n^-1 multiplizieren, weiterhin im montgomery-bereich, also via monpro
        const Coeff result_bar = monpro(sum_bar, n_inverse_bar, mod, n_strike);

        // ganz am ende aus dem montgomery-bereich zurück konvertieren
        result[j] = monpro(result_bar, 1, mod, n_strike);
    }

    return result;
}