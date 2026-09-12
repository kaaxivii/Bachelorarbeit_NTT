//INTT_psi_butterfly_montgomery_pretwiddle
#include "INTT_psi_butterfly_montgomery_pretwiddle.h"
#include "mod_arith_naive.h"       // (nur fuer Index-/Einmal-Rechnung)
#include "mod_arith_montgomery.h"
#include <vector>

// ntt/intt (nicht in-place, klassisches a_even/a_odd-aufteilen) mit
// montgomery-arithmetik, hier zusätzlich mit vorberechneten twiddle-faktoren
// (pretwiddle-trick) - statt die twiddles bei jedem rekursionsaufruf per
// monpro-kette neu hochzumultiplizieren wird einmal vorher ne tabelle gebaut
// und die rekursion liest nur noch draus. rechenlogik selbst (a_even/a_odd
// aufteilen, rekursiv runter, butterfly kombinieren) ist identisch zur
// normalen (nicht-pretwiddle) montgomery-butterfly-version, nur die herkunft
// der twiddle-werte ändert sich

// baut alle twiddle-faktoren die ntt UND intt hier brauchen, auf einmal im
// voraus. für ne rekursionsstufe mit blockgröße 'size' liegen ab index
// (n - size) genau 'size/2' werte drin, also base_bar^(2^d), base_bar^(2^d*3),
// ... (montgomery-form), d = rekursionstiefe. base_bar ist psi_bar (ntt)
// bzw psi_inv_bar (intt), schon in montgomery-form übergeben
std::vector<Coeff> precompute_twiddles_montgomery(std::size_t n, Coeff mod, Coeff base_bar, Coeff n_strike) {
    std::vector<Coeff> twiddles(n);
    Coeff level_base = base_bar;
    std::size_t size = n;
    // stufe für stufe von groß nach klein, twiddles direkt an die richtige
    // stelle im vektor schreiben
    while (size > 1) {
        const std::size_t half   = size / 2;
        const std::size_t offset = n - size;
        const Coeff omega_bar = monpro(level_base, level_base, mod, n_strike);
        Coeff twiddle_bar = level_base;
        for (std::size_t j = 0; j < half; ++j) {
            twiddles[offset + j] = twiddle_bar;
            twiddle_bar = monpro(twiddle_bar, omega_bar, mod, n_strike);
        }
        level_base = omega_bar; // basis für die nächste (kleinere) stufe
        size = half;
    }
    return twiddles;
}

// rekursive ntt-hilfsfunktion (cooley-tukey), arbeitet komplett in bar-form
// (montgomery), eigt static aber wer weiß obs nicht doch mal von aussen
// gebraucht wird. teilt a_bar in gerade/ungerade indizes auf, ruft sich
// selbst auf beiden hälften auf, kombiniert dann per butterfly mit dem
// passenden twiddle aus der vorberechneten tabelle
Poly NTT_psi_Butterfly_Montgomery_bar(std::size_t n, std::size_t full_n, Coeff mod, const Poly& a_bar, const std::vector<Coeff>& twiddles, Coeff n_strike) {

    // rekursionsende bei einem element
    if (n == 1) {
        return a_bar;
    }

    const std::size_t half = n / 2;

    // in gerade und ungerade indizes aufteilen
    Poly a_even_bar(half), a_odd_bar(half);
    for (std::size_t i = 0; i < half; ++i) {
        a_even_bar[i] = a_bar[2 * i];
        a_odd_bar[i]  = a_bar[2 * i + 1];
    }

    // beide hälften rekursiv transformieren
    const Poly v_strich_bar      = NTT_psi_Butterfly_Montgomery_bar(half, full_n, mod, a_even_bar, twiddles, n_strike);
    const Poly v_zwei_strich_bar = NTT_psi_Butterfly_Montgomery_bar(half, full_n, mod, a_odd_bar,  twiddles, n_strike);

    Poly result_bar(n);
    const std::size_t table_offset = full_n - n; // twiddle-werte für diese stufe stehen hier schon bereit

    // butterfly-kombination, twiddle kommt fertig aus der tabelle
    for (std::size_t j = 0; j < half; ++j) {
        const Coeff t_bar = monpro(twiddles[table_offset + j], v_zwei_strich_bar[j], mod, n_strike);

        result_bar[j]        = addmodnaive(v_strich_bar[j], t_bar, mod);
        result_bar[j + half] = submodnaive(v_strich_bar[j], t_bar, mod);
    }

    return result_bar;
}

// öffentliche ntt-funktion: eingabe in montgomery-bereich bringen,
// twiddle-tabelle einmal vorab bauen, rekursion drauf loslassen, ergebnis
// wieder zurückkonvertieren
Poly NTT_psi_butterfly_montgomery_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {

    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    // in montgomery-bereich überführen
    Poly a_bar(n);
    for (std::size_t i = 0; i < n; ++i) {
        a_bar[i] = monpro(a[i], r2, mod, n_strike);
    }
    const Coeff psi_bar = monpro(psi, r2, mod, n_strike);

    // twiddle-faktoren EINMAL vor der rekursion berechnen
    const std::vector<Coeff> twiddles = precompute_twiddles_montgomery(n, mod, psi_bar, n_strike);

    const Poly result_bar = NTT_psi_Butterfly_Montgomery_bar(n, n, mod, a_bar, twiddles, n_strike);

    // aus dem montgomery-bereich zurück
    Poly result(n);
    for (std::size_t j = 0; j < n; ++j) {
        result[j] = monpro(result_bar[j], 1, mod, n_strike);
    }

    return result;
}

// rekursive intt-hilfsfunktion (gentleman-sande), unskaliert (die 1/n
// skalierung passiert erst im öffentlichen wrapper danach, hier gehts nur
// ums rückwärts-transformieren). erst butterfly mit dem twiddle aus der
// tabelle, dann rekursiv in beide hälften runter, am ende gerade/ungerade
// wieder ineinander verschränken
Poly INTT_psi_Butterfly_Montgomery_unscaled(std::size_t n, std::size_t full_n, Coeff mod, const Poly& v_hat_bar, const std::vector<Coeff>& twiddles, Coeff n_strike) {

    // rekursionsende
    if (n == 1) {
        return v_hat_bar;
    }

    const std::size_t half = n / 2;
    const std::size_t table_offset = full_n - n;

    Poly v_strich_bar(half), v_zwei_strich_bar(half);

    // butterfly rückwärts: summe und (skalierte) differenz bilden
    for (std::size_t i = 0; i < half; ++i) {
        v_strich_bar[i]      = addmodnaive(v_hat_bar[i], v_hat_bar[i + half], mod);
        const Coeff diff_bar = submodnaive(v_hat_bar[i], v_hat_bar[i + half], mod);
        v_zwei_strich_bar[i] = monpro(diff_bar, twiddles[table_offset + i], mod, n_strike);
    }

    // beide hälften rekursiv weiter runterbrechen
    const Poly teil_gerade_bar   = INTT_psi_Butterfly_Montgomery_unscaled(half, full_n, mod, v_strich_bar,      twiddles, n_strike);
    const Poly teil_ungerade_bar = INTT_psi_Butterfly_Montgomery_unscaled(half, full_n, mod, v_zwei_strich_bar, twiddles, n_strike);

    // gerade/ungerade wieder ineinander verschränken (umkehrung vom
    // a_even/a_odd aufteilen bei der ntt)
    Poly result(n);
    for (std::size_t j = 0; j < half; ++j) {
        result[2 * j]     = teil_gerade_bar[j];
        result[2 * j + 1] = teil_ungerade_bar[j];
    }

    return result;
}

// öffentliche intt-funktion: eingabe in montgomery-bereich bringen,
// psi_inverse/n_inverse per kleinem fermat berechnen, twiddle-tabelle vorab
// bauen, unskaliert transformieren, dann mit n^-1 skalieren und
// zurückkonvertieren
Poly INTT_psi_butterfly_montgomery_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {

    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    // in montgomery-bereich überführen
    Poly a_bar(n);
    for (std::size_t i = 0; i < n; ++i) {
        a_bar[i] = monpro(a[i], r2, mod, n_strike);
    }

    // psi_inverse und n_inverse ganz naiv über kleinen fermat, nur einmal
    const Coeff psi_inverse = powmodnaive(psi, mod - 2, mod);
    const Coeff n_inverse   = powmodnaive(static_cast<Coeff>(n), mod - 2, mod);
    const Coeff psi_inverse_bar = monpro(psi_inverse, r2, mod, n_strike);
    const Coeff n_inverse_bar   = monpro(n_inverse,   r2, mod, n_strike);

    // twiddle-faktoren EINMAL vor der rekursion berechnen
    const std::vector<Coeff> twiddles = precompute_twiddles_montgomery(n, mod, psi_inverse_bar, n_strike);

    const Poly unskaliert_bar = INTT_psi_Butterfly_Montgomery_unscaled(n, n, mod, a_bar, twiddles, n_strike);

    // mit n^-1 skalieren und aus dem montgomery-bereich zurückholen
    Poly result(n);
    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(unskaliert_bar[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }

    return result;
}