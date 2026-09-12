//INTT_psi_butterfly_montgomery_inplace_pretwiddle
#include "INTT_psi_butterfly_montgomery_inplace_pretwiddle.h"
#include "mod_arith_naive.h"       // (nur fuer Index-/Einmal-Rechnung)
#include "mod_arith_montgomery.h"
#include "poly_types.h"
#include <vector>

// in-place ntt/intt (cooley-tukey/gentleman-sande) mit montgomery-arithmetik,
// hier zusätzlich mit vorberechneten twiddle-faktoren (pretwiddle-trick) -
// statt sie bei jedem rekursionsaufruf per monpro-kette neu hochzumultiplizieren
// wird einmal vorher ne ganze tabelle gebaut und die rekursion liest da nur
// noch draus. rest is wie bei der nicht-pretwiddle in-place-version: einmal
// bit-reversed sortieren, rekursion drüberlaufen lassen, bei intt am ende
// wieder zurücksortieren

// baut alle twiddle-faktoren die die rekursion (egal ob ntt oder intt)
// braucht, auf einmal im voraus. ergebnis: vektor der länge n. für ne
// rekursionsstufe mit blockgröße 'size' liegen ab index (n - size) genau
// 'size/2' werte, nämlich base_bar^(2^d), base_bar^(2^d*3), base_bar^(2^d*5),
// ... (montgomery-form), wobei d die rekursionstiefe ist (size = n / 2^d).
// 'base_bar' ist psi_bar (ntt) bzw psi_inv_bar (intt), schon in montgomery-form
std::vector<Coeff> precompute_twiddles_montgomery_inplace(std::size_t n, Coeff mod, Coeff base_bar, Coeff n_strike) {
    std::vector<Coeff> twiddles(n);

    Coeff level_base = base_bar; // base_bar^(2^d), start bei d=0
    std::size_t size = n;

    // stufe für stufe von groß nach klein durchgehen und die twiddles
    // für jede stufe direkt an die richtige stelle im vektor schreiben
    while (size > 1) {
        const std::size_t half   = size / 2;
        const std::size_t offset = n - size;
        const Coeff omega_bar = monpro(level_base, level_base, mod, n_strike);

        Coeff twiddle_bar = level_base; // level_base^(2*0+1)
        for (std::size_t j = 0; j < half; ++j) {
            twiddles[offset + j] = twiddle_bar;
            twiddle_bar = monpro(twiddle_bar, omega_bar, mod, n_strike);
        }

        level_base = omega_bar; // basis für die nächste (kleinere) stufe
        size = half;
    }

    return twiddles;
}

// sortiert das array so um, dass an index i der wert steht der vorher an
// index "i mit umgekehrter bitfolge" (bit-reversed) stand. brauch ich weil
// die in-place-rekursion nur funktioniert wenn die eingabe (ntt) bzw
// ausgabe (intt) vorher/nachher in genau dieser reihenfolge vorliegt
static void bitreverse_permute(Poly& arr, std::size_t n) {
    std::size_t log2n = 0;
    while ((std::size_t{1} << log2n) < n) {
        ++log2n;
    }

    for (std::size_t i = 0; i < n; ++i) {
        std::size_t j = 0;
        std::size_t x = i;
        for (std::size_t b = 0; b < log2n; ++b) {
            j = (j << 1) | (x & 1);
            x >>= 1;
        }

        // nur bei i<j tauschen, sonst wird zweimal getauscht und alles
        // wieder rückgängig gemacht
        if (i < j) {
            const Coeff temp = arr[i];
            arr[i] = arr[j];
            arr[j] = temp;
        }
    }
}

// ntt^psi, cooley-tukey butterfly, in-place, montgomery, mit den vorab
// berechneten twiddle-faktoren (arr/twiddles als referenz statt zeiger)
void NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(Poly& arr, std::size_t offset, std::size_t size, std::size_t n, Coeff mod, const std::vector<Coeff>& twiddles, Coeff n_strike) {
    // rekursionsende
    if (size == 1) {
        return;
    }

    const std::size_t half = size / 2;

    // erst beide hälften rekursiv
    NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(arr, offset,        half, n, mod, twiddles, n_strike);
    NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(arr, offset + half, half, n, mod, twiddles, n_strike);

    const std::size_t table_offset = n - size; // twiddle-werte für diese stufe stehen hier schon bereit

    // dann butterfly, twiddle kommt jetzt fertig aus der tabelle statt live
    // ausgerechnet zu werden
    for (std::size_t j = 0; j < half; ++j) {
        const Coeff u = arr[offset + j];
        const Coeff t = monpro(twiddles[table_offset + j], arr[offset + j + half], mod, n_strike);

        arr[offset + j]        = addmodnaive(u, t, mod);
        arr[offset + j + half] = submodnaive(u, t, mod);
    }
}

// öffentliche funktion: kopie von a anlegen, in montgomery-bereich bringen,
// einmal bit-reversed sortieren, twiddle-tabelle bauen, dann die in-place
// rekursion drüberlaufen lassen
Poly NTT_psi_Butterfly_Montgomery_inplace_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {
    Poly result = a;

    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    // in montgomery-bereich überführen
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }
    const Coeff psi_bar = monpro(psi, r2, mod, n_strike);

    bitreverse_permute(result, n);

    // twiddle-faktoren EINMAL vor der rekursion berechnen
    const std::vector<Coeff> twiddles = precompute_twiddles_montgomery_inplace(n, mod, psi_bar, n_strike);

    NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(result, 0, n, n, mod, twiddles, n_strike);

    // aus dem montgomery-bereich zurück
    for (std::size_t j = 0; j < n; ++j) {
        result[j] = monpro(result[j], 1, mod, n_strike);
    }

    return result;
}

// intt^psi, gentleman-sande butterfly, in-place, montgomery, ebenfalls mit
// vorab berechneten twiddle-faktoren (arr/twiddles als referenz statt zeiger)
void INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(Poly& arr, std::size_t offset, std::size_t size, std::size_t n, Coeff mod, const std::vector<Coeff>& twiddles, Coeff n_strike) {
    // rekursionsende
    if (size == 1) {
        return;
    }

    const std::size_t half         = size / 2;
    const std::size_t table_offset = n - size;

    // erst butterfly (twiddle wieder fertig aus der tabelle)
    for (std::size_t i = 0; i < half; ++i) {
        const Coeff u = arr[offset + i];
        const Coeff t = arr[offset + i + half];

        arr[offset + i]        = addmodnaive(u, t, mod);
        arr[offset + i + half] = monpro(submodnaive(u, t, mod), twiddles[table_offset + i], mod, n_strike);
    }

    // dann beide hälften rekursiv
    INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(arr, offset,        half, n, mod, twiddles, n_strike);
    INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(arr, offset + half, half, n, mod, twiddles, n_strike);
}

// öffentliche funktion: kopie von a anlegen, in montgomery-bereich bringen,
// twiddle-tabelle bauen, rekursion drüberlaufen lassen (ergebnis liegt dann
// bit-reversed vor), zurücksortieren, mit n^-1 skalieren und zurückkonvertieren
Poly INTT_psi_Butterfly_Montgomery_inplace_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {
    Poly result = a;

    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    // in montgomery-bereich überführen
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }

    // psi_inverse und n_inverse über montgomery-exponentiation (ohne
    // division), siehe begründung in der nicht-pretwiddle in-place-variante
    const Coeff psi_inverse     = powmod_montgomery(psi, mod - 2, mod);
    const Coeff n_inverse       = powmod_montgomery(static_cast<Coeff>(n), mod - 2, mod);
    const Coeff psi_inverse_bar = monpro(psi_inverse, r2, mod, n_strike);
    const Coeff n_inverse_bar   = monpro(n_inverse,   r2, mod, n_strike);

    // twiddle-faktoren EINMAL vor der rekursion berechnen
    const std::vector<Coeff> twiddles = precompute_twiddles_montgomery_inplace(n, mod, psi_inverse_bar, n_strike);

    INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(result, 0, n, n, mod, twiddles, n_strike);

    bitreverse_permute(result, n);

    // mit n^-1 skalieren und aus dem montgomery-bereich zurückholen
    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(result[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }

    return result;
}