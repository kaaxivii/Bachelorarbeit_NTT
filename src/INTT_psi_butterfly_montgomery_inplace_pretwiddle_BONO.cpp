//INTT_psi_butterfly_montgomery_inplace_pretwiddle_BONO
#include "INTT_psi_butterfly_montgomery_inplace_pretwiddle_BONO.h"
#include "mod_arith_naive.h"       // (nur fuer Index-/Einmal-Rechnung)
#include "mod_arith_montgomery.h"
#include "poly_types.h"
#include <vector>

// BONO-variante: kommt ohne explizite permutation aus, stattdessen bekommt
// jeder einzelne rekursions-block (nicht nur jede stufe) seinen eigenen
// individuellen twiddle-wert per bitreversal zugewiesen
// NTT_BONO kombiniert erst den block und rekursiert dann in die hälften,
// INTT_BONO macht's genau andersrum (erst rekursion, dann kombinieren)
//
// NTT_BONO: normale reihenfolge rein -> bit-reversed raus
// INTT_BONO: bit-reversed rein -> normale reihenfolge raus

// bit-reversal einer einzelnen zahl x, dargestellt mit 'bits' bits
// reine hilfsfunktion ohne seiteneffekt aufs array (anders als sowas wie bitreverse_permute)
std::size_t bitreverse_index(std::size_t x, std::size_t bits) {
    std::size_t result = 0;
    for (std::size_t b = 0; b < bits; ++b) {
        result = (result << 1) | (x & 1);
        x >>= 1;
    }
    return result;
}
//berechnet log_2(n), falls n 2er-potenz ist
std::size_t ilog2(std::size_t n) {
    std::size_t log2n = 0;
    while ((std::size_t{1} << log2n) < n) {
        ++log2n;
    }
    return log2n;
}

// berechnet die individuelle twiddle-tabelle für den BONO-trick
//
// jeder knoten im rekursionsbaum wird durchnummeriert mit
//   k = 2^tiefe + blocknummer_in_dieser_tiefe   (k läuft von 1 bis n-1)
// der zugehörige twiddle-wert ist base_bar^(bitreverse(k)) (bitreverse über log2(n) bits)
//
// 'base_bar' ist psi_bar (für NTT_BONO) bzw. psi_inv_bar (für
// INTT_BONO), jeweils schon in montgomery-form
//
// twiddles[0] wird nie gelesen (kein knoten hat k=0) und bleibt ungenutzt
std::vector<Coeff> precompute_twiddles_bono(std::size_t n, Coeff mod, Coeff base_bar, Coeff n_strike) {
    const std::size_t log2n = ilog2(n);

    // "1" in montgomery-form (also R mod q) erzeugen:
    // monpro(r2, 1, ...) = r2 * 1 * R^-1 = R^2 * R^-1 = R (mod q)
    const Coeff r2      = getr2(mod, n_strike);
    const Coeff one_bar = monpro(r2, 1, mod, n_strike);

    // erst alle potenzen base_bar^0 .. base_bar^(n-1) der reihe nach
    // ausrechnen (n-1 monpro-multiplikationen)
    std::vector<Coeff> powers(n);
    powers[0] = one_bar;
    for (std::size_t e = 1; e < n; ++e) {
        powers[e] = monpro(powers[e - 1], base_bar, mod, n_strike);
    }

    // danach jedem knoten k seinen wert per bit-reversal zuweisen
    std::vector<Coeff> twiddles(n);
    for (std::size_t k = 1; k < n; ++k) {
        twiddles[k] = powers[bitreverse_index(k, log2n)];
    }
    //twiddles[k] = psi_(inv)_bar^(bitreverse(k))
    return twiddles;
}

// NTT_BONO-rekursion: erst den aktuellen block kombinieren (mit dem
// individuellen twiddle für genau diesen block), danach in die beiden
// hälften rekursieren. kombinier-formel identisch zur normalen inplace-pretwiddle-rekursion
void NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(Poly& arr, std::size_t offset, std::size_t size, std::size_t n, Coeff mod, const std::vector<Coeff>& twiddles, Coeff n_strike) {
    if (size == 1) {
        return;
    }

    const std::size_t half = size / 2;

    // knotennummer k dieses blocks: k = (n + offset) / size
    // size ist blockgröße auf rekursionstiefe d; b ist blocknummer
    // wenn ein block die blocknummer b hat, ist sein offset = b * size (die blöcke liegen ja direkt hintereinander im array)
    // dann k = (n + offset) / size = (2^d * size + b * size) / size = 2^d + b
    // (offset ist immer ein vielfaches von size, daher exakt teilbar)
    const std::size_t k  = (n + offset) / size;
    const Coeff twiddle_bar = twiddles[k];

    for (std::size_t j = 0; j < half; ++j) {
        const Coeff u = arr[offset + j];
        const Coeff t = monpro(twiddle_bar, arr[offset + j + half], mod, n_strike);

        arr[offset + j]        = addmodnaive(u, t, mod);
        arr[offset + j + half] = submodnaive(u, t, mod);
    }

    NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(arr, offset,        half, n, mod, twiddles, n_strike);
    NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(arr, offset + half, half, n, mod, twiddles, n_strike);
}

// wrapper: eingabe 'a' in normaler reihenfolge, ausgabe bit-reversed
// braucht keine extra bitreverse_permute, weil die BONO-twiddles das mit übernehmen
Poly NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {
    Poly result = a;

    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }
    const Coeff psi_bar = monpro(psi, r2, mod, n_strike);

    const std::vector<Coeff> twiddles = precompute_twiddles_bono(n, mod, psi_bar, n_strike);

    NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(result, 0, n, n, mod, twiddles, n_strike);

    for (std::size_t j = 0; j < n; ++j) {
        result[j] = monpro(result[j], 1, mod, n_strike);
    }

    return result; // achtung: ergebnis liegt in bit-reversed order vor!
}

// INTT_BONO-rekursion: erst in die beiden hälften rekursieren, danach den
// aktuellen block kombinieren (mit individuellem twiddle). kombinier-formel
// identisch zur normalen inplace-pretwiddle-rekursion für INTT
void INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(Poly& arr, std::size_t offset, std::size_t size, std::size_t n, Coeff mod, const std::vector<Coeff>& twiddles, Coeff n_strike) {
    if (size == 1) {
        return;
    }

    const std::size_t half = size / 2;

    INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(arr, offset,        half, n, mod, twiddles, n_strike);
    INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(arr, offset + half, half, n, mod, twiddles, n_strike);

    const std::size_t k  = (n + offset) / size;
    const Coeff twiddle_bar = twiddles[k];

    for (std::size_t i = 0; i < half; ++i) {
        const Coeff u = arr[offset + i];
        const Coeff t = arr[offset + i + half];

        arr[offset + i]        = addmodnaive(u, t, mod);
        arr[offset + i + half] = monpro(submodnaive(u, t, mod), twiddle_bar, mod, n_strike);
    }
}

// wrapper: eingabe 'a' muss bereits bit-reversed sein (z.b. das punktweise
// produkt zweier NTT_BONO-ergebnisse), ausgabe in normaler reihenfolge
// braucht auch hier keine extra bitreverse_permute
Poly INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {
    Poly result = a;

    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }

    const Coeff psi_inverse     = powmodnaive(psi, mod - 2, mod);
    const Coeff n_inverse       = powmodnaive(static_cast<Coeff>(n), mod - 2, mod);
    const Coeff psi_inverse_bar = monpro(psi_inverse, r2, mod, n_strike);
    const Coeff n_inverse_bar   = monpro(n_inverse,   r2, mod, n_strike);

    const std::vector<Coeff> twiddles = precompute_twiddles_bono(n, mod, psi_inverse_bar, n_strike);

    INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec_BONO(result, 0, n, n, mod, twiddles, n_strike);

    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(result[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }

    return result; // in normaler reihenfolge!
}