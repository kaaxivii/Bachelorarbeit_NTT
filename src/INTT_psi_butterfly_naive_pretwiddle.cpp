//INTT_psi_butterfly_naive_pretwiddle
#include "INTT_psi_butterfly_naive_pretwiddle.h"
#include "poly_types.h"
#include "mod_arith_naive.h"
#include <vector>

// wie INTT_psi_butterfly_naive (cooley-tukey/gentleman-sande, nicht
// in-place, ganz ohne montgomery), aber mit vorab berechneten
// twiddle-faktoren statt sie bei jedem rekursionsaufruf neu hochzumultiplizieren -
// einmal vorher ne tabelle bauen, rekursion liest nur noch draus. für mehr
// hintergrund siehe INTT_psi_butterfly_naive (rechenlogik identisch) und
// INTT_psi_butterfly_montgomery_inplace (gleiche pretwiddle-idee)

// baut alle twiddle-faktoren für ALLE rekursionsstufen auf einmal im voraus.
// für ne stufe mit blockgröße 'size' liegen ab index (n - size) genau
// 'size/2' werte, also base^(2^d), base^(2^d*3), ... , d = rekursionstiefe
std::vector<Coeff> precompute_twiddles_naive(std::size_t n, Coeff mod, Coeff base) {
    std::vector<Coeff> twiddles(n);

    Coeff level_base = base; // base^(2^d), start bei d=0
    std::size_t size = n;

    // stufe für stufe von groß nach klein, twiddles direkt an die richtige
    // stelle im vektor schreiben
    while (size > 1) {
        const std::size_t half   = size / 2;
        const std::size_t offset = n - size;
        const Coeff omega = mulmodnaive(level_base, level_base, mod);

        Coeff twiddle = level_base; // level_base^(2*0+1)
        for (std::size_t j = 0; j < half; ++j) {
            twiddles[offset + j] = twiddle;
            twiddle = mulmodnaive(twiddle, omega, mod);
        }

        level_base = omega; // basis für die nächste (kleinere) stufe
        size = half;
    }

    return twiddles;
}

// rekursive ntt-hilfsfunktion (cooley-tukey). 'n' ist die aktuelle
// blockgröße dieser rekursionsstufe, 'full_n' die ursprüngliche
// gesamtgröße - wird nur gebraucht um in die vorab berechnete
// twiddle-tabelle zu indizieren (index: full_n - n)
Poly NTT_psi_Butterfly_rec(std::size_t n, std::size_t full_n, Coeff mod, const Poly& a, const std::vector<Coeff>& twiddles) {

    // rekursionsende: ein einzelnes element ist schon seine eigene ntt (die
    // summe hat dann nur noch den term a_0 * psi^0 = a_0)
    if (n == 1) {
        return a;
    }

    const std::size_t half = n / 2;

    // eingabe nach parität des index aufteilen (jeweils länge n/2)
    Poly a_even(half), a_odd(half);
    for (std::size_t i = 0; i < half; ++i) {
        a_even[i] = a[2 * i];
        a_odd[i]  = a[2 * i + 1];
    }

    // rekursive aufrufe auf halber länge
    const Poly v_strich      = NTT_psi_Butterfly_rec(half, full_n, mod, a_even, twiddles);
    const Poly v_zwei_strich = NTT_psi_Butterfly_rec(half, full_n, mod, a_odd,  twiddles);

    // butterfly: die beiden teilergebnisse zusammenfügen
    Poly result(n);
    const std::size_t table_offset = full_n - n; // twiddle-werte für diese stufe stehen hier schon bereit

    for (std::size_t j = 0; j < half; ++j) {
        const Coeff t = mulmodnaive(twiddles[table_offset + j], v_zwei_strich[j], mod);

        result[j]        = addmodnaive(v_strich[j], t, mod);
        result[j + half] = submodnaive(v_strich[j], t, mod);
    }

    return result;
}

// öffentliche ntt-funktion. voraussetzungen identisch zu NTT_psi_naive,
// zusätzlich muss n=2^k sein sonst kann man nicht sauber halbieren
Poly NTT_psi_Butterfly_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {

    // twiddle-faktoren EINMAL vor der rekursion berechnen
    const std::vector<Coeff> twiddles = precompute_twiddles_naive(n, mod, psi);

    return NTT_psi_Butterfly_rec(n, n, mod, a, twiddles);
}

// interne hilfsfunktion für die intt (gentleman-sande), berechnet die
// rekursion OHNE die abschließende multiplikation mit n^-1 (laut definition
// passiert die division durch n erst ganz am ende). eigt static, aber wer
// weiß obs nicht doch mal von aussen gebraucht wird
Poly INTT_psi_Butterfly_unscaled(std::size_t n, std::size_t full_n, Coeff mod, const Poly& v_hat, const std::vector<Coeff>& twiddles) {

    // rekursionsende
    if (n == 1) {
        return v_hat;
    }

    const std::size_t half = n / 2;
    const std::size_t table_offset = full_n - n;

    Poly v_strich(half), v_zwei_strich(half);

    // summe und (mit twiddle skalierte) differenz bilden
    for (std::size_t i = 0; i < half; ++i) {

        v_strich[i]      = addmodnaive(v_hat[i], v_hat[i + half], mod);
        const Coeff diff = submodnaive(v_hat[i], v_hat[i + half], mod);
        v_zwei_strich[i] = mulmodnaive(diff, twiddles[table_offset + i], mod);
    }

    // v_2j ist intt^(psi^2) von v_strich, v_2j+1 ist intt^(psi^2) von v_zwei_strich
    const Poly teil_gerade   = INTT_psi_Butterfly_unscaled(half, full_n, mod, v_strich,      twiddles);
    const Poly teil_ungerade = INTT_psi_Butterfly_unscaled(half, full_n, mod, v_zwei_strich, twiddles);

    // ergebnis zusammensetzen (umkehrung vom a_even/a_odd aufteilen bei der ntt)
    Poly result(n);
    for (std::size_t j = 0; j < half; ++j) {
        result[2 * j]     = teil_gerade[j];
        result[2 * j + 1] = teil_ungerade[j];
    }

    return result;
}

// öffentliche funktion: ruft die rekursion auf und multipliziert danach
// einmal mit n^-1 (mod mod), siehe INTT_psi_naive. psi_inv wird hier
// einmalig berechnet (mit kleinem fermat) und daraus gleich die komplette
// twiddle-tabelle vorab erzeugt
Poly INTT_psi_Butterfly_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {

    const Coeff psi_inv = powmodnaive(psi, mod - 2, mod); // einziger fermat-aufruf für psi_inv

    // twiddle-faktoren EINMAL vor der rekursion berechnen
    const std::vector<Coeff> twiddles = precompute_twiddles_naive(n, mod, psi_inv);

    const Poly unskaliert = INTT_psi_Butterfly_unscaled(n, n, mod, a, twiddles);
    const Coeff n_inverse = powmodnaive(n, mod - 2, mod);

    // erst hier, ganz am schluss, mit n^-1 skalieren
    Poly result(n);
    for (std::size_t j = 0; j < n; ++j) {
        result[j] = mulmodnaive(unskaliert[j], n_inverse, mod);
    }

    return result;
}