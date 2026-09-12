//INTT_psi_butterfly_naive
#include "INTT_psi_butterfly_naive.h"
#include "poly_types.h"
#include "mod_arith_naive.h"

// ntt/intt über cooley-tukey/gentleman-sande butterfly, O(n log n) statt
// O(n^2) wie bei der ganz naiven variante - dafür muss n ne zweierpotenz
// sein (n=2^k), sonst kann man nicht sauber halbieren. läuft komplett ohne
// montgomery, ganz normal mit mulmodnaive/addmodnaive/submodnaive. nicht
// in-place: es wird bei jeder rekursionsstufe in a_even/a_odd aufgeteilt
// (bzw bei intt am ende wieder verschränkt) statt alles im selben array zu
// machen - einfacher zu verstehen, kostet aber mehr speicher als die
// in-place-varianten

// voraussetzungen identisch zu NTT_psi_naive, zusätzlich muss n=2^k sein
Poly NTT_psi_Butterfly(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {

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

    // omega = psi^2 ist das psi der nächsttieferen rekursionsstufe
    const Coeff omega = mulmodnaive(psi, psi, mod);

    // rekursive aufrufe auf halber länge
    const Poly v_strich      = NTT_psi_Butterfly(half, mod, a_even, omega);
    const Poly v_zwei_strich = NTT_psi_Butterfly(half, mod, a_odd,  omega);

    // butterfly: die beiden teilergebnisse zusammenfügen
    Poly result(n);

    // twiddle beginnt bei psi^(2*0+1) = psi^1 und wird pro durchlauf mit
    // omega = psi^2 multipliziert, sodass twiddle in schritt j genau
    // psi^(2j+1) ist - spart ne erneute potenzierung pro j
    Coeff twiddle = psi;

    for (std::size_t j = 0; j < half; ++j) {
        const Coeff t = mulmodnaive(twiddle, v_zwei_strich[j], mod);

        result[j]        = addmodnaive(v_strich[j], t, mod);
        result[j + half] = submodnaive(v_strich[j], t, mod);

        // bezogen auf diese rekursionsstufe: twiddle = psi^(2j+1) (psi ist
        // hier vlt schon psi^2, psi^4, ...). bezogen auf ALLE stufen, mit
        // dem ursprünglichen psi: twiddle = psi^(2^d * (2j+1)), d = aktuelle
        // rekursionstiefe
        twiddle = mulmodnaive(twiddle, omega, mod);
    }

    return result;
}

// interne hilfsfunktion für die intt (gentleman-sande), berechnet die
// rekursion OHNE die abschließende multiplikation mit n^-1 (laut definition
// passiert die division durch n erst ganz am ende, nicht pro rekursionsstufe).
// eigt static, aber wer weiß obs nicht doch mal von aussen gebraucht wird.
// bekommt direkt psi_inv übergeben (statt psi) und berechnet die nächste
// stufe einfach durch quadrieren (psi_inv_sq = psi_inv*psi_inv), STATT bei
// jedem der O(n) rekursionsknoten nochmal per kleinem fermat (powmodnaive,
// O(log mod) multiplikationen) neu zu invertieren
Poly INTT_psi_Butterfly_unscaled(std::size_t n, Coeff mod, const Poly& v_hat, Coeff psi_inv) {

    // rekursionsende
    if (n == 1) {
        return v_hat;
    }

    const std::size_t half = n / 2;

    // psi_inv^2 = (psi^2)^-1, ganz normale multiplikation, keine erneute
    // fermat-inversion nötig! wird gebraucht um psi^(-2i-1) pro schritt
    // günstig weiterzuzählen
    const Coeff psi_inv_sq = mulmodnaive(psi_inv, psi_inv, mod);

    Poly v_strich(half), v_zwei_strich(half);
    Coeff twiddle = psi_inv; // psi^(-2*i-1) = psi^-1 für i=0

    for (std::size_t i = 0; i < half; ++i) {

        v_strich[i]      = addmodnaive(v_hat[i], v_hat[i + half], mod);
        const Coeff diff = submodnaive(v_hat[i], v_hat[i + half], mod);
        v_zwei_strich[i] = mulmodnaive(diff, twiddle, mod);

        twiddle = mulmodnaive(twiddle, psi_inv_sq, mod); // psi_inv_sq = psi^-2 -> psi^-(2(i+1))
    }

    // v_2j ist intt^(psi^2) von v_strich, v_2j+1 ist intt^(psi^2) von
    // v_zwei_strich - psi_inv_sq ist schon genau die passende inverse für
    // diese nächste stufe
    const Poly teil_gerade   = INTT_psi_Butterfly_unscaled(half, mod, v_strich,      psi_inv_sq);
    const Poly teil_ungerade = INTT_psi_Butterfly_unscaled(half, mod, v_zwei_strich, psi_inv_sq);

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
// einmalig berechnet (mit kleinem fermat) und an
// INTT_psi_Butterfly_unscaled weitergereicht
Poly INTT_psi_Butterfly(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {

    const Coeff psi_inv = powmodnaive(psi, mod - 2, mod); // einziger fermat-aufruf für psi_inv
    const Poly unskaliert = INTT_psi_Butterfly_unscaled(n, mod, a, psi_inv);
    const Coeff n_inverse = powmodnaive(n, mod - 2, mod);

    // erst hier, ganz am schluss, mit n^-1 skalieren
    Poly result(n);
    for (std::size_t j = 0; j < n; ++j) {
        result[j] = mulmodnaive(unskaliert[j], n_inverse, mod);
    }

    return result;
}