//INTT_psi_butterfly_montgomery
#include "INTT_psi_butterfly_montgomery.h"
#include "mod_arith_naive.h"       // (nur fuer Index-/Einmal-Rechnung)
#include "mod_arith_montgomery.h"

// CT-Butterfly NTT^psi und GS-Butterfly INTT^psi, beide komplett im Montgomery-Bereich
// (alle Multiplikationen laufen über monpro statt mulmodnaive, nur Addition/Subtraktion
// bleiben normal weil linear). a und psi werden jeweils einmal am anfang in den
// Montgomery-Bereich konvertiert, die ganze rekursion läuft dann drin, und erst am
// ende wird einmal zurückkonvertiert (INTT zusätzlich noch mit n^-1 skaliert) -
// spart sich damit die vielen einzel-konvertierungen die man sonst pro multiplikation bräuchte

// rekursive helferfunktion für CT-Butterfly NTT, analog zu NTT_psi_Butterfly aber
// eben komplett im Montgomery-bereich: a_bar und psi_bar liegen schon in Montgomery-form vor
Poly NTT_psi_Butterfly_Montgomery_bar(std::size_t n, Coeff mod, const Poly& a_bar, Coeff psi_bar, Coeff n_strike) {

    // rekursionsende: ein einzelnes element ist bereits seine eigene NTT
    if (n == 1) {
        return a_bar;
    }

    const std::size_t half = n / 2;

    // eingabe (im montgomery-bereich) nach parität des index aufteilen
    Poly a_even_bar(half), a_odd_bar(half);
    for (std::size_t i = 0; i < half; ++i) {
        a_even_bar[i] = a_bar[2 * i];
        a_odd_bar[i]  = a_bar[2 * i + 1];
    }

    // omega_bar = (psi^2)_bar -- direkt per monpro, ohne umweg über kleinen fermat
    const Coeff omega_bar = monpro(psi_bar, psi_bar, mod, n_strike);

    const Poly v_strich_bar      = NTT_psi_Butterfly_Montgomery_bar(half, mod, a_even_bar, omega_bar, n_strike);
    const Poly v_zwei_strich_bar = NTT_psi_Butterfly_Montgomery_bar(half, mod, a_odd_bar,  omega_bar, n_strike);

    // butterfly: die beiden teilergebnisse zusammenfügen (weiterhin im montgomery-bereich)
    Poly result_bar(n);
    Coeff twiddle_bar = psi_bar; // psi^(2*0+1) = psi^1, in montgomery-form

    for (std::size_t j = 0; j < half; ++j) {
        const Coeff t_bar = monpro(twiddle_bar, v_zwei_strich_bar[j], mod, n_strike);

        result_bar[j]        = addmodnaive(v_strich_bar[j], t_bar, mod);
        result_bar[j + half] = submodnaive(v_strich_bar[j], t_bar, mod);

        // bezogen auf diese rekursionsstufe: twiddle_bar = psi^(2j+1) (psi ist vlt. schon psi^2, oder psi^4,...)
        // bezogen auf alle rekursionsstufen, psi ist ursprüngliches psi: twiddle_bar = psi^(2^d * (2j+1)),
        // mit d als aktuelle rekursionstiefe
        twiddle_bar = monpro(twiddle_bar, omega_bar, mod, n_strike);
    }

    return result_bar;
}

// öffentliche funktion: konvertiert a und psi einmalig in den montgomery-bereich,
// ruft die rekursive CT-butterfly-NTT auf und konvertiert das ergebnis am ende
// ein einziges mal zurück
Poly NTT_psi_Butterfly_Montgomery(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {

    // einmalige montgomery-vorbereitung für dieses mod
    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    // a und psi in den montgomery-bereich überführen
    Poly a_bar(n);
    for (std::size_t i = 0; i < n; ++i) {
        a_bar[i] = monpro(a[i], r2, mod, n_strike);
    }
    const Coeff psi_bar = monpro(psi, r2, mod, n_strike);

    // rekursive CT-butterfly-NTT, komplett im montgomery-bereich:
    const Poly result_bar = NTT_psi_Butterfly_Montgomery_bar(n, mod, a_bar, psi_bar, n_strike);

    // ein einziges mal aus dem montgomery-bereich zurück konvertieren:
    Poly result(n);
    for (std::size_t j = 0; j < n; ++j) {
        result[j] = monpro(result_bar[j], 1, mod, n_strike);
    }

    return result;
}

// ab hier INTT^psi als Gentleman-Sande (GS) butterfly, ebenfalls komplett im
// montgomery-bereich - gleiches prinzip wie oben, nur halt rückwärts und am
// schluss noch mit n^-1 skaliert

// rekursive helferfunktion, analog zu INTT_psi_Butterfly_unscaled, aber komplett
// im montgomery-bereich: v_hat_bar und psi_inv_bar liegen bereits in montgomery-form vor
Poly INTT_psi_Butterfly_Montgomery_unscaled(std::size_t n, Coeff mod, const Poly& v_hat_bar, Coeff psi_inv_bar, Coeff n_strike) {

    // rekursionsende: ein einzelnes element ist schon seine eigene (unskalierte) INTT
    if (n == 1) {
        return v_hat_bar;
    }

    const std::size_t half = n / 2;

    // psi_inv^2 im montgomery-bereich (= (psi^2)^-1 im montgomery-bereich), wird gleich
    // als "psi_inv" für die nächste (tiefere) rekursionsstufe weitergegeben
    const Coeff psi_inv_sq_bar = monpro(psi_inv_bar, psi_inv_bar, mod, n_strike);

    Poly v_strich_bar(half), v_zwei_strich_bar(half);

    // in dieser rekursionsstufe:
    // twiddle beginnt bei psi^-(2*0+1) = psi^-1 und wird pro schleifendurchlauf
    // mit psi_inv_sq_bar = psi^-2 multipliziert, sodass twiddle in schritt i
    // genau psi^-(2i+1) ist. alles durchgehend in montgomery-darstellung
    Coeff twiddle_bar = psi_inv_bar;

    for (std::size_t i = 0; i < half; ++i) {

        v_strich_bar[i]      = addmodnaive(v_hat_bar[i], v_hat_bar[i + half], mod);
        const Coeff diff_bar = submodnaive(v_hat_bar[i], v_hat_bar[i + half], mod);
        v_zwei_strich_bar[i] = monpro(diff_bar, twiddle_bar, mod, n_strike);

        twiddle_bar = monpro(twiddle_bar, psi_inv_sq_bar, mod, n_strike); // -> psi^-(2i+1)
    }

    // rekursive aufrufe auf halber länge. psi_inv_sq_bar entspricht dabei
    // dem "psi_inv" der nächsten stufe (vgl. omega = psi^2 im vorwärts-butterfly)
    const Poly teil_gerade_bar   = INTT_psi_Butterfly_Montgomery_unscaled(half, mod, v_strich_bar,      psi_inv_sq_bar, n_strike);
    const Poly teil_ungerade_bar = INTT_psi_Butterfly_Montgomery_unscaled(half, mod, v_zwei_strich_bar, psi_inv_sq_bar, n_strike);

    // ergebnis zusammensetzen (bleibt komplett im montgomery-bereich):
    Poly result(n);
    for (std::size_t j = 0; j < half; ++j) {
        result[2 * j]     = teil_gerade_bar[j];
        result[2 * j + 1] = teil_ungerade_bar[j];
    }

    return result;
}

// öffentliche funktion: konvertiert a einmalig in den montgomery-bereich, ruft die
// rekursive GS-butterfly-INTT auf, skaliert danach mit n^-1 (weiterhin im
// montgomery-bereich per monpro) und konvertiert das ergebnis erst ganz am ende
// ein einziges mal zurück
Poly INTT_psi_Butterfly_Montgomery(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {

    // einmalige montgomery-vorbereitung für dieses mod (wie in INTT_psi_montgomery)
    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    // a in den montgomery-bereich überführen: a_bar[i] = a[i] * r mod q
    Poly a_bar(n);
    for (std::size_t i = 0; i < n; ++i) {
        a_bar[i] = monpro(a[i], r2, mod, n_strike);
    }

    // psi^-1 und n^-1 ganz normal (also außerhalb von montgomery) per kleinem
    // fermat berechnen - passiert nur einmal, ein umweg über montgomery würd
    // sich hierfür eh nich lohnen (vgl. kommentar in INTT_psi_montgomery_naive.cpp)
    const Coeff psi_inverse = powmodnaive(psi, mod - 2, mod);
    const Coeff n_inverse   = powmodnaive(static_cast<Coeff>(n), mod - 2, mod);

    // beide einmalig in den montgomery-bereich überführen, damit sie in der
    // rekursion bzw. bei der skalierung per monpro verwendet werden können
    const Coeff psi_inverse_bar = monpro(psi_inverse, r2, mod, n_strike);
    const Coeff n_inverse_bar   = monpro(n_inverse,   r2, mod, n_strike);

    // rekursive GS-butterfly-INTT, komplett im montgomery-bereich, noch ohne 1/n:
    const Poly unskaliert_bar = INTT_psi_Butterfly_Montgomery_unscaled(n, mod, a_bar, psi_inverse_bar, n_strike);

    // mit n^-1 skalieren (im montgomery-bereich per monpro) und danach ein
    // einziges mal aus dem montgomery-bereich zurück konvertieren
    Poly result(n);
    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(unskaliert_bar[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }

    return result;
}