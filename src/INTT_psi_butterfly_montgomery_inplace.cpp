//INTT_psi_butterfly_montgomery_inplace
#include "INTT_psi_butterfly_montgomery_inplace.h"
#include "mod_arith_naive.h"       // (nur fuer Index-/Einmal-Rechnung)
#include "mod_arith_montgomery.h"
#include "poly_types.h"

// in-place ntt/intt mit dem cooley-tukey/gentleman-sande butterfly-schema und
// montgomery-arithmetik statt normaler modulo-reduktion. kein a_even/a_odd
// mehr wie bei der nicht-in-place-version, stattdessen wird einmal am anfang
// bit-reversed sortiert und dann direkt im selben array rekursiert - spart
// die ganzen hilfsvektoren pro rekursionsstufe. am ende (bei intt) wird das
// bit-reversal wieder rückgängig gemacht statt der result[2j]/result[2j+1]
// verschränkung aus der alten version

// vertauscht arr[i] mit arr[bitrev(i)] für alle i, bitrev(i) sind die bits
// von i in umgekehrter reihenfolge (n muss ne zweierpotenz sein)
void bitreverse_permute(Poly& arr, std::size_t n) {
    // wie viele bits brauchen wir um alle indizes 0..n-1 darzustellen? <<
    // schiebt 1 um log2n nach links (=2^log2n), schleife zählt hoch bis
    // 2^log2n >= n ist - dann reichen log2n bits für n
    std::size_t log2n = 0;
    while ((std::size_t{1} << log2n) < n) {
        ++log2n;
    }

    for (std::size_t i = 0; i < n; ++i) {

        // bits von i in umgekehrter reihenfolge einsammeln
        std::size_t j = 0;
        std::size_t x = i;
        for (std::size_t b = 0; b < log2n; ++b) {
            // letztes bit von x nehmen und an b-ter stelle von j anhängen
            j = (j << 1) | (x & 1);
            // letztes bit von x raushauen, damit beim nächsten durchlauf
            // ein neues bit dran ist
            x >>= 1;
        }

        // nur bei i<j tauschen, sonst tauscht man zweimal und macht alles
        // wieder rückgängig
        if (i < j) {
            const Coeff temp = arr[i];
            arr[i] = arr[j];
            arr[j] = temp;
        }
    }
}

// rekursive hilfsfunktion für die ntt, arbeitet in-place auf
// arr[offset..offset+size-1]. voraussetzung: der bereich liegt schon
// bit-reversed vor (macht der öffentliche wrapper einmal ganz am anfang) -
// dadurch stehen bei jeder rekursionsstufe im jeweiligen block automatisch
// die geraden bzw ungeraden indizes zusammen. am ende steht die ntt dann in
// natürlicher reihenfolge da
void NTT_psi_Butterfly_Montgomery_inplace_rec(Poly& arr, std::size_t offset, std::size_t size, Coeff mod, Coeff psi_bar, Coeff n_strike) {
    // rekursionsende bei einem einzelnen element
    if (size == 1) {
        return;
    }

    const std::size_t half = size / 2;
    const Coeff omega_bar = monpro(psi_bar, psi_bar, mod, n_strike);

    // erst beide hälften rekursiv transformieren (mit omega_bar)
    NTT_psi_Butterfly_Montgomery_inplace_rec(arr, offset,        half, mod, omega_bar, n_strike);
    NTT_psi_Butterfly_Montgomery_inplace_rec(arr, offset + half, half, mod, omega_bar, n_strike);

    // dann butterfly auf den disjunkten paaren (offset+j, offset+j+half)
    Coeff twiddle_bar = psi_bar; // psi^(2*0+1) = psi^1, montgomery-form

    for (std::size_t j = 0; j < half; ++j) {
        const Coeff u = arr[offset + j];
        const Coeff t = monpro(twiddle_bar, arr[offset + j + half], mod, n_strike);

        arr[offset + j]        = addmodnaive(u, t, mod);
        arr[offset + j + half] = submodnaive(u, t, mod);

        // bezogen auf diese rekursionsstufe: twiddle_bar = psi^(2j+1) (psi
        // ist hier vlt schon psi^2, psi^4, ... je nach stufe) - siehe auch
        // die intt-version unten für die spiegelbildliche logik
        twiddle_bar = monpro(twiddle_bar, omega_bar, mod, n_strike);
    }
}

// öffentliche funktion: macht ne kopie von a (original bleibt unangetastet),
// bringt die kopie in den montgomery-bereich, sortiert sie einmal
// bit-reversed und ruft dann die komplett in-place rekursion drauf
Poly NTT_psi_Butterfly_Montgomery_inplace(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {

    Poly result = a; // einzige kopie, ab hier passiert alles in-place auf 'result'

    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    // in den montgomery-bereich überführen (in-place)
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }
    const Coeff psi_bar = monpro(psi, r2, mod, n_strike);

    // einmalig bit-reversed sortieren, ersetzt das a_even/a_odd-aufteilen
    // aus der nicht-in-place-version
    bitreverse_permute(result, n);

    // rekursive ct-butterfly-kombination
    NTT_psi_Butterfly_Montgomery_inplace_rec(result, 0, n, mod, psi_bar, n_strike);

    // aus dem montgomery-bereich wieder zurück
    for (std::size_t j = 0; j < n; ++j) {
        result[j] = monpro(result[j], 1, mod, n_strike);
    }

    return result;
}

// rekursive hilfsfunktion für die intt, genau wie bei der ntt in-place auf
// arr[offset..offset+size-1] - nur ohne die abschließende verschränkung
// (result[2j]/result[2j+1]) wie bei der nicht-in-place version. das
// ergebnis liegt danach deshalb bit-reversed vor, das korrigiert der
// öffentliche wrapper am ende in einem rutsch
void INTT_psi_Butterfly_Montgomery_inplace_rec(Poly& arr, std::size_t offset, std::size_t size, Coeff mod, Coeff psi_inv_bar, Coeff n_strike) {

    // rekursionsende
    if (size == 1) {
        return;
    }

    const std::size_t half = size / 2;
    const Coeff psi_inv_sq_bar = monpro(psi_inv_bar, psi_inv_bar, mod, n_strike);

    // erst butterfly auf den disjunkten paaren (offset+i, offset+i+half)
    Coeff twiddle_bar = psi_inv_bar; // psi^-(2*0+1) = psi^-1, montgomery-form

    for (std::size_t i = 0; i < half; ++i) {
        const Coeff u = arr[offset + i];
        const Coeff t = arr[offset + i + half];

        arr[offset + i]        = addmodnaive(u, t, mod);
        arr[offset + i + half] = monpro(submodnaive(u, t, mod), twiddle_bar, mod, n_strike);

        twiddle_bar = monpro(twiddle_bar, psi_inv_sq_bar, mod, n_strike); // -> psi^-(2(i+1))
    }

    // dann beide (jetzt disjunkten, zusammenhängenden) hälften rekursiv,
    // mit psi_inv_sq_bar als "psi_inv" der nächsten stufe
    INTT_psi_Butterfly_Montgomery_inplace_rec(arr, offset,        half, mod, psi_inv_sq_bar, n_strike);
    INTT_psi_Butterfly_Montgomery_inplace_rec(arr, offset + half, half, mod, psi_inv_sq_bar, n_strike);
}

// öffentliche funktion: kopie von a anlegen, in montgomery-bereich bringen,
// in-place rekursion aufrufen (ergebnis liegt dann bit-reversed vor), das
// bit-reversal einmal rückgängig machen, mit n^-1 skalieren und zurück
// konvertieren
Poly INTT_psi_Butterfly_Montgomery_inplace(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {

    Poly result = a; // einzige kopie, ab hier passiert alles in-place auf 'result'

    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    // in den montgomery-bereich überführen
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }

    // psi_inv und n_inverse (außerhalb von montgomery) über kleinen fermat
    // berechnen, also ganz naiv und nur einmal - genau wie schon bei der
    // nicht-in-place-montgomery-version
    const Coeff psi_inverse = powmodnaive(psi, mod - 2, mod);
    const Coeff n_inverse   = powmodnaive(static_cast<Coeff>(n), mod - 2, mod);
    const Coeff psi_inverse_bar = monpro(psi_inverse, r2, mod, n_strike);
    const Coeff n_inverse_bar   = monpro(n_inverse,   r2, mod, n_strike);

    // rekursive gs-butterfly-kombination, ergebnis liegt danach bit-reversed vor!
    INTT_psi_Butterfly_Montgomery_inplace_rec(result, 0, n, mod, psi_inverse_bar, n_strike);

    // bit-reversal rückgängig machen (ersetzt die result[2j]/result[2j+1]
    // verschränkung aus der nicht-in-place-version)
    bitreverse_permute(result, n);

    // mit n^-1 skalieren (im montgomery-bereich) und danach zurückkonvertieren
    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(result[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }

    return result;
}

// genau wie INTT_psi_Butterfly_Montgomery_inplace, aber ohne powmodnaive,
// sondern nur mit montgomery durchgehend - zum testen obs schneller ist als
// mit powmodnaive ohne montgomery hier
Poly INTT_psi_Butterfly_Montgomery_inplace_without_powmodnaive(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {
    Poly result = a; // einzige kopie, ab hier passiert alles in-place auf 'result'

    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    // in den montgomery-bereich überführen
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = monpro(result[i], r2, mod, n_strike);
    }

    // unterschied zur variante oben: psi_inv und n_inverse werden hier MIT
    // montgomery per kleinem fermat berechnet statt naiv
    const Coeff psi_inverse = powmod_montgomery(psi, mod - 2, mod);
    const Coeff n_inverse   = powmod_montgomery(static_cast<Coeff>(n), mod - 2, mod);
    const Coeff psi_inverse_bar = monpro(psi_inverse, r2, mod, n_strike);
    const Coeff n_inverse_bar   = monpro(n_inverse,   r2, mod, n_strike);

    // rekursive gs-butterfly-kombination, ergebnis liegt danach bit-reversed vor!
    INTT_psi_Butterfly_Montgomery_inplace_rec(result, 0, n, mod, psi_inverse_bar, n_strike);

    // bit-reversal rückgängig machen (ersetzt die result[2j]/result[2j+1]
    // verschränkung aus der nicht-in-place-version)
    bitreverse_permute(result, n);

    // mit n^-1 skalieren (im montgomery-bereich) und danach zurückkonvertieren
    for (std::size_t j = 0; j < n; ++j) {
        const Coeff scaled_bar = monpro(result[j], n_inverse_bar, mod, n_strike);
        result[j] = monpro(scaled_bar, 1, mod, n_strike);
    }

    return result;
}