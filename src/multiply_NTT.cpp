//multiply_NTT
#include "multiply_NTT.h"
#include <iostream>
#include "mod_arith_naive.h"
#include "INTT_psi_naive.h"
#include "INTT_psi_montgomery_naive.h"
#include "INTT_psi_butterfly_naive.h"
#include "INTT_psi_butterfly_naive_pretwiddle.h"
#include "INTT_psi_butterfly_montgomery.h"
#include "INTT_psi_butterfly_montgomery_pretwiddle.h"
#include "INTT_psi_butterfly_montgomery_inplace.h"
#include "INTT_psi_butterfly_montgomery_inplace_pretwiddle.h"
#include "INTT_psi_butterfly_montgomery_inplace_pretwiddle_BONO.h"

// multipliziert zwei polynome über den ntt-umweg (ntt -> pointwise -> intt)
// statt schulbuch O(n^2). whichNTT wählt aus welche der ganzen ntt/intt
// varianten (naiv, montgomery, butterfly, pretwiddle, inplace, bono, ...)
// dafür benutzt werden - je nachdem anderer funktionsaufruf, sonst überall
// exakt dasselbe schema: beide polynome hintransformieren, punktweise
// multiplizieren, zurücktransformieren. voraussetzungen: a.size()==b.size()==n,
// mod=q prim mit q ≡ 1 (mod 2n), psi ist ne 2n-te einheitswurzel in Z_q
// (siehe NTT_psi_naive/INTT_psi_naive)

// alle ntt-varianten geben ihr ergebnis schon ausserhalb vom
// montgomery-bereich zurück, deshalb reicht hier überall die naive
// multiplikation mod q
Poly pointwise_multiply(const Poly &A, const Poly &B, Coeff mod) {
    const std::size_t n = A.size();
    Poly result(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = mulmodnaive(A[i], B[i], mod);
    }
    return result;
}

Poly multiply_NTT(const Poly &a, const Poly &b, Coeff mod, Coeff psi, const std::string &whichNTT) {
    const std::size_t n = a.size();

    // je nach whichNTT anderes ntt/intt-funktionspaar, aber immer dasselbe
    // schema (hin, pointwise, zurück) - nicht jeder block einzeln
    // kommentiert, is ja überall identisch
    if (whichNTT == "naive") {
        Poly NTT_a = NTT_psi_naive(n, mod, a, psi);
        Poly NTT_b = NTT_psi_naive(n, mod, b, psi);
        Poly pointwise = pointwise_multiply(NTT_a, NTT_b, mod);
        return INTT_psi_naive(n, mod, pointwise, psi);
    }
    if (whichNTT == "montgomery_naive") {
        Poly NTT_a = NTT_psi_montgomery(n, mod, a, psi);
        Poly NTT_b = NTT_psi_montgomery(n, mod, b, psi);
        Poly pointwise = pointwise_multiply(NTT_a, NTT_b, mod);
        return INTT_psi_montgomery(n, mod, pointwise, psi);
    }
    if (whichNTT == "butterfly_naive") {
        Poly NTT_a = NTT_psi_Butterfly(n, mod, a, psi);
        Poly NTT_b = NTT_psi_Butterfly(n, mod, b, psi);
        Poly pointwise = pointwise_multiply(NTT_a, NTT_b, mod);
        return INTT_psi_Butterfly(n, mod, pointwise, psi);
    }
    if (whichNTT == "butterfly_naive_pretwiddle") {
        Poly NTT_a = NTT_psi_Butterfly_pretwiddle(n, mod, a, psi);
        Poly NTT_b = NTT_psi_Butterfly_pretwiddle(n, mod, b, psi);
        Poly pointwise = pointwise_multiply(NTT_a, NTT_b, mod);
        return INTT_psi_Butterfly_pretwiddle(n, mod, pointwise, psi);
    }
    if (whichNTT == "butterfly_montgomery") {
        Poly NTT_a = NTT_psi_Butterfly_Montgomery(n, mod, a, psi);
        Poly NTT_b = NTT_psi_Butterfly_Montgomery(n, mod, b, psi);
        Poly pointwise = pointwise_multiply(NTT_a, NTT_b, mod);
        return INTT_psi_Butterfly_Montgomery(n, mod, pointwise, psi);
    }
    if (whichNTT == "butterfly_montgomery_pretwiddle") {
        Poly NTT_a = NTT_psi_butterfly_montgomery_pretwiddle(n, mod, a, psi);
        Poly NTT_b = NTT_psi_butterfly_montgomery_pretwiddle(n, mod, b, psi);
        Poly pointwise = pointwise_multiply(NTT_a, NTT_b, mod);
        return INTT_psi_butterfly_montgomery_pretwiddle(n, mod, pointwise, psi);
    }
    if (whichNTT == "butterfly_montgomery_inplace") {
        Poly NTT_a = NTT_psi_Butterfly_Montgomery_inplace(n, mod, a, psi);
        Poly NTT_b = NTT_psi_Butterfly_Montgomery_inplace(n, mod, b, psi);
        Poly pointwise = pointwise_multiply(NTT_a, NTT_b, mod);
        return INTT_psi_Butterfly_Montgomery_inplace(n, mod, pointwise, psi);
    }
    if (whichNTT == "butterfly_montgomery_inplace_pretwiddle") {
        Poly NTT_a = NTT_psi_Butterfly_Montgomery_inplace_pretwiddle(n, mod, a, psi);
        Poly NTT_b = NTT_psi_Butterfly_Montgomery_inplace_pretwiddle(n, mod, b, psi);
        Poly pointwise = pointwise_multiply(NTT_a, NTT_b, mod);
        return INTT_psi_Butterfly_Montgomery_inplace_pretwiddle(n, mod, pointwise, psi);
    }
    if (whichNTT == "butterfly_montgomery_inplace_BONOTrick") {
        Poly NTT_a = NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO(n, mod, a, psi);
        Poly NTT_b = NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO(n, mod, b, psi);
        Poly pointwise = pointwise_multiply(NTT_a, NTT_b, mod);
        return INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO(n, mod, pointwise, psi);
    }

    // keine der bekannten varianten getroffen -> lieber laut meckern statt
    // still irgendwas falsches zurückzugeben
    throw std::invalid_argument(
    "multiply_NTT: unbekannter Wert fuer whichNTT: \"" + whichNTT + "\"");
}