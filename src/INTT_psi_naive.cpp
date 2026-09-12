//INTT_psi_naive
#include <iostream>
#include "INTT_psi_naive.h"
#include "poly_types.h"
#include "mod_arith_naive.h"

// ganz naive ntt/intt (negativ gefaltet), 1:1-umsetzung der definitionsformel
// also O(n^2), zwei verschachtelte schleifen, keine butterfly-struktur.
// voraussetzungen: mod=q prim, q ≡ 1 (mod 2n), psi ist ne 2n-te
// einheitswurzel in Z_q, a.size()==n

Poly NTT_psi_naive(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {
    Poly result(n, 0);

    // vorberechnung aller psi^x (mod mod), 0<x<2n. würden wir das in den
    // zwei for-schleifen unten machen, hätten wir O(n^4) aufwand
    std::vector<Coeff> psi_exponent_table(2*n);
    psi_exponent_table[0] = 1 % mod;

    for (std::size_t k = 1; k < 2*n; ++k) {
        psi_exponent_table[k] = mulmodnaive(psi_exponent_table[k-1], psi, mod);
    }

    // eigentliche doppelschleife nach definitionsformel
    for (std::size_t j = 0; j < n; ++j) {
        Coeff sum = 0;

        for (std::size_t i = 0; i < n; ++i) {
            // psi^2n = 1, deshalb m = (2ij+i) mod 2n und nicht einfach
            // m = 2ij+i - diese annahme wurde auch schon beim erstellen von
            // psi_exponent_table oben getroffen
            std::size_t m = addmodnaive(mulmodnaive(mulmodnaive(
                2,i,2*n),j,2*n), i, 2*n);
            sum = addmodnaive(sum, mulmodnaive(a[i],psi_exponent_table[m],mod), mod);
        }

        result[j] = sum;
    }

    return result;
}

Poly INTT_psi_naive(std::size_t n, Coeff mod, const Poly& a, Coeff psi) {
    Poly result(n, 0);

    // statt a^(q-2) durch q-2 einzelne multiplikationen auszurechnen nutzen
    // wir square-and-multiply (powmodnaive) und brauchen nur noch O(log q)
    // schritte
    const Coeff psi_inverse = powmodnaive(psi, mod - 2, mod);
    const Coeff n_inverse = powmodnaive(static_cast<Coeff>(n), mod - 2, mod);

    // vorberechnung aller psi^-x (mod mod), 0<x<2n - sonst wieder O(n^4) in
    // den zwei schleifen unten
    std::vector<Coeff> psi_exponent_table(2*n);
    psi_exponent_table[0] = 1 % mod;

    for (std::size_t k = 1; k < 2*n; ++k) {
        psi_exponent_table[k] = mulmodnaive(psi_exponent_table[k-1], psi_inverse, mod);
    }

    // eigentliche doppelschleife, spiegelbildlich zur ntt oben (m benutzt
    // hier +j statt +i, sonst gleiches schema)
    for (std::size_t j = 0; j < n; ++j) {
        Coeff sum = 0;

        for (std::size_t i = 0; i < n; ++i) {
            std::size_t m = addmodnaive(mulmodnaive(mulmodnaive(
                2,i,2*n),j,2*n),j, 2*n);
            sum = addmodnaive(sum, mulmodnaive(a[i],psi_exponent_table[m], mod), mod);
        }

        // erst hier am schluss mit n^-1 skalieren
        result[j] = mulmodnaive(sum, n_inverse, mod);
    }

    return result;
}