//multiply_naive
#include "multiply_naive.h"
#include "mod_arith_naive.h"

// zwei schulbuch-multiplikationen für polynome, beide O(n^2). die erste is
// die ganz normale polynommultiplikation (ergebnis doppelt so lang wie die
// eingabe), die zweite rechnet direkt im ring mod (mod, x^n+1) - also
// dasselbe negazyklische produkt das am ende auch bei der ntt-pipeline
// rauskommt, nur eben ohne ntt

//wie im schulbuch naiv zuerst multiplizieren, dann modulo nehmen. aufwand O(n^2)
Poly multiply_naive(const Poly& a, const Poly& b, Coeff mod) {
    if (a.empty() || b.empty()) {
        return {};
    }

    const std::size_t asize = a.size();
    const std::size_t bsize = b.size();
    // kein wrap around wegen der if-abfrage oben!
    const std::size_t resultsize = asize + bsize - 1;

    // speicher einmal in voller größe reservieren, mit 0 initialisiert
    Poly result(resultsize, 0);

    // naiv multiplizieren von a und b, jeder koeffizient von a mit jedem
    // von b, ergebnis landet an position i+j
    for (std::size_t i = 0; i < asize; ++i) {
        for (std::size_t j = 0; j < bsize; ++j) {
            const Coeff term = mulmodnaive(a[i], b[j], mod);
            result[i + j] = addmodnaive(result[i + j], term, mod);
        }
    }

    return result; // named return value optimization: kein unnötiges kopieren
}

// naive multiplikation zweier polynome modulo (mod, x^n+1) - berechnet
// dieselbe sache wie die ntt-pipeline (negazyklisches produkt), nur eben mit
// schulbuch-verfahren statt ntt. deshalb ergebnislänge n, nicht 2n-1 wie bei
// multiply_naive oben: oberhalb von n wird zurückgefaltet weil x^n in
// diesem ring gleich -1 ist - der "obere" teil des produkts wird also nicht
// abgeschnitten sondern mit umgekehrtem vorzeichen aufaddiert
Poly multiply_naive_negacyclic(const Poly& a, const Poly& b, Coeff mod) {
    const std::size_t n = a.size(); // a.size() == b.size() == n vorausgesetzt
    Poly result(n, 0);

    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const Coeff term = mulmodnaive(a[i], b[j], mod);
            const std::size_t k = i + j;
            // unterhalb n ganz normal aufaddieren, ab n zurückgefaltet mit
            // minuszeichen (x^n = -1 in diesem ring)
            if (k < n) {
                result[k] = addmodnaive(result[k], term, mod);
            } else {
                result[k - n] = submodnaive(result[k - n], term, mod);
            }
        }
    }
    return result;
}