//mod_arith_naive
#pragma once
//fmi:
//#pragma once verhindert doppelte einbindung innerhalb einer translation unit (include guard)
//inline erlaubt legale mehrfache definition über mehrere translation units (z.b. .cpp-dateien) hinweg
//__(..) anstatt std::(..), da uint128_t weil keine normale bib-funktion, sondern compilerzeug
#include "poly_types.h"

// naive modulare grundrechenarten (add/sub/mul mit direktem %) plus square-and-multiply
// exponentiation drauf aufgebaut - kein montgomery-trick hier, dafür einfach und als
// referenz zum gegenchecken der schnelleren varianten gedacht

// addiert a und b modulo `mod`. setzt voraus, dass a < mod und b < mod gilt
inline Coeff addmodnaive(Coeff a, Coeff b, Coeff mod) {
    Coeff sum = a + b;
    return (sum >= mod) ? sum - mod : sum;
}

// multipliziert a und b modulo `mod`, ohne dass es zu einem overflow kommt
inline Coeff mulmodnaive(Coeff a, Coeff b, Coeff mod) {
    __uint128_t product = static_cast<__uint128_t>(a) * static_cast<__uint128_t>(b);
    return static_cast<Coeff>(product % mod);
}

// schnelle modulare exponentiation ("square-and-multiply")
// berechnet base^exponent mod `mod` in O(log exponent) statt O(exponent) schritten
inline Coeff powmodnaive(Coeff base, Coeff exponent, Coeff mod) {
    Coeff result = 1 % mod;
    base = base % mod;

    while (exponent > 0) {
        if (exponent & 1) {                       // niedrigstes bit gesetzt?
            result = mulmodnaive(result, base, mod);
        }
        base = mulmodnaive(base, base, mod);      // base = base^2
        exponent >>= 1;                            // nächstes bit betrachten
    }

    return result;
}
// fmi: exponent bitweise von rechts nach links durchgehen
// bei jedem bit wird `base` quadriert (das entspricht einer verdopplung des exponenten)
// ist das aktuelle bit 1, wird zusätzlich das aktuelle `base` ins ergebnis multipliziert
// z.b.: 3^13 = 3^((1101)_2) = 3^8 * 3^4 * 3^1 -- nur 4 statt 13 multiplikationen nötig

// subtrahiert b von a modulo `mod`. setzt voraus, dass a < mod und b < mod gilt
// (a - b) kann bei unsigned typen "unterlaufen" (wrap around), deswegen sonderfall a < b
inline Coeff submodnaive(Coeff a, Coeff b, Coeff mod) {
    return (a >= b) ? (a - b) : (mod - b + a);
}