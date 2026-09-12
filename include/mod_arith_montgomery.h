//mod_arith_montgomery.h
#pragma once
#include "poly_types.h"
#include <iostream>

// grundfunktionen für montgomery-multiplikation: monpro selbst, plus die
// ganzen setup-helfer die man dafür braucht (r^2 mod n, n', mod2k). powmod_montgomery
// oben drauf macht modulare exponentiation komplett über monpro statt normalem %
// setup-werte (n_strike, r2) sind pro mod fix und sollten nur einmal berechnet werden,
// nicht bei jedem einzelnen monpro-aufruf neu

// x mod 2^k über eine bitmaske statt %
// voraussetzung: k < bitbreite(BigCoeff) = 128
inline Coeff mod2k_withshift(BigCoeff x, Coeff k) {
    if (k >= 128) {
        std::cout << "Fehler in mod2k_withshift, k=" << k << ", als größer als 128!\n";
        return 0;
    }
    BigCoeff one = 1;
    BigCoeff result = (one << k) - 1;
    return static_cast<Coeff>(x & result);
    //fmi:
    // (one << k) = 2^k
    // (one << k) - 1 = (011 ... 111)_2, mit der 0 an k-ter stelle
    // x & (one << k) - 1 lässt dann alle bits von x bis zur stelle k gleich,
    // ab der k-ten stelle werden aber alle bits von x null. das ist x mod 2^k!
}

// genau monpro aus der BA-definition
// voraussetzung: a_bar, b_bar < n < r = 2^k; n ungerade; k = 64(!)
inline Coeff monpro(Coeff a_bar, Coeff b_bar, Coeff n, Coeff n_strike) {
    BigCoeff ab = static_cast<BigCoeff>(a_bar) * b_bar;
    Coeff t  = mod2k_withshift(ab, 64);  // (1) t := a_bar*b_bar mod r
    Coeff m  = mod2k_withshift(t * n_strike, 64);   // (2) m := t*n' mod r
    BigCoeff abandmn = ab + static_cast<BigCoeff>(m)*n;
    Coeff u  = (abandmn) >> 64;        // (3) u := (a_bar*b_bar + m*n) / r, mit shift!
    if (u >= n) u = u-n;                  // (4)
    return u;
}


// multipliziert a und b modulo 'mod' mit dem montgomery-algo, siehe def BA
// nutzt alle tricks aus (setup wird als n_strike/r2 reingereicht statt neu berechnet)
// voraussetzungen: a, b<mod, mod ungerade, r = 2^k, k=64, mod < 2^63!
inline Coeff mulmodmontgomery(Coeff a, Coeff b, Coeff mod, Coeff n_strike, Coeff r2) {
    // (1) schon vorher gemacht und als n_strike übergeben
    Coeff a_bar = monpro(a, r2, mod, n_strike);   // (2)
    Coeff b_bar = monpro(b, r2, mod, n_strike);   // (3)

    Coeff x_bar = monpro(a_bar, b_bar, mod, n_strike);   // (4)
    Coeff x     = monpro(x_bar, 1, mod, n_strike);        // (5)
    return x;                                              // (6)
}

// helper-funktionen für montgomery. für ein festes n nur ein mal verwenden, nicht
// bei jeder multiplikation neu ausrechnen - genau dafür sind's ja setup-werte!

// hier wollen wir r^2 mod n berechnen
// hilfreich, um montgomery-residuen einer zahl zu berechnen
inline Coeff getr2(Coeff n, Coeff n_strike) {
    Coeff zero = 0;
    Coeff r2 = (zero - n) % n;   // ausrechnen von r (mod n) ohne r als solches zu berechnen
    //fmi:
    // wir wollen r = 2^k = 2^64 mod n berechnen:
    //2^64 (mod n) = 2^64 (mod n) - n (mod n)
    //= 2^64 -n (mod n)
    //= 0-n (mod n)
    r2 = r2 + r2; // 2r = 2 * 2^64
    if (r2 >= n) r2 = r2 - n;  // wir erhalten 2r (mod n)
    for (int i = 0; i < 6; ++i)
        //fmi:
        // wir erhalten 2r * 2r * r^-1 (mod n) = 2^2*r (mod n)
        // 2^2 r * 2^2 r * r^-1 (mod n) = 2^4*r (mod n)
        // ...= 2^64r (mod n) = 2^64*2^64 (mod n) = r^2 (mod n)
        r2 = monpro(r2, r2, n, n_strike);
    return r2; //return r^2 (mod n)
}

// hier wollen wir -n^-1 mod r, r=2^64 berechnen
// siehe trick BA
// hilfreich, um montgomery zu berechnen
inline Coeff getnstrike(Coeff n) {
    Coeff x = 1;
    Coeff two = 2;
    for (int i = 0; i < 6; ++i)    // 1->2->4->8->16->32->64 bit: 6 schritte
        x = x * (two - n * x);
    // mod r = mod 2^64 passiert von selbst (uint64_t wrapt)
    Coeff zero = 0;
    return mod2k_withshift(zero - x, 64); //-n^-1 mod r berechnen, x = n^-1

}


// modulare exponentiation komplett über montgomery-multiplikation
// macht exakt dasselbe wie powmodnaive (gleiche signatur, gleiches ergebnis!),
// benutzt intern aber monpro() statt mulmodnaive() (also statt normalem %)
inline Coeff powmod_montgomery(Coeff base, Coeff exponent, Coeff mod) {
    const Coeff n_strike = getnstrike(mod);
    const Coeff r2       = getr2(mod, n_strike);

    // base und den startwert 1 einmalig in den montgomery-bereich überführen:
    Coeff base_bar   = monpro(base % mod, r2, mod, n_strike);
    Coeff result_bar = monpro(Coeff{1} % mod, r2, mod, n_strike); // montgomery-form von 1

    while (exponent > 0) {
        if (exponent & 1) {
            result_bar = monpro(result_bar, base_bar, mod, n_strike);
        }
        base_bar = monpro(base_bar, base_bar, mod, n_strike);
        exponent >>= 1;
    }

    // ergebnis am ende einmalig aus dem montgomery-bereich zurückholen:
    return monpro(result_bar, 1, mod, n_strike);
}