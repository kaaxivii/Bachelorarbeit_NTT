//getter_functions
#include "getter_functions.h"
#include "poly_types.h"
#include "mod_arith_naive.h"
#include <random>
#include <vector>
#include <stdexcept>

// stellt random-polynome und die psi-suche für ntt bereit (primitive 2n-te einheitswurzel mod q)
// dafür brauch ich erstmal die primfaktoren der ordnung, damit man prüfen kann ob ein kandidat
// wirklich die volle ordnung hat und nicht nur nen teiler davon
// getrandompoly is nur zum testen/benchmarken gedacht, keine krypto-qualität an der zufälligkeit
// mod wird als exklusive obergrenze behandelt (werte 0..mod-1)

// erzeugt polynom der länge n mit zufälligen koeffizienten in [0, mod-1]
Poly getrandompoly(std::size_t n, Coeff mod) {
    Poly result(n);

    static std::random_device rd;
    static std::mt19937_64 gen(rd());

    std::uniform_int_distribution<Coeff> dist(0, mod - 1);

    for (std::size_t i = 0; i < n; ++i) {
        result[i] = dist(gen);
    }

    return result;
}

// liefert alle primfaktoren von m (ohne Vielfachheiten), z.b. primefactors(12) = {2, 3}
// m sollte nicht zu groß sein, passt bei ntt aber
Poly primefactors(Coeff m) {
    //leerer behälter für die primfaktoren
    std::vector<Coeff> factors;

    //beachte grenze p*p <= m!
    for (Coeff p = 2; p * p <= m; ++p) {
        if (m % p == 0) {
            //p ist immer prim. angenommen nicht: dann gäbe es kleinere zahlen als p die prim wären
            //die hätten wir schon vorher in der schleife gefunden und komplett rausdividiert
            //bsp: p = 6 = 2*3. wenn wir bei 6 ankommen ist m nicht mehr durch 2 oder 3 teilbar
            //also auch nich mehr durch 6
            //fmi: factors.push_back(p) hängt p dynamisch an den vektor factors an
            factors.push_back(p);
            while (m % p == 0) {
                m = m/p;
            }
        }
    }
    //weil wir die grenze in der schleife so gesetzt haben, kann hier noch ein rest-primfaktor > sqrt(m) übrig bleiben
    if (m > 1) {
        factors.push_back(m);
    }

    return factors;
}

// prüft ob candidate wirklich ordnung GENAU order hat (statt nur einen echten teiler davon)
// vorbedingung: candidate^order == 1 (mod q) gilt schon automatisch (s. getpsi weiter unten)
bool hasexactorder(Coeff candidate, Coeff order, Coeff mod, const Poly& orderfactors) {
    for (Coeff p : orderfactors) { // NOLINT(*-use-anyofallof)
        //wenn candidate^(order/p) (mod mod) = 1 ist, ist die ordnung nur ein teiler von order, nicht order selbst
        if (powmodnaive(candidate, order / p, mod) == 1) {
            return false;   // Ordnung ist ein echter Teiler von order -> nicht primitiv
        }
    }
    return true;
}

// sucht eine primitive 2n-te einheitswurzel psi mod q, wird für ntt/intt gebraucht
Coeff getpsi(std::size_t n, Coeff mod) {
    const Coeff order = 2 * static_cast<Coeff>(n);   // psi soll Ordnung genau 2n haben

    //ohne (mod-1) teilbar durch 2n gibts so ein element schlicht nich (lagrange)
    if (order == 0 || (mod - 1) % order != 0) {
        throw std::invalid_argument(
            "getpsi: (q - 1) ist nicht durch 2n teilbar - es existiert keine primitive "
            "2n-te Einheitswurzel fuer dieses (n, q). Waehle ein anderes q."
        );
    }
    //exponent für die kandidaten-erzeugung unten, ergibt sich direkt aus fermat
    const Coeff exponent = (mod - 1) / order;
    const Poly orderfactors = primefactors(order);

    static std::random_device rd;
    static std::mt19937_64 gen(rd());
    std::uniform_int_distribution<Coeff> dist(2, mod - 2);

    while (true) {
        const Coeff a = dist(gen);
        //mit kleinem fermat gilt: (a^((mod-1)/2n))^2n = a^(mod-1) = 1 (mod mod)
        //bleibt nur noch zu checken ob für alle k<2n candidate^k != 1 (mod mod) - sonst wärs ne kleinere ordnung
        const Coeff candidate = powmodnaive(a, exponent, mod);

        //genau das prüfen wir hier
        if (hasexactorder(candidate, order, mod, orderfactors)) {
            return candidate;
        }
        // sonst: a war zu speziel, nächster versuch mit neuem a
    }
}