#pragma once
#include <cstdint>
#include <vector>

// Ein Koeffizient lebt später in Z/pZ (Restklasse modulo einer Primzahl).
using Coeff = std::uint64_t;

//Ein Koeffizient, der durch Coeff * Coeff entstanden ist.
using BigCoeff = __uint128_t;

// Ein Polynom als Vektor seiner Koeffizienten
// p(x) = coeffs[0] + coeffs[1]*x + coeffs[2]*x^2 + ...
using Poly = std::vector<Coeff>;
