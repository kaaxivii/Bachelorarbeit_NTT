#pragma once
#include "poly_types.h"

Poly getrandompoly (std::size_t n, Coeff mod);

Coeff getpsi(std::size_t n, Coeff mod);

Poly primefactors(std::size_t n, Coeff m);
