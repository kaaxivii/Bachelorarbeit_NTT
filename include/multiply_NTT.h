#pragma once
#include "poly_types.h"
#include <iostream>

Poly multiply_NTT(const Poly& a, const Poly& b, Coeff mod, Coeff psi, const std::string &whichNTT);

//Hilfsfunktion:
Poly pointwise_multiply(const Poly &A, const Poly &B, Coeff mod);