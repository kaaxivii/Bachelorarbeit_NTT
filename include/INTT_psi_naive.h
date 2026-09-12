#pragma once
#include "poly_types.h"


Poly NTT_psi_naive(size_t size, Coeff mod, const Poly & poly, Coeff psi);

Poly INTT_psi_naive(size_t size, Coeff mod, const Poly & poly, Coeff psi);
