#pragma once
#include "poly_types.h"

Poly NTT_psi_montgomery(std::size_t n, Coeff mod, const Poly& a, Coeff psi);

Poly INTT_psi_montgomery(std::size_t n, Coeff mod, const Poly& a, Coeff psi);
