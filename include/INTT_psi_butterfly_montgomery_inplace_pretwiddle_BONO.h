#pragma once
#include "poly_types.h"
#include <vector>

Poly NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO(std::size_t n, Coeff mod, const Poly& a, Coeff psi);
Poly INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_BONO(std::size_t n, Coeff mod, const Poly& a, Coeff psi);

//Eigt. interne Hilfsfunktionen:
std::size_t bitreverse_index(std::size_t x, std::size_t bits);
std::size_t ilog2(std::size_t n);
std::vector<Coeff> precompute_twiddles_bono(std::size_t n, Coeff mod, Coeff base_bar, Coeff n_strike);