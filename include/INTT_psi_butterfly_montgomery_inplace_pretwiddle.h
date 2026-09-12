#pragma once
#include "poly_types.h"
#include <vector>

Poly NTT_psi_Butterfly_Montgomery_inplace_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi);
Poly INTT_psi_Butterfly_Montgomery_inplace_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi);

void NTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(Poly& arr, std::size_t offset, std::size_t size, std::size_t n, Coeff mod, const std::vector<Coeff>& twiddles, Coeff n_strike);
void INTT_psi_Butterfly_Montgomery_inplace_pretwiddle_rec(Poly& arr, std::size_t offset, std::size_t size, std::size_t n, Coeff mod, const std::vector<Coeff>& twiddles, Coeff n_strike);

//Eigt. interne Hilffunktion:
std::vector<Coeff> precompute_twiddles_montgomery_inplace(std::size_t n, Coeff mod, Coeff base_bar, Coeff n_strike);