#pragma once
#include "poly_types.h"
#include <vector>

Poly INTT_psi_butterfly_montgomery_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi);
Poly NTT_psi_butterfly_montgomery_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi);

//Eigt. interne Hilffunktionen:
std::vector<Coeff> precompute_twiddles_montgomery(std::size_t n, Coeff mod, Coeff base_bar, Coeff n_strike);
Poly NTT_psi_Butterfly_Montgomery_bar(std::size_t n, std::size_t full_n, Coeff mod, const Poly& a_bar, const std::vector<Coeff>& twiddles, Coeff n_strike);
Poly INTT_psi_Butterfly_Montgomery_unscaled(std::size_t n, std::size_t full_n, Coeff mod, const Poly& v_hat_bar, const std::vector<Coeff>& twiddles, Coeff n_strike);