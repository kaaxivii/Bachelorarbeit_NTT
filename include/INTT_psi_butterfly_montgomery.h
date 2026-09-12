#pragma once
#include "poly_types.h"

Poly NTT_psi_Butterfly_Montgomery(std::size_t n, Coeff mod, const Poly& a, Coeff psi);
Poly INTT_psi_Butterfly_Montgomery(std::size_t n, Coeff mod, const Poly& a, Coeff psi);

//Eigt. intern:
Poly INTT_psi_Butterfly_Montgomery_unscaled(std::size_t n, Coeff mod, const Poly& v_hat_bar, Coeff psi_inv_bar, Coeff n_strike);
Poly NTT_psi_Butterfly_Montgomery_bar(std::size_t n, Coeff mod, const Poly& a_bar, Coeff psi_bar, Coeff n_strike);