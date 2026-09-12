#pragma once
#include "poly_types.h"

Poly NTT_psi_Butterfly_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi);
Poly INTT_psi_Butterfly_pretwiddle(std::size_t n, Coeff mod, const Poly& a, Coeff psi);

//Eigt. interne Hilfsfunktion:
Poly NTT_psi_Butterfly_rec(std::size_t n, std::size_t full_n, Coeff mod, const Poly& a, const std::vector<Coeff>& twiddles);
Poly INTT_psi_Butterfly_unscaled(std::size_t n, std::size_t full_n, Coeff mod, const Poly& v_hat, const std::vector<Coeff>& twiddles);