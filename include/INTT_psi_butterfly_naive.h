#pragma once
#include "poly_types.h"

Poly NTT_psi_Butterfly(std::size_t n, Coeff mod, const Poly& a, Coeff psi);
Poly INTT_psi_Butterfly(std::size_t n, Coeff mod, const Poly& a, Coeff psi);


//Eigt. static/ interne Hilfsfunktion:
Poly INTT_psi_Butterfly_unscaled(std::size_t n, Coeff mod, const Poly& v_hat, Coeff psi_inv);