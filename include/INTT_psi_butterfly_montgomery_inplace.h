#pragma once
#include "poly_types.h"

Poly NTT_psi_Butterfly_Montgomery_inplace(std::size_t n, Coeff mod, const Poly& a, Coeff psi);
Poly INTT_psi_Butterfly_Montgomery_inplace(std::size_t n, Coeff mod, const Poly& a, Coeff psi);
Poly INTT_psi_Butterfly_Montgomery_inplace_without_powmodnaive(std::size_t n, Coeff mod, const Poly& a, Coeff psi);

//eigt static, aber wer weiß, vlt mal nützlich
void NTT_psi_Butterfly_Montgomery_inplace_rec(Poly& arr, std::size_t offset, std::size_t size, Coeff mod, Coeff psi_bar, Coeff n_strike);
void INTT_psi_Butterfly_Montgomery_inplace_rec(Poly& arr, std::size_t offset, std::size_t size, Coeff mod, Coeff psi_inv_bar, Coeff n_strike);
void bitreverse_permute(Poly& arr, std::size_t n);
