#pragma once
#include "poly_types.h"

Poly multiply_naive(const Poly& a, const Poly& b, Coeff mod);

Poly multiply_naive_negacyclic(const Poly& a, const Poly& b, Coeff mod);