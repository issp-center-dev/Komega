/* Spin-1/2 chain with open ends:
 *   H = sum_i [ J (Sx_i Sx_{i+1} + Sy_i Sy_{i+1}) + Jz Sz_i Sz_{i+1}
 *             + D (Sx_i Sy_{i+1} - Sy_i Sx_{i+1}) ]  - h sum_i (-1)^i Sz_i
 * Basis: bit i of the state index is 1 when spin i is up.
 */
#ifndef HAMILTONIAN_H
#define HAMILTONIAN_H
#include <complex.h>

typedef struct {
  int nsite;    /* number of spins */
  double j;     /* exchange in the plane */
  double jz;    /* Ising exchange */
  double dm;    /* Dzyaloshinskii-Moriya coupling */
  double field; /* staggered field */
} chain_t;

/* dimension of the Hilbert space, 2^nsite */
long chain_dim(const chain_t *c);

/* out += H v   (out is NOT cleared) */
void chain_multiply(const chain_t *c, const double _Complex *v, double _Complex *out);

/* out = S^z_site v */
void chain_sz(const chain_t *c, int site, const double _Complex *v, double _Complex *out);

#endif
