#include "hamiltonian.h"

long chain_dim(const chain_t *c) { return 1L << c->nsite; }

void chain_multiply(const chain_t *c, const double _Complex *v, double _Complex *out) {
  long dim = chain_dim(c), s;
  int i;
  /* S+_i S-_{i+1} has the amplitude (J + i D)/2, its conjugate (J - i D)/2 */
  double _Complex amp = 0.5 * (c->j + I * c->dm);
  for (s = 0; s < dim; s++) {
    double diag = 0.0;
    for (i = 0; i < c->nsite; i++) {
      int up_i = (int)((s >> i) & 1L);
      diag -= c->field * ((i % 2) ? -1.0 : 1.0) * (up_i ? 0.5 : -0.5);
      if (i + 1 < c->nsite) {
        int up_j = (int)((s >> (i + 1)) & 1L);
        diag += c->jz * (up_i == up_j ? 0.25 : -0.25);
        if (up_i != up_j) {
          long t = s ^ (3L << i); /* flip both spins */
          /* <t|H|s>: spin i goes up (S+_i S-_{i+1}) when it was down in s */
          out[t] += (up_i ? conj(amp) : amp) * v[s];
        }
      }
    }
    out[s] += diag * v[s];
  }
}

void chain_sz(const chain_t *c, int site, const double _Complex *v, double _Complex *out) {
  long dim = chain_dim(c), s;
  for (s = 0; s < dim; s++) out[s] = (((s >> site) & 1L) ? 0.5 : -0.5) * v[s];
}
