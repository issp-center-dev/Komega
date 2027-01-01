/* Prints the energy expectation value of the Neel state and of a
 * superposition, as a smoke test of the Hamiltonian. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "hamiltonian.h"

int main(void) {
  chain_t c = {8, 1.0, 0.7, 0.3, 0.2};
  long dim = chain_dim(&c), s, neel = 0;
  double _Complex *v = calloc((size_t)dim, sizeof *v), *hv = calloc((size_t)dim, sizeof *hv);
  double _Complex e = 0.0;
  double norm = 0.0;
  int i;
  if (!v || !hv) return 1;
  for (i = 0; i < c.nsite; i += 2) neel |= 1L << i;
  v[neel] = 1.0;
  chain_multiply(&c, v, hv);
  printf("dimension %ld\n", dim);
  printf("<Neel|H|Neel> = %.12f\n", creal(hv[neel]));
  for (s = 0; s < dim; s++) {
    v[s] = cos(0.3 * (double)s) + I * sin(0.7 * (double)s);
    hv[s] = 0.0;
    norm += creal(conj(v[s]) * v[s]);
  }
  chain_multiply(&c, v, hv);
  for (s = 0; s < dim; s++) e += conj(v[s]) * hv[s];
  printf("<v|H|v>/<v|v> = %.12f %+.3e i\n", creal(e) / norm, cimag(e) / norm);
  free(v);
  free(hv);
  return fabs(cimag(e) / norm) < 1e-12 ? 0 : 1;
}
