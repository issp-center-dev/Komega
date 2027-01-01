/*
ISSP Math Library - A library for solving linear systems in materials science
Copyright (C) 2016 Mitsuaki Kawamura

This library is free software; you can redistribute it and/or
modify it under the terms of the GNU Lesser General Public
License as published by the Free Software Foundation; either
version 2.1 of the License, or (at your option) any later version.

This library is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public
License along with this library; if not, write to the Free Software
Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

For more details, See 'COPYING.LESSER' in the root directory of this library.
*/
/* handle_roundtrip.c - driver of handle_roundtrip.F90 (design note "State of the solvers"). */
#include <stdio.h>
void *h_create(int n); double h_sum(void *); void h_destroy(void *);
int main(void) {
  void *a = h_create(3), *b = h_create(1000);
  printf("a: %g  b: %g\n", h_sum(a), h_sum(b));
  h_destroy(a);
  printf("b after destroying a: %g\n", h_sum(b));
  h_destroy(b);
  for (int i = 0; i < 100000; i++) h_destroy(h_create(1000));
  puts("100000 create/destroy cycles done");
  return 0;
}
