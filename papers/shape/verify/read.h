#pragma once
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <flint/arb_poly.h>
void read(arb_ptr a, long n, char *name, long p) {
  FILE *f = fopen(name, "r");
  if (!f)
    abort();
  for (int i = 0; i < n; i++) {
    if (arb_load_file(a + i, f))
      abort();
    arb_set_round(a + i, a + i, p);
  }
  fclose(f);
}
