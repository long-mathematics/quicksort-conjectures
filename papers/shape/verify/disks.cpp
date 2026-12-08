#include "read.h"
int main(int argc, char **argv) {
  long n = 3600, p = atol(argv[1]);
  flint_set_num_threads(2);
  arb_ptr a = _arb_vec_init(n + 1), b = _arb_vec_init(n + 1),
          c = _arb_vec_init(n + 1);
  read(a, n + 1, argv[2], p);
  arb_t x, y, z, A, q;
  arb_init(x);
  arb_init(y);
  arb_init(z);
  arb_init(A);
  arb_init(q);
  arb_set_str(x, argv[3], p);
  arb_set_str(y, argv[4], p);
  arb_set_str(z, argv[5], p);
  arb_add(q, x, y, p);
  arb_mul(A, x, y, p);
  arb_mul_2exp_si(A, A, 1);
  arb_div(A, A, q, p);
  arb_sub(x, y, x, p);
  arb_div(q, x, q, p);
  arb_neg(q, q);
  arb_one(b);
  for (long j = 1; j <= n; j++) {
    arb_mul(b + j, b + j - 1, z, p);
    arb_div_si(b + j, b + j, j, p);
  }
  _arb_poly_mullow(c, a, n + 1, b, n + 1, n + 1, p);
  // c[k] A^k/(k-1)! convolved with (-q)^k/k!
  arb_one(x);
  arb_one(b);
  arb_zero(c);
  for (long j = 1; j <= n; j++) {
    arb_mul(x, x, A, p);
    if (j > 1)
      arb_div_si(x, x, j - 1, p);
    arb_mul(c + j, c + j, x, p);
    arb_mul(b + j, b + j - 1, q, p);
    arb_div_si(b + j, b + j, j, p);
  }
  for (long j = 0; j <= n; j++) {

    arb_mul_2exp_si(c + j, c + j, 10 * j);
    arb_mul_2exp_si(b + j, b + j, 10 * j);
  }
  p = 6900;
  for (int j = 0; j <= n; j++) {
    arb_set_round(c + j, c + j, p);
    arb_set_round(b + j, b + j, p);
  }
  _arb_poly_mullow(a, c, n + 1, b, n + 1, n + 1, p);
  arb_one(a);
  auto F = fopen(argv[6], "w");
  for (int i = 0; i <= n; i++) {
    if (i) {
      arb_fac_ui(x, i - 1, p);
      arb_mul(a + i, a + i, x, p);
      arb_mul_2exp_si(a + i, a + i, -10 * i);
    }
    arb_set_round(a + i, a + i, 512);
    arb_dump_file(F, a + i);
    fprintf(F, "\n");
    if (i % 500 == 0 || i == n)
      printf("%d %ld %.3g\n", i, arb_rel_accuracy_bits(a + i),
             arf_get_d(arb_midref(a + i), ARF_RND_NEAR));
  }
  fclose(F);
}
