#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <flint/arb_poly.h>
int main(int argc, char **argv) {
  long N = atol(argv[1]), p = atol(argv[2]);
  arb_ptr b = _arb_vec_init(N + 1), a = _arb_vec_init(N + 1),
          r = _arb_vec_init(N + 2), s = _arb_vec_init(N + 2);
  arb_t x, y, z;
  arb_init(x);
  arb_init(y);
  arb_init(z);
  arb_one(b);
  arb_one(a);
  arb_set_ui(a + 1, 2);
  arb_one(r);
  arb_one(s);
  // r=P_n/n!, s=e^-x P_(n+1)/(n+1)!
  for (int i = 1; i <= N; i++) {
    arb_div_si(s + i, s + i - 1, -i, p);
  }
  for (int n = 1; n <= N; n++) {
    for (int j = n; j >= 1; j--) {
      arb_mul_2exp_si(x, r + j - 1, 1);
      arb_div_si(x, x, n, p);
      arb_add(r + j, r + j, x, p);
    }
    if (n == 1) {
      for (int j = N; j >= 1; j--) {
        arb_mul_2exp_si(x, s + j - 1, 1);
        arb_add(s + j, s + j, x, p);
      }
    }
    for (int j = N; j >= 1; j--) {
      arb_mul_2exp_si(x, s + j - 1, 1);
      arb_div_si(x, x, n + 1, p);
      arb_add(s + j, s + j, x, p);
    }
    if (n == 1)
      continue;
    arb_dot(x, NULL, 0, b, 1, r + n, -1, n, p);
    arb_dot(y, NULL, 0, b, 1, s + n, -1, n, p);
    arb_mul_si(y, y, n + 1, p);
    arb_mul_2exp_si(z, x, 1);
    arb_sub(y, z, y, p);
    // a_j=j![x^j]r_j B
    arb_fac_ui(z, n, p);
    arb_mul(y, y, z, p);
    arb_dot(y, y, 0, a + 1, 1, a + n - 1, -1, n - 1, p);
    arb_div_si(y, y, n - 1, p);
    arb_div(b + n, y, z, p);
    arb_add(x, x, b + n, p);
    arb_mul(a + n, x, z, p);
    if (n % 100 == 0)
      printf("%d %ld %.3f\n", n, arb_rel_accuracy_bits(b + n),
             double(clock()) / CLOCKS_PER_SEC),
          fflush(stdout);
  }
  auto F = fopen(argv[3], "w");
  for (int i = 0; i <= N; i++) {
    arb_dump_file(F, b + i);
    fprintf(F, "\n");
  }
  fclose(F);
}
