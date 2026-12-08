#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <flint/arb_poly.h>
int main(int argc, char **argv) {
  long N = atol(argv[1]), p = atol(argv[2]);
  arb_ptr z = _arb_vec_init(N + 1);
  arb_zeta_ui_vec(z + 2, 2, N - 1, p);
  printf("zeta %.3f\n", double(clock()) / CLOCKS_PER_SEC);
  fflush(stdout);
  for (int i = 2; i <= N; i++) {
    arb_div_si(z + i, z + i, i % 2 ? i : -i, p);
    arb_mul_2exp_si(z + i, z + i, i);
  }
  auto F = fopen(argv[3], "w");
  for (int i = 0; i <= N; i++) {
    arb_dump_file(F, z + i);
    fprintf(F, "\n");
  }
  fclose(F);
}
