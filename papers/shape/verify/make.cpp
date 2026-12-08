#include "read.h"
int main(int argc, char **argv) {
  long N = atol(argv[1]), p = atol(argv[2]);
  flint_set_num_threads(6);
  arb_ptr z = _arb_vec_init(N + 1), b = _arb_vec_init(N + 1),
          c = _arb_vec_init(N + 1);
  read(z, N + 1, argv[3], p);
  read(b, N + 1, argv[4], p);
  _arb_poly_exp_series(c, z, N + 1, N + 1, p);
  printf("exp %.3f\n", double(clock()) / CLOCKS_PER_SEC);
  fflush(stdout);
  _arb_poly_mullow(z, b, N + 1, c, N + 1, N + 1, p);
  auto F = fopen(argv[5], "w");
  for (int i = 0; i <= N; i++) {
    arb_dump_file(F, z + i);
    fprintf(F, "\n");
    if (i % 100 == 0)
      printf("%d %ld %.3g\n", i, arb_rel_accuracy_bits(z + i),
             arf_get_d(arb_midref(z + i), ARF_RND_NEAR));
  }
  fclose(F);
}
