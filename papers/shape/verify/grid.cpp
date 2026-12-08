#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <flint/acb_poly.h>
#include <flint/arb_poly.h>
#include <initializer_list>
#include <omp.h>
#include <tuple>
constexpr int N = 3600;
struct Disk {
  arb_ptr a;
  arb_t A, q, d, M;
  int p;
  void init(const char *name, const char *r, const char *l, const char *shift,
            int logM, int prec) {
    p = prec;
    arb_init(A);
    arb_init(q);
    arb_init(d);
    arb_init(M);
    arb_t x, y;
    arb_init(x);
    arb_init(y);
    arb_set_str(x, r, p);
    arb_set_str(y, l, p);
    arb_set_str(d, shift, p);
    arb_set_si(M, logM);
    arb_exp(M, M, p);
    arb_add(q, x, y, p);
    arb_mul(A, x, y, p);
    arb_mul_2exp_si(A, A, 1);
    arb_div(A, A, q, p);
    arb_sub(x, y, x, p);
    arb_div(q, x, q, p);
    a = _arb_vec_init(N + 1);
    auto f = fopen(name, "r");
    for (int i = 0; i <= N; i++) {
      if (arb_load_file(a + i, f))
        abort();
      arb_set_round(a + i, a + i, p);
    }
    fclose(f);
  }
  void eval(acb_t v, double t, double y) {
    acb_t z, w, u;
    acb_init(z);
    acb_init(w);
    acb_init(u);
    arb_t r, e, b;
    arb_init(r);
    arb_init(e);
    arb_init(b);
    acb_set_d_d(z, t, y);
    acb_mul_arb(u, z, q, p);
    acb_neg(u, u);
    acb_add_arb(u, u, A, p);
    acb_div(w, z, u, p);
    acb_abs(r, w, p);
    arb_one(b);
    arb_sub(b, b, r, p);
    if (!arb_is_positive(b))
      acb_indeterminate(v);
    else {
      arb_pow_ui(e, r, N + 1, p);
      arb_mul(e, e, M, p);
      arb_div(e, e, b, p);
      _arb_poly_evaluate_acb_rectangular(v, a, N + 1, w, p);
      acb_add_error_arb(v, e);
      acb_mul_arb(u, z, d, p);
      acb_neg(u, u);
      acb_exp(u, u, p);
      acb_mul(v, v, u, p);
    }
    arb_clear(r);
    arb_clear(b);
    arb_clear(e);
    acb_clear(z);
    acb_clear(w);
    acb_clear(u);
  }
} D[4];
void row(int j, double t, double h, double Y, int k) {
  char buf[150];
  sprintf(buf, "qgrid/%04d", j);
  auto f = fopen(buf, "w");
  fprintf(f, "%.17g %.17g\n", t, h);
  acb_t v;
  acb_init(v);
  int m = ceil(Y / h) * 8 + 8;
  for (int i = -2; i <= m; i++) {
    double y = i < 0 ? 0 : i * h / 8;
    double s = i < 0 ? t + (i == -2 ? -5 : 5) * h : t;
    int l = k;
    if (i < 0) {
      l = s <= 3 ? 0 : (s <= 4 ? 1 : (s <= 5 ? 2 : 3));
    }
    D[l].eval(v, s, y);
    if (i >= 0 && l < 3 && t >= 2 && acb_rel_accuracy_bits(v) < 45 &&
        t * t + y * y < 46) {
      acb_t b;
      acb_init(b);
      D[3].eval(b, t, y);
      if (acb_rel_accuracy_bits(b) > acb_rel_accuracy_bits(v))
        acb_swap(b, v);
      acb_clear(b);
    }
    acb_set_round(v, v, 110);
    arb_dump_file(f, acb_realref(v));
    fprintf(f, " ");
    arb_dump_file(f, acb_imagref(v));
    fprintf(f, "\n");
  }
  fclose(f);
  acb_clear(v);
  printf("%d %.3f\n", j, t);
  fflush(stdout);
}
int main() {
  D[0].init("d1", "4", "240", "2.8", 28, 310);
  D[1].init("d2", "4.8", "65", "2.35", 50, 300);
  D[2].init("d3", "5.5", "20", "2", 89, 350);
  D[3].init("m3600", "7.5", "7.5", "0", 516, 880);
  arb_t fac;
  arb_init(fac);
  arb_one(fac);
  for (int i = 1; i <= N; i++) {
    arb_mul_ui(fac, fac, 15, 880);
    arb_mul_2exp_si(fac, fac, -1);
    arb_mul(D[3].a + i, D[3].a + i, fac, 880);
  }
  int j = 0;
#pragma omp parallel
#pragma omp single
  for (auto [a, b, h, Y, k] :
       {std::tuple<double, double, double, double, int>{-64, -32, 2, 60, 0},
        {-32, -16, 1, 52, 0},
        {-16, -4, .5, 35, 0},
        {-4, 0, .25, 25, 0},
        {0, 1, .25, 23, 0},
        {1, 2.5, .125, 21, 0},
        {2.5, 3.5, .0625, 16, 0},
        {3.5, 4.5, .0625, 10, 1},
        {4.5, 5, .03125, 6, 2},
        {5, 5.5, .03125, 4, 3},
        {5.5, 6.5, .015625, 3.6, 3}}) {
    for (int r = 0; r < round((b - a) / h); r++) {
      double t = a + (r + .5) * h;
      int idx = j++;
      double H = Y;
      int l = k;
#pragma omp task firstprivate(t, h, idx, H, l)
      row(idx, t, h, H, l);
    }
  }
}
