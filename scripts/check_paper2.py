"""Verify the finite moment certificates in the second Quicksort paper.

Python 3.10+, standard library only. Run from the repository root with no
arguments to read the integer witnesses from scripts/check_{roots,signs}.py.
Use --tex PATH to read the two coefficient arrays in the LaTeX source instead.
Only data are extracted. No arithmetic routines from the other scripts run.
"""
import argparse
import ast
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import re


N = 90
S = 1 << 480
M = 1152
ORDERS = (2, 3, 5, 7, 8)
ZERO = (0, 0)


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def literal(path, name):
    """Read one literal assignment without importing or executing the file."""
    for node in ast.parse(path.read_text(encoding="utf-8")).body:
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == name for t in node.targets
        ):
            return ast.literal_eval(node.value)
    raise ValueError(f"{path}: no assignment to {name}")


def script_witnesses(repo):
    folder = repo / "scripts"
    return (literal(folder / "check_roots.py", "WITNESS"),
            literal(folder / "check_signs.py", "P"))


def tex_witnesses(path):
    """Read the two numbered arrays, allowing whitespace and omitted zeros."""
    text = path.read_text(encoding="utf-8")
    begin = text.index(r"\label{sec:certificates}")
    text = text[begin:].split(r"\section{", 1)[0]
    roots = {m: [] for m in ORDERS}
    signs = {}
    for line in text.splitlines():
        row = line.partition("%")[0].strip().split(r"\\", 1)[0]
        fields = [v.strip() for v in row.split("&")]
        if not all(re.fullmatch(r"-?\d+|", s) for s in fields):
            continue
        if len(fields) == 6 and fields[0]:
            for m, value in zip(ORDERS, fields[1:]):
                if value:
                    check(int(fields[0]) == len(roots[m]), "bad root row")
                    roots[m].append(int(value))
        if len(fields) == 4:
            for index, value in (fields[:2], fields[2:]):
                if index:
                    check(int(index) not in signs, "duplicate sign row")
                    signs[int(index)] = int(value)
    check(set(signs) == set(range(45)), "missing sign coefficients")
    return roots, [signs[j] for j in range(45)]


def rational_parts():
    """Solve the diagonal recursion, then invert the raw moment recursion."""
    polynomials = [[1]]
    for h in range(1, N+2):
        row = [0]*(h+1)
        for i, value in enumerate(polynomials[-1]):
            row[i] += h*value
            row[i+1] += 2*value
        polynomials.append(row)
    b = [Q(1), Q(0)]
    exponential = [Q((-1)**j, factorial(j)) for j in range(N+1)]
    for n in range(2, N+1):
        # b_n is temporarily zero on both sides of the identity.
        a = [sum(polynomials[h][h-i]*b[i] for i in range(min(h+1, n)))
             for h in range(n+1)]
        lhs = sum(polynomials[n+1][n-h] *
                  sum(exponential[h-i]*b[i] for i in range(min(h+1, n)))
                  for h in range(n+1))
        rhs = sum(a[i]*a[n-i] for i in range(n+1))
        b.append((rhs-lhs) / ((n-1)*factorial(n)))
    raw = [factorial(i)*b[i] for i in range(N+1)]
    c = [Q(0)]
    for n in range(1, N+1):
        # c_n = (n-1)! lambda_n(B), written in exponential-series units.
        c.append(raw[n]-sum(comb(n-1, i-1)*c[i]*raw[n-i] for i in range(1, n)))
    return c, b, polynomials


def zeta_intervals(c):
    """Outward enclosures of S*kappa_j, using the finite Euler sum."""
    tails = [0]*(M+2)
    for i in range(M, 0, -1):
        tails[i] = tails[i+1]+comb(M, i)
    cumulants = [ZERO, ZERO]
    for j in range(2, N+1):
        total = sum((tails[i] if i % 2 else -tails[i]) // i**j
                    for i in range(1, M+1))
        den = (1 << M)*(1-Q(1, 1 << (j-1)))
        factor = (-2)**j*factorial(j-1)/den
        ends = [S*(c[j]-factor*t) for t in (total, total+M+1)]
        cumulants.append((min(ends)//1, -((-max(ends))//1)))
    return cumulants


# Each tuple represents two integer endpoints. Products double the scale
# until an explicit outward division restores it. All scalar weights are exact.
def total(terms):
    lo = hi = 0
    for a, b in terms:
        lo += a
        hi += b
    return lo, hi


def times(a, interval):
    x, y = interval
    return (a*x, a*y) if a >= 0 else (a*y, a*x)


def product(u, v):
    ends = [a*b for a in u for b in v]
    return min(ends), max(ends)


def divide(interval, d):
    check(d > 0, "division by nonpositive number")
    lo, hi = interval
    return lo//d, -((-hi)//d)


def moment_coefficients(kappa):
    """Rows enclose S times each coefficient of mu_r, including ell=0."""
    rows = [[ZERO]*(N//2+1) for _ in range(N+1)]
    rows[0][0] = S, S
    for r in range(2, N+1):
        for ell in range(1, r//2+1):
            terms = (times(comb(r-1, j-1), product(kappa[j], rows[r-j][ell-1]))
                     for j in range(2, r+1))
            rows[r][ell] = divide(total(terms), S)
    return rows


def root_tests(rows, roots):
    expected = {2: -77662092546066375336684, 3: -540772619462,
                5: -308167, 7: -424}
    upper = [-18572309, -111437587, -60832420, -13910109,
             -1630255, -99359, -2744, -18]
    for b in ORDERS:
        p = roots[b]
        d = len(p)-1
        values = [total(times(x*y, rows[i+j][ell])
                        for i, x in enumerate(p) for j, y in enumerate(p))
                  for ell in range(d+1)]
        shifts = [total(times(comb(d-ell, h)*b**(d-ell-h), values[ell])
                        for ell in range(d-h+1)) for h in range(d+1)]
        if b == 8:
            bounds = [divide(v, S)[1] for v in shifts[:-1]]
            check(shifts[-1] == ZERO and bounds == upper and max(bounds) < 0,
                  "bad shifted coefficients")
            print("m >= 8, upper bounds in powers of m-8:", bounds+[0])
        else:
            bound = divide(shifts[0], S*b**d)[1]
            check(bound == expected[b] and bound < 0, f"bad root test at {b}")
            print(f"m = {b}, degree {d}, square expectation <= {bound}")
    print("Orders 4 and 6 reduce to order 2 by grouping.")


def sign_test(rows, p):
    a = [divide(times(comb(11+r, 11), total(row)), 11**r)
         for r, row in enumerate(rows)]
    h = [ZERO]
    for r in range(1, N+1):
        sub = total(product(h[i], a[r-i]) for i in range(1, r))
        h.append(divide(total((times(r*S, a[r]), times(-1, sub))), S))
    logs = [ZERO]+[divide(h[r], r) for r in range(1, N+1)]
    value = total(times(x*y, logs[i+j+2])
                  for i, x in enumerate(p) for j, y in enumerate(p))
    bounds = divide(value, S)
    check(bounds == (-67275493, -67275492) and bounds[1] < 0, "bad sign test")
    print("n = 11, degree 44, sign-test interval:", list(bounds))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tex", type=Path, help="LaTeX source with the two tables")
    parser.add_argument("--repo", type=Path, default=Path.cwd(),
                        help="repository root for the default witnesses")
    parser.add_argument("--compare", action="store_true",
                        help="also compare all manuscript coefficients with the earlier scripts")
    args = parser.parse_args()
    if args.compare and not args.tex:
        parser.error("--compare requires --tex")
    roots, p = tex_witnesses(args.tex) if args.tex else script_witnesses(args.repo)
    if args.compare:
        check((roots, p) == script_witnesses(args.repo), "witnesses differ from script literals")
    check([len(roots[b]) for b in ORDERS] == [21, 15, 11, 10, 9] and len(p) == 45,
          "wrong polynomial degrees")
    check(all(type(v) is int for row in [*roots.values(), p] for v in row),
          "nonintegral coefficient")
    c, _, _ = rational_parts()
    check(c[2:4] == [7, -19] and
          c[12] == Q(76372354431694636659849988531, 466996528845000000),
          "bad rational cumulant part")
    kappa = zeta_intervals(c)
    check(-860*S < 1000*kappa[12][0] <= 1000*kappa[12][1] < -859*S,
          "bad cumulant sign")
    # Also check the short direct zeta(12) bound given in the paper.
    z = sum(Q(1, i**12) for i in range(1, 101))
    weight = 2**12*factorial(11)
    check(Q(-860, 1000) < c[12]-weight*(z+Q(1, 11*100**11))
          < c[12]-weight*z < Q(-859, 1000), "direct zeta(12) check")
    print(f"Order {N}, grid 2^{S.bit_length()-1}, {M} Euler terms.")
    print(f"c_12 = {c[12]}, -0.860 < kappa_12 < -0.859.")
    rows = moment_coefficients(kappa)
    root_tests(rows, roots)
    sign_test(rows, p)


if __name__ == "__main__":
    main()
