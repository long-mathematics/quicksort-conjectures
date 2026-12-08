from central import *
from math import factorial


def checkrow(j):
    t, h, r, m, T, e, E, x = interpolate(j)
    B = box(e)
    ee = C(B, B)
    ps = [
        [
            p,
            p.derivative(),
            p.derivative().derivative(),
            p.derivative().derivative().derivative(),
        ]
        for p in T
    ]
    de = [
        C(box(E * factorial(k) / A(".18") ** k), box(E * factorial(k) / A(".18") ** k))
        for k in range(4)
    ]

    def deriv(i, z, k=2):
        v = [ps[i][l](z) + de[l] for l in range(k + 1)]
        a = v[1] / v[0]
        if k == 1:
            return a.real / h
        b = v[2] / v[0] - a * a
        if k == 2:
            return b.real / h**2
        return (v[3] / v[0] - 3 * a * b - a**3).real / h**3

    def var(a, b, n):
        d = A((a + b) / 2, (b - a) / 2)
        S = -t - h * d
        v = deriv(0, C(d))
        z = S * v
        ok = True
        if t < 0:
            ok = (
                z < A(".583")
                and (t > -16 or (z > A(".522") and z < A(".552")))
                and (t > -26 or z < A(".583") - A("1.15") / S)
            )
        if t >= 3:
            M = (-S).exp() * 2 / (-S)
            mu = m + deriv(0, C(d), 1)
            ok = mu > M + 2 * S - 4 and mu < M + 2 * S + 1
            if t > 5.5:
                ok = ok and mu > A(".84") * M
        if ok:
            return
        if n > 14:
            raise ValueError("var", j, S, z, v)
        var(a, (a + b) / 2, n + 1)
        var((a + b) / 2, b, n + 1)

    var(-0.5, 0.5, 0)

    def run(i, a, b, l, u, n):
        d = A((a + b) / 2, (b - a) / 2)
        s = -(t + h * d)
        z = C(d, A((l + u) / 2, (u - l) / 2))
        y = (i + z.imag) * h
        left = t < -16 and (i + l) * h <= 0.8401 * (-t - a * h)
        high = t >= 0 and (i + u) * h >= Y(2 * (t + b * h))
        H = 42 + 19 * s if t < 0 else A(42)
        if high:
            D0 = min(
                D[max(0, int(128 * (t + a * h))) : max(0, ceil(128 * (t + b * h)))]
            )
        else:
            D0 = A(1)
        isR = t > 5.5 and (i + l) * h < 1.875
        M = 2 * (-s).exp() / (-s) if isR else None
        if i == 0:
            v = deriv(0, z)
            ok = v > 10 / H
            if left:
                ok = (
                    ok
                    and v * s > A(".462")
                    and v * s < A(".564")
                    and abs(deriv(0, z, 3) * s * s) < A(".60")
                )
            if isR:
                v3 = (ps[0][1](z) + de[1]) / (T[0](z) + ee)
                ok = (
                    ok
                    and v > A(".6") * M
                    and abs(((ps[0][2](z) + de[2]) / (T[0](z) + ee) - v3 * v3) / h**2)
                    < A("1.2") * M
                )
            if ok:
                return
        else:
            p = (T[i](z) + ee) / (T[0](d).real + B)
            L = abs(p)
            ok = L * (1 + y * y / H) ** 5 < D0
            if isR and ok:
                bq = M * y * y
                HH = (-A(".3") * bq.min(A(36))).exp() * (36 / bq.max(A(36))) ** 2
                DD = (ps[i][1](z) + de[1]) / h / (T[0](d).real + B) - deriv(
                    0, C(d), 1
                ) * p
                ok = L < HH and abs(DD) < A("1.2") * M * y * HH
            if left and ok:
                d0 = d.mid()
                y0 = y.mid()
                z0 = C(d0, z.imag.mid())
                q = T[i](z) + ee
                f = (ps[i][1](z) + de[1]) / q
                arg = (
                    ((T[i](z0) + ee) * C(0, -y0 * deriv(0, C(d0), 1)).exp()).arg()
                    + (d - d0) * (f.imag - h * y * deriv(0, C(d)))
                    + (y - y0) * (f.real / h - deriv(0, C(d), 1))
                )
                ok = (
                    L < (-A(".231") * y * y / s).exp()
                    and L > (-A(".282") * y * y / s).exp()
                    and abs(arg) < A(".1") * y**3 / s**2
                )
            if ok:
                return
        if n >= 26:
            raise ValueError(
                "cf",
                j,
                i,
                s,
                y,
                left,
                high,
                (L, D0, abs(p) * (1 + y * y / H) ** 5) if i else v,
                (arg if "arg" in locals() else None),
            )
        if b - a > u - l:
            c = (a + b) / 2
            run(i, a, c, l, u, n + 1)
            run(i, c, b, l, u, n + 1)
        else:
            c = (l + u) / 2
            run(i, a, b, l, c, n + 1)
            run(i, a, b, c, u, n + 1)

    y = taumax(t, h)
    if t < 0:
        y = max(24, ceil(0.8401 * (-t + h * 0.5))) if t < -16 else 24
    try:
        for i in range(len(T)):
            if (i - 0.5) * h >= y:
                break
            run(i, -0.5, 0.5, 0 if i == 0 else -0.5, min(0.5, y / h - i), 0)
        assert (len(T) - 0.5) * h >= y
    except Exception as exc:
        return j, str(exc)
    return j, "ok"


if __name__ == "__main__":
    with Pool(20) as p:
        for z in p.imap_unordered(checkrow, range(216)):
            assert z[1] == "ok", z
        assert len(D) == 832
        print("All 216 rectangles passed the transform bounds.")
