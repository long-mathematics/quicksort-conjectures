"""Draw the README figure using the frequency panels of Paper 4, section 6.

Run from the repository root with the verifier dependencies, NumPy and Inkscape.
The calculations here are for illustration and use double precision after the
quadrature setup. They are separate from the proof's interval comparisons.
"""

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
VERIFY = ROOT / "papers/shape/verify"
FIG = ROOT / "output/figures/quicksort-density.svg"


def quadrature(work):
    """Read saved frequency panels or build just the inputs needed for the plot."""
    with tempfile.TemporaryDirectory() as temp:
        if work is None:
            work = Path(temp)

            def run(*cmd):
                subprocess.run(cmd, cwd=work, check=True)

            for name in ("moments", "gamma", "make", "disks"):
                run(
                    "g++",
                    "-O3",
                    "-std=c++17",
                    "-fopenmp",
                    VERIFY / (name + ".cpp"),
                    "-o",
                    name,
                    "-lflint",
                    "-lgmp",
                )
            run("./gamma", "3600", "18000", "g3600")
            run("./moments", "3600", "30000", "b3600")
            run("./make", "3600", "17900", "g3600", "b3600", "m3600")
            run("./disks", "17300", "m3600", "4", "240", "2.8", "d1")
            run(sys.executable, "-B", VERIFY / "panels.py")
        sys.path.insert(0, str(VERIFY))
        sys.dont_write_bytecode = True
        import roots

        previous = Path.cwd()
        try:
            os.chdir(work)
            roots.prepare()
            return np.array(
                [(float(y), float(w.real), float(w.imag)) for y, w in roots.nodes]
            ).T
        finally:
            os.chdir(previous)


def draw(nodes):
    t, a, b = nodes

    def density(u):
        return (a * np.cos(t * u) + b * np.sin(t * u)).sum() / np.pi

    def cdf(u):
        # Integrate the Fourier kernel by the Gil-Pelaez inversion formula.
        return 0.5 - ((b * np.cos(t * u) - a * np.sin(t * u)) / t).sum() / np.pi

    mode = -0.2716355574005139
    left, right = cdf(-1), 1 - cdf(1)
    print(f"Left tail {left:.9f}, right tail {right:.9f}, ratio {right / left:.4f}")
    assert abs(density(mode) - 0.6792368631303285) < 1e-12
    assert 0.0255 < left < 0.0265 and 0.0755 < right < 0.0765
    x = np.linspace(-2, 3, 1001)
    y = np.array([density(u) for u in x])
    blue, orange, ink, muted = "#2162a5", "#b84b13", "#123349", "#435b6d"

    def X(u):
        return 83 + (u + 2) * 190

    def Y(v):
        return 438 - v * 534

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="535" viewBox="0 0 1080 535">',
        "<title>The limiting Quicksort density</title>",
        "<desc>One peak at −0.27164. The mean is zero. The area below −1 is about 2.6% and the area above +1 is about 7.6%.</desc>",
        '<rect width="1080" height="535" fill="#fff"/>',
        '<g font-family="Lato, Arial, sans-serif">',
    ]

    def label(u, v, text, size=19, color=muted, anchor="middle", weight=500):
        svg.append(
            f'<text x="{u}" y="{v}" font-weight="{weight}" font-size="{size}" '
            f'text-anchor="{anchor}" fill="{color}">{text}</text>'
        )

    def path(d, stroke, width, fill="none", dash="none"):
        svg.append(
            f'<path d="{d}" stroke="{stroke}" stroke-width="{width}" '
            f'fill="{fill}" stroke-linejoin="round" stroke-dasharray="{dash}"/>'
        )

    def curve(lo, hi):
        return "M" + " L".join(
            f"{X(u):.2f},{Y(v):.3f}" for u, v in zip(x, y) if lo <= u <= hi
        )

    label(35, 38, "Density", 21, ink, "start", 700)
    for i in range(1, 8):
        h = Y(i / 10)
        path(f"M83 {h}H1033", "#dce5ec", 1.25)
        label(65, h + 6, f"{i / 10:.1f}", 18, muted, "end")
    for lo, hi, fill in [(-2, -1, "#91bde7"), (-1, 1, "#e0f3ef"), (1, 3, "#f6ae79")]:
        path(curve(lo, hi) + f" L{X(hi)} 438 H{X(lo)} Z", "none", 0, fill)
    path("M83 438H1033", "#869aaa", 1.5)
    for i in range(-4, 7):
        u = i / 2
        col = blue if u == -1 else orange if u == 1 else muted
        path(f"M{X(u)} 438v7", col, 1.5)
        label(
            X(u),
            469,
            f"{u:+g}".replace("-", "−") if i else "0",
            19,
            col,
            weight=800 if abs(u) == 1 else 500,
        )
    label(65, 444, "0", 18, muted, "end")
    label(558, 512, "Comparisons per key relative to the mean", 23, ink, weight=700)
    for u, color in [(-1, blue), (1, orange)]:
        path(f"M{X(u)} {Y(density(u))}V438", color, 2.6)
    path(f"M{X(0)} {Y(density(0))}V438", ink, 2, dash="7 6")
    path(curve(-2, 3), "#006b63", 4.8)
    for u, color in [(mode, "#006b63"), (0, ink)]:
        svg.append(
            f'<circle cx="{X(u)}" cy="{Y(density(u))}" r="7" fill="{color}" '
            'stroke="white" stroke-width="2.5"/>'
        )
    path(f"M342 92 L{X(mode) - 9} {Y(density(mode)) + 3}", "#006b63", 1.8)
    label(330, 99, "Mode  −0.27164", 23, "#006b63", "end", 800)
    path(f"M{X(0) + 9} {Y(density(0)) - 4} L525 91", ink, 1.7)
    label(538, 98, "Mean  0", 23, ink, "start", 800)
    path("M182 342 L182 373 L241 424", blue, 1.8)
    label(182, 303, f"{left:.1%}", 32, blue, weight=800)
    label(182, 328, "below −1", 20, blue, weight=700)
    path("M825 342 L825 378 L705 418", orange, 1.8)
    label(825, 303, f"{right:.1%}", 32, orange, weight=800)
    label(825, 328, "above +1", 20, orange, weight=700)
    svg.append("</g></svg>")
    FIG.parent.mkdir(exist_ok=True)
    FIG.write_text("\n".join(svg) + "\n", encoding="utf-8")
    subprocess.run(
        ["inkscape", FIG, "-w", "2160", "-o", FIG.with_suffix(".png")], check=True
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--panels",
        type=Path,
        help="Reuse a verifier work directory containing pan/ and m3600.",
    )
    draw(quadrature(parser.parse_args().panels))
