"""Compare the Quicksort density and tail probabilities at opposite offsets.

Run with the dependencies of plot_density.py, optionally reusing its --panels
directory. These are double-precision illustrations. For the rigorous bounds
on the positive crossings, see check_asymmetry.py and notes/asymmetry.md.
"""

import argparse
import subprocess
from pathlib import Path

import numpy as np
from plot_density import FIG, quadrature

OUTPUT = FIG.with_name("quicksort-asymmetry.svg")
BLUE, ORANGE, TEAL = "#2162a5", "#b84b13", "#006b63"
INK, MUTED, GRID = "#123349", "#435b6d", "#dce5ec"
DENSITY_ZERO, TAIL_ZERO = 1.02742801294, 0.61719622416


def draw(nodes):
    # In the differences, the real part of the characteristic function
    # cancels. Integrating the density difference from t to infinity gives
    # the tail difference, whose derivative is the negative of the first.
    y, _, b = nodes

    def density(t):
        return 2 * np.dot(b, np.sin(y * t)) / np.pi

    def tails(t):
        return 2 * np.dot(b / y, np.cos(y * t)) / np.pi

    assert abs(density(DENSITY_ZERO)) < 1e-10 and abs(tails(TAIL_ZERO)) < 1e-10
    peak = tails(DENSITY_ZERO)
    assert 0.05032 < peak < 0.05034

    def x(t):
        return 103 + 368 * t

    def top(v):
        return 188 - 580 * v

    def bottom(v):
        return 507 - 1220 * v

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="754" viewBox="0 0 1080 754">',
        "<title>Right minus left for the limiting Quicksort distribution</title>",
        (
            "<desc>The density at +t overtakes that at −t near 1.02743. The right tail "
            "overtakes the left near 0.61720. The gap in tail probabilities peaks at "
            "5.03 percentage points at the density crossing.</desc>"
        ),
        '<rect width="1080" height="754" fill="white"/>',
        '<g font-family="Lato, Arial, sans-serif">',
    ]

    def label(u, v, s, size=19, color=MUTED, anchor="middle", weight=500):
        svg.append(
            f'<text x="{u:.2f}" y="{v:.2f}" font-weight="{weight}" font-size="{size}" '
            f'text-anchor="{anchor}" fill="{color}">{s}</text>'
        )

    def path(d, color, width, fill="none", dash="none"):
        svg.append(
            f'<path d="{d}" stroke="{color}" stroke-width="{width}" '
            f'fill="{fill}" stroke-linejoin="round" stroke-dasharray="{dash}"/>'
        )

    def dot(u, v, color):
        svg.append(
            f'<circle cx="{u:.2f}" cy="{v:.2f}" r="7.5" fill="{color}" '
            'stroke="white" stroke-width="2.5"/>'
        )

    label(41, 43, "Quicksort  ·  Right minus left", 30, INK, "start", 800)
    for u, color, s in [
        (548, BLUE, "Negative · left larger"),
        (814, ORANGE, "Positive · right larger"),
    ]:
        path(f"M{u} 35h30", color, 5)
        label(u + 41, 42, s, 20, color, "start", 700)
    path("M41 67H1039", GRID, 1.5)
    label(41, 103, "Density difference", 23, INK, "start", 800)
    label(1023, 103, "f(t) − f(−t)", 22, INK, "end", 600)
    label(41, 403, "Tail probability difference", 23, INK, "start", 800)
    label(1023, 403, "P(Z &gt; t) − P(Z &lt; −t)", 22, INK, "end", 600)

    for scale in (top, bottom):
        for k in range(-3, 2):
            v = k * (0.1 if scale is top else 0.04)
            h = scale(v)
            if k:
                path(f"M103 {h}H1023", GRID, 1.3)
            s = f"{v:+.1f}" if scale is top else f"{v:+.2f}"
            label(84, h + 6, s.replace("-", "−") if k else "0", 18, MUTED, "end")

    a, b0 = x(DENSITY_ZERO), x(TAIL_ZERO)
    path(f"M{a} 188V{bottom(peak)}", TEAL, 1.8, dash="5 5")
    for fun, scale, crossing in [
        (density, top, DENSITY_ZERO),
        (tails, bottom, TAIL_ZERO),
    ]:
        baseline = scale(0)
        for lo, hi, color, fill in [
            (0, crossing, BLUE, "#dcebf9"),
            (crossing, 2.5, ORANGE, "#ffe1cc"),
        ]:
            ts = np.linspace(lo, hi, 1 + round((hi - lo) * 320))
            values = [fun(t) for t in ts]
            if lo == 0:
                assert max(values[1:-1]) < 0
            else:
                assert min(values[1:]) > 0
            curve = "M" + " L".join(
                f"{x(t):.2f},{scale(v):.2f}" for t, v in zip(ts, values)
            )
            path(curve + f" V{baseline} H{x(lo)} Z", "none", 0, fill)
            path(curve, color, 4.5)
        path(f"M103 {baseline}H1023", "#7c91a0", 1.5)
        dot(x(crossing), baseline, TEAL)

    label(a - 56, 158, f"t ≈ {DENSITY_ZERO:.5f}", 23, TEAL, "end", 800)
    path(f"M{a - 46} 153 L{a - 7} 181", TEAL, 1.8)
    label(b0 + 48, 585, f"t ≈ {TAIL_ZERO:.5f}", 23, TEAL, "start", 800)
    path(f"M{b0 + 38} 577 L{b0 + 5} 515", TEAL, 1.8)
    dot(a, bottom(peak), ORANGE)
    path(f"M{a + 9} {bottom(peak) - 2} L{a + 62} 431 H{a + 96}", ORANGE, 1.8)
    label(
        a + 107,
        438,
        f"Maximum  +{peak * 100:.2f} percentage points",
        20,
        ORANGE,
        "start",
        700,
    )
    for i in range(6):
        t = i / 2
        path(f"M{x(t)} {bottom(-0.12)}v7", MUTED, 1.5)
        label(x(t), 685, f"{t:g}", 19)
    label(
        563, 730, "Distance t from the mean (comparisons per key)", 23, INK, weight=700
    )
    svg.append("</g></svg>")
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text("\n".join(svg) + "\n", encoding="utf-8")
    subprocess.run(
        ["inkscape", OUTPUT, "-w", "2160", "-o", OUTPUT.with_suffix(".png")], check=True
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--panels", type=Path, help="Reuse the verifier's pan/ and m3600 directory."
    )
    draw(quadrature(parser.parse_args().panels))
