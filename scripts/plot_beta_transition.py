"""Illustrate the local beta transition from the verifier's Fourier samples.

The plot uses interpolant midpoints. Only check_beta_transition.py's interval
tests enter the proof. Requires python-flint, fork, Inkscape and optionally Lato.
"""

import subprocess
from argparse import ArgumentParser
from multiprocessing import get_context
from pathlib import Path

import check_beta_transition as proof
from flint import arb as A

FIG = Path(__file__).resolve().parents[1] / "output/figures/beta-transition.svg"


def draw(data):
    coeffs = proof.interpolants(data)
    mid = A("12.0094953987258")
    colors = ["#176584", "#50287c", "#bd4a13"]
    svg = [
        """<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="660" viewBox="0 0 1080 660">
<title>Local loss of log-concavity in the beta split family</title>
<desc>The maximum of log curvature rises through zero near parameter 12.009495398726. The plot covers a short interval around the point of contact.</desc>
<rect width="1080" height="660" fill="#fff"/>
<g font-family="Lato, sans-serif" fill="#162f41">"""
    ]

    def label(x, y, text, size=19, anchor="start", weight=400, color="#162f41"):
        svg.append(
            f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}">{text}</text>'
        )

    def line(x1, y1, x2, y2, color, w=1):
        svg.append(
            f'<path d="M{x1},{y1} L{x2},{y2}" stroke="{color}" stroke-width="{w}"/>'
        )

    label(55, 51, "Where log-concavity breaks", 35, weight=800)
    label(
        55,
        88,
        "Log curvature near the contact point for symmetric beta splits",
        22,
        color="#455c6c",
    )
    for j, name in enumerate(
        ["α = α* − 0.00003", "α = α* ≈ 12.009495399", "α = α* + 0.00003"]
    ):
        x = 99 + 318 * j
        line(x, 133, x + 38, 133, colors[j], 4)
        label(x + 48, 140, name, 20, weight=700, color=colors[j])

    def X(u):
        return 555 + 76 * u

    def Y(v):
        return 268 - 30 * v

    svg.append('<rect x="99" y="178" width="912" height="90" fill="#fff4e8"/>')
    for j in range(-8, 3, 2):
        line(
            99, Y(j), 1011, Y(j), "#466172" if j == 0 else "#d8e2e7", 2 if j == 0 else 1
        )
        label(83, Y(j) + 7, str(j).replace("-", "−"), anchor="end")
    for j in range(-6, 7, 2):
        line(X(j), Y(-8), X(j), Y(-8) + 7, "#466172")
        label(X(j), 540, str(j).replace("-", "−"), anchor="middle")
    label(1000, 206, "Positive curvature", 17, "end", 700, "#9e481d")
    label(
        555,
        581,
        "Distance from contact in the scaled variable Z  (× 10⁻³)",
        21,
        "middle",
        700,
    )
    svg.append('<g transform="translate(33 347) rotate(-90)">')
    label(0, 0, "Log curvature  (× 10⁻⁸)", 20, "middle", 700)
    svg.append("</g>")
    for j, color in enumerate(colors):
        t = (8 * (mid + (j - 1) * A("0.00003")) - 99) / 3
        m = [p(t).mid() for p, _, _, _ in coeffs]
        points = []
        for i in range(-180, 181):
            u = A(i) / 30000
            f, g, h = [
                sum(m[k] * u ** (k - r) / proof.F[k - r] for k in range(r, 9))
                for r in range(3)
            ]
            v = float((h / f - (g / f) ** 2) * 10**8)
            points.append(f"{X(i / 30):.3f},{Y(v):.3f}")
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="4" points="{" ".join(points)}"/>'
        )
    svg.append(
        f'<circle cx="555" cy="268" r="6" stroke="white" stroke-width="2" fill="{colors[1]}"/>'
    )
    label(
        555,
        630,
        "Z = 48 μ X. The curves illustrate a local transition. Global log-concavity below it remains open.",
        18,
        "middle",
        400,
        "#455c6c",
    )
    svg.append("</g></svg>")
    FIG.write_text("\n".join(svg) + "\n")
    subprocess.run(
        [
            "inkscape",
            str(FIG),
            "--export-width=1620",
            "--export-filename=" + str(FIG.with_suffix(".png")),
        ],
        check=True,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=26)
    with get_context("fork").Pool(parser.parse_args().jobs) as pool:
        draw(pool.map(proof.sample, range(proof.count), chunksize=1))
