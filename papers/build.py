"""Build each manuscript from its source-only archive. Run with Python 3.10+."""
from pathlib import Path
import os
import re
import subprocess
import tempfile
import zipfile


HERE = Path(__file__).resolve().parent
OUTPUT = HERE.parent / "output"
PAPERS = ("left-tail", "sign-changes", "convergence-rates", "shape")


def require(test, message):
    if not test:
        raise ValueError(message)


def build(name):
    source = (HERE / name / "main.tex").read_bytes()
    tex = source.decode("utf-8")
    if name == "shape":
        # Resolve only the manuscript's local TeX includes. Hexagon gets one file.
        def inline(match):
            part = (HERE / name / (match.group(1) + ".tex")).read_text()
            return re.sub(r"\\input\{([a-z]+)\}", inline, part).rstrip()
        tex = re.sub(r"\\input\{([a-z]+)\}", inline, tex)
        require(r"\input" not in tex, "unexpanded TeX input")
        source = tex.encode("utf-8")
    refs = re.findall(r"\\bibitem\{([^}]+)\}", tex)
    cites = re.findall(r"\\cite(?:\[[^]]*\])?\{([^}]+)\}", tex)
    used = {key.strip() for group in cites for key in group.split(",")}
    require(len(set(refs)) == len(refs) and set(refs) == used,
            f"{name}: missing, duplicate or unused references: {set(refs) ^ used}")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        archive = tmp / f"quicksort-{name}.zip"
        entry = zipfile.ZipInfo("main.tex", date_time=(2026, 12, 8, 0, 0, 0))
        entry.compress_type = zipfile.ZIP_DEFLATED
        entry.create_system = 3
        entry.external_attr = 0o100644 << 16
        with zipfile.ZipFile(archive, "w") as z:
            z.writestr(entry, source)
        work = tmp / "build"
        with zipfile.ZipFile(archive) as z:
            require(z.namelist() == ["main.tex"] and z.read("main.tex") == source,
                    f"{name}: archive mismatch")
            z.extract("main.tex", work)
        env = dict(os.environ, SOURCE_DATE_EPOCH="1796688000", FORCE_SOURCE_DATE="1", TZ="UTC")
        for _ in range(3):
            run = subprocess.run(
                ["pdflatex", "-no-shell-escape", "-interaction=nonstopmode",
                 "-file-line-error", "-halt-on-error", "main.tex"],
                cwd=work, env=env, capture_output=True, text=True, errors="replace")
            if run.returncode:
                raise RuntimeError(run.stdout[-3000:] + run.stderr)
        log = (work / "main.log").read_text(errors="replace")
        issues = re.findall(r"^.*(?:Warning:|Overfull|Underfull|Missing character:).*$", log, re.M)
        require(not issues, f"{name}: " + "\n".join(issues))
        pdf = work / "main.pdf"
        def poppler(tool, *args):
            return subprocess.check_output([tool, *args, pdf], text=True)
        fonts = poppler("pdffonts").splitlines()[2:]
        require(fonts and all(row.split()[-5] == "yes" for row in fonts),
                f"{name}: unembedded fonts")
        links = {line.split()[-1] for line in poppler("pdfinfo", "-url").splitlines()[1:]}
        targets = set(re.findall(r"\\href\{(https://[^#}]+(?:#page=\d+)?)\}", tex))
        for macro, base in [("doi", "https://doi.org/"), ("arxiv", "https://arxiv.org/abs/")]:
            targets.update(base + x for x in re.findall(r"\\" + macro + r"\{([^}]+)\}", tex))
        require(links == targets, f"{name}: PDF link mismatch: {links ^ targets}")
        text = subprocess.check_output(["pdftotext", pdf, "-"], text=True)
        require("??" not in text and "\ufffd" not in text, f"{name}: PDF text error")
        pages = text.count("\f")
        for folder, path in [("hexagon", archive), ("pdf", pdf)]:
            dest = OUTPUT / folder / (archive.stem + path.suffix)
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(path.read_bytes())
        print(f"{name}: {pages} pages, {len(refs)} entries, {len(links)} distinct links, "
              f"{len(fonts)} embedded fonts, clean log")


if __name__ == "__main__":
    for paper in PAPERS:
        build(paper)
