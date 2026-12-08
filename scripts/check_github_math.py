"""Compare this checkout's formulas to the typeset public GitHub pages."""

import os
from pathlib import Path
import re
import subprocess
import sys
from time import sleep
from urllib.parse import quote

from playwright.sync_api import Error, sync_playwright


ROOT = Path(__file__).resolve().parents[1]
BASE = "https://github.com/long-mathematics/quicksort-conjectures/blob/main/"
# This repository uses protected inline math and math fences exclusively.
FORMULA = re.compile(r"^```math\n([\s\S]*?)\n```$|\$`([^`\n]+)`\$", re.M)


def normalize(text):
    return " ".join(text.split())


def expected(path):
    text = (ROOT / path).read_text(encoding="utf-8")
    if "$" in FORMULA.sub("", text):
        raise ValueError(f"{path} contains an unrecognized dollar delimiter")
    return [normalize(display or inline) for display, inline in FORMULA.findall(text)]


def read_page(page, path, count):
    response = page.goto(BASE + quote(path), wait_until="domcontentloaded")
    if not response or response.status != 200:
        raise RuntimeError(f"{path} failed to load")
    article = page.locator("article.markdown-body").first
    article.wait_for(state="visible")
    if count:
        page.wait_for_function(
            """() => {
                const nodes = [...document.querySelectorAll('article math-renderer')];
                return nodes.length && nodes.every(n => n.querySelector('math,.flash-error'));
            }""", timeout=15000
        )
    return article.evaluate("""a => {
        const copy = a.cloneNode(true);
        const math = [...copy.querySelectorAll('math-renderer')];
        const errors = copy.querySelectorAll(
            'merror,[data-mjx-error],.flash-error,[mathcolor="red"]'
        ).length;
        const tex = math.map(n => n.querySelector('math')?.getAttribute('data-latex'));
        math.forEach(n => n.remove());
        return {tex, errors, raw: copy.textContent.includes('$')};
    }""")


def check(page, path):
    source = expected(path)
    for attempt in range(3):
        try:
            result = read_page(page, path, len(source))
            break
        except (Error, RuntimeError):
            if attempt == 2:
                raise
            sleep(2 ** attempt)
    rendered = [normalize(item or "") for item in result["tex"]]
    if result["errors"] or result["raw"] or source != rendered:
        print(f"FAIL {path}  expected {len(source)}, found {len(rendered)}, "
              f"errors {result['errors']}, stray delimiters {result['raw']}")
        for i, (src, dst) in enumerate(zip(source, rendered), 1):
            if src != dst:
                print(f"First mismatch at formula {i}\n  source {src}\n  GitHub {dst}")
                break
        return None
    print(f"PASS {path}  {len(source)} formulas", flush=True)
    return len(source)


def main():
    paths = subprocess.check_output(
        ["git", "ls-files", "-z", "--", "*.md"], cwd=ROOT, text=True
    ).strip("\0").split("\0")
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(executable_path=os.getenv("CHROME_BIN"))
        page = browser.new_page(viewport={"width": 1440, "height": 1000})
        results = [check(page, path) for path in paths]
        browser.close()
    if None in results:
        return 1
    print(f"PASS {len(paths)} Markdown files, {sum(results)} formulas")
    return 0


if __name__ == "__main__":
    sys.exit(main())
