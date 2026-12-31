"""Choose the homepage hero figure.

    python3 figure/set-hero.py schematic
    python3 figure/set-hero.py data

Copies the chosen drawing and its caption into index.html, between the
hero-figure markers. The SVG has to sit inside the page, not in an <img>, so
that it follows the theme colours in light and dark. Run this again after
regenerating either figure.
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
FIG = ROOT / "assets" / "figure"

CAPTIONS = {
    # Proposed wording, not yet approved by Sam.
    "schematic": (
        "Schematic, not data. (a) Genetic variation, development, cell identity and "
        "environment all act on DNA methylation. (b) A regulatory variant several "
        "kilobases from a CpG island can set the state of that island through chromatin "
        "looping. (c) The task is then to partition the variation observed at a site "
        "between genetics, cell-type composition, environment and development, and to "
        "say how much remains unexplained."),
    # Sam's caption from round 6 of the copy.
    "data": (
        "Model data of one part of the work. Epigenome-wide scans identify "
        "differentially methylated regions, and testing nearby genetic variants for "
        "association with methylation puts the lead mQTL several kilobases away, acting "
        "on the CpG at the centre of the change from a distance. This begins the process "
        "of partitioning variance between genetics, cell-type composition, environment "
        "and development."),
}


def svg(name):
    text = (FIG / name).read_text(encoding="utf-8")
    return text[text.index("<svg"):].strip()


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in CAPTIONS:
        sys.exit(__doc__)
    choice = sys.argv[1]
    if choice == "schematic":
        art = ('<div class="fig-wide">\n%s\n</div>\n<div class="fig-narrow">\n%s\n</div>'
               % (svg("landing-schematic.svg"), svg("landing-schematic-narrow.svg")))
    else:
        art = ('<div class="fig-scroll" tabindex="0" role="group" aria-label="Figure">\n%s\n</div>'
               % svg("landing-figure.svg"))
    block = ("<!-- hero-figure:start -->\n<figure class=\"hero-figure\">\n%s\n"
             "<figcaption>%s</figcaption>\n</figure>\n<!-- hero-figure:end -->"
             % (art, CAPTIONS[choice]))
    page = ROOT / "index.html"
    html = page.read_text(encoding="utf-8")
    new, n = re.subn(r"<!-- hero-figure:start -->.*?<!-- hero-figure:end -->",
                     lambda _: block, html, flags=re.S)
    if n != 1:
        sys.exit("Expected one pair of hero-figure markers in index.html, found %d." % n)
    page.write_text(new, encoding="utf-8")
    print("Hero figure set to:", choice)


if __name__ == "__main__":
    main()
