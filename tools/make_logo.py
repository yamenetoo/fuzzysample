"""Generate the fuzzysample logo (docs/logo/).

The icon shows a probability density F (white curve) and three triangular fuzzy numbers
whose centroids (dots on the axis) are draws from F: the idea behind the package.
Text is converted to vector paths (Inter, SIL Open Font License), so the SVG files render
identically everywhere.

    python tools/make_logo.py          # needs numpy, scipy, matplotlib; cairosvg for PNGs
"""
from pathlib import Path

import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.path import Path as MPath
from matplotlib.textpath import TextPath
from scipy import stats

OUT = Path(__file__).resolve().parents[1] / "docs" / "logo"
FONT_DIR = Path("/usr/share/fonts/opentype/inter")
NAVY, NAVY2 = "#0E2A4A", "#1C4E80"
TEAL, ORANGE, VIOLET = "#2EC4B6", "#FF9F1C", "#8B7CF6"

DEFS = f"""<defs>
  <linearGradient id="bg" x1="0" y1="0" x2="1" y2="1">
    <stop offset="0" stop-color="{NAVY}"/>
    <stop offset="1" stop-color="{NAVY2}"/>
  </linearGradient>
</defs>"""


def text_path(s, font, size, x, y):
    """SVG path data for ``s`` with its baseline at (x, y); returns (d, advance width)."""
    tp = TextPath((0, 0), s, size=size, prop=FontProperties(fname=str(FONT_DIR / font)))
    v, codes, out, i = tp.vertices, tp.codes, [], 0
    pt = lambda k: f"{x + v[k, 0]:.2f},{y - v[k, 1]:.2f}"  # noqa: E731
    while i < len(v):
        c = codes[i]
        if c == MPath.MOVETO:
            out.append("M" + pt(i)); i += 1
        elif c == MPath.LINETO:
            out.append("L" + pt(i)); i += 1
        elif c == MPath.CURVE3:
            out.append(f"Q{pt(i)} {pt(i + 1)}"); i += 2
        elif c == MPath.CURVE4:
            out.append(f"C{pt(i)} {pt(i + 1)} {pt(i + 2)}"); i += 3
        elif c == MPath.CLOSEPOLY:
            out.append("Z"); i += 1
        else:
            i += 1
    return "".join(out), tp.get_extents().x1


def icon_body(background=True):
    base, x0, x1, apex = 194, 30, 226, 96
    xs = np.linspace(x0, x1, 160)
    dens = stats.gamma(4.2).pdf((xs - x0) / (x1 - x0) * 9.5)
    ys = base - dens / dens.max() * 136
    curve = "M" + " L".join(f"{a:.1f},{b:.1f}" for a, b in zip(xs, ys))
    p = xs[np.argmax(dens)]
    tri = [(p - 50, p - 14, p + 30, TEAL), (p - 14, p + 22, p + 70, ORANGE),
           (p + 24, p + 64, p + 112, VIOLET)]
    g = ['<rect width="256" height="256" rx="56" fill="url(#bg)"/>'] if background else []
    for l, a, r, c in tri:
        g.append(f'<path d="M{l:.1f},{base} L{a:.1f},{apex} L{r:.1f},{base} Z" fill="{c}" '
                 f'fill-opacity="0.6" stroke="{c}" stroke-width="3.5" stroke-linejoin="round"/>')
    g.append(f'<path d="{curve}" fill="none" stroke="#FFFFFF" stroke-width="7" '
             'stroke-linecap="round" stroke-linejoin="round"/>')
    g.append(f'<line x1="{x0 - 6}" y1="{base}" x2="{x1 + 4}" y2="{base}" stroke="#FFFFFF" '
             'stroke-width="6" stroke-linecap="round"/>')
    for l, a, r, c in tri:
        g.append(f'<circle cx="{(l + a + r) / 3:.1f}" cy="{base}" r="8.5" fill="{c}" '
                 'stroke="#FFFFFF" stroke-width="3.5"/>')
    return "\n".join(g)


def wordmark(fg, sub):
    x = 296
    d1, w1 = text_path("fuzzy", "Inter-Bold.otf", 108, x, 146)
    d2, w2 = text_path("sample", "Inter-Bold.otf", 108, x + w1 + 2, 146)
    d3, w3 = text_path("random fuzzy numbers from probability laws", "Inter-Medium.otf",
                       30.5, x + 4, 200)
    width = int(max(x + w1 + 2 + w2, x + 4 + w3)) + 16
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} 256" '
            f'width="{width}" height="256">\n{DEFS}\n{icon_body()}\n'
            f'<path d="{d1}" fill="{fg}"/>\n<path d="{d2}" fill="{TEAL}"/>\n'
            f'<path d="{d3}" fill="{sub}"/>\n</svg>\n')


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "icon.svg").write_text('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 256 256" '
                                  f'width="256" height="256">\n{DEFS}\n{icon_body()}\n</svg>\n')
    (OUT / "logo-light.svg").write_text(wordmark(NAVY, "#56657A"))   # for light backgrounds
    (OUT / "logo-dark.svg").write_text(wordmark("#FFFFFF", "#A9B7C6"))  # for dark backgrounds
    try:
        import cairosvg
    except ImportError:
        return
    cairosvg.svg2png(url=str(OUT / "icon.svg"), write_to=str(OUT / "icon.png"), output_width=512)
    for n in ("logo-light", "logo-dark"):
        cairosvg.svg2png(url=str(OUT / f"{n}.svg"), write_to=str(OUT / f"{n}.png"),
                         output_height=512)


if __name__ == "__main__":
    main()
