"""GitHub social preview card (run from the repository root: python3 tools/make_social_card.py)

GitHub social preview card, 1280x640: the name of the repository, the title of the paper, the cartoon of the cover.

The drawing is that of tools/make_cover.py, seen through a narrower window. Layout follows GitHub's Repo Card Template:
the text and the labels of the drawing are inside an 80 px safe area on every side. Writes assets/social-card.png.
"""
import matplotlib
matplotlib.use('Agg')   # the macOS backend measures text at 2x on Retina
import matplotlib.pyplot as plt
from make_cover import draw

OUT = 'assets/social-card.png'
INK, GREY = '#111111', '#555555'
ART_LEFT = 600           # the drawing fills the card from here to the right edge
COL_RIGHT = ART_LEFT - 44

fig = plt.figure(figsize=(12.8, 6.4), dpi=100)
fig.patch.set_facecolor('white')


def fit(x, y, text, size, weight='normal', color=INK, family=None, spacing=1.45, va='top'):
    """Draw text, shrinking it until the longest line fits the left column."""
    while True:
        t = fig.text(x/1280, y, text, fontsize=size, fontweight=weight, color=color, family=family, va=va, linespacing=spacing)
        fig.canvas.draw()
        right = t.get_window_extent().x1
        if right <= COL_RIGHT or size <= 18:
            print(f'  {text.splitlines()[0][:28]:30s} {size:.0f} pt, right edge {right:.0f} px')
            return t
        t.remove()
        size -= 1


fit(84, 0.855, 'viscoelastic-\nlubrication', 42, weight='bold', family='DejaVu Sans Mono', spacing=1.2)
fit(84, 0.585, 'Torque and lift on a\ncylinder sliding along\na wall in a\nviscoelastic liquid', 30)
fit(84, 0.135, 'Jupyter  \u00b7  SymPy  \u00b7  SciPy', 26, color=GREY, va='bottom')

# the cartoon: the same drawing as the cover, through a window that keeps the wall arrow and the lift inside the safe area
SCALE = 470                                   # px per unit of the drawing
half = (1280 - ART_LEFT)/2/SCALE
ax = fig.add_axes([ART_LEFT/1280, 0, 1 - ART_LEFT/1280, 1])
draw(ax, dark=False, window=(-half, half, -0.31, -0.31 + 640/SCALE))
fig.savefig(OUT, dpi=100, facecolor='white')
from PIL import Image
Image.open(OUT).convert('RGB').save(OUT, optimize=True)
print('wrote', OUT, Image.open(OUT).size)
