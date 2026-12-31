"""The cover of the README: a cartoon, no data (run from the repository root: python3 tools/make_cover.py [--dark])

The cylinder over the wall, in the frame of the cylinder: the wall moves to the left and drags the liquid through the
gap. The streamlines are those of the Newtonian lubrication flow under a cylinder that does not rotate (the stream
function of the paper, with the gap of a circle), equally spaced across the gap at its narrowest point. The polymer
molecules are an illustration, not a computation: the dumbbells of the Oldroyd-B model, short and in any direction far
from the gap, stretched along the streamlines in it, and still stretched a little way downstream, which is the lag that
gives the torque. The lift and the torque are those the liquid exerts on the cylinder; the torque is in the sense of
rolling. Writes assets/cover.png, or assets/cover-dark.png with --dark.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgba
from matplotlib.patches import Circle, FancyArrowPatch, Polygon, Arc

LIGHT = dict(CANVAS='white', FG='black', LIQUID='#9FC4E6', SOLID='white',          # the tint of the film in figure 1 of the paper
             FLOW='darkblue', POLYMER='#D55E00')
DARK = dict(CANVAS='#0d1117', FG='#e6edf3', LIQUID='#12283b', SOLID='#0d1117', FLOW='#56B4E9', POLYMER='#E69F00')

R, H0 = 1.0, 0.30                          # the radius and the gap, in the units of the drawing (the gap is exaggerated)
YC = H0 + R                                # the center of the cylinder
WINDOW = (-1.26, 1.26, -0.17, 0.88)         # of the cover: x from, to; y from, to
gap = lambda x: YC - np.sqrt(np.maximum(R**2 - x**2, 0))          # the lower surface of the cylinder


def psi(x, y):
    """The Newtonian stream function of the paper, with H = h(x)/h0 the gap of the circle; 0 on the wall, -2/3 on the cylinder."""
    H = gap(x)/H0
    e = y/gap(x)
    return -(H*e + 2*(1 - H)*e**2 - (4 - 3*H)*e**3/3)


def draw(ax, dark=False, window=WINDOW):
    """Draw the cartoon in the axes ax, in the light or the dark colors, within the window given."""
    FG, LIQUID, SOLID, FLOW, POLYMER = [(DARK if dark else LIGHT)[k] for k in ('FG', 'LIQUID', 'SOLID', 'FLOW', 'POLYMER')]
    XMIN, XMAX, YMIN, YMAX = window
    ax.set_xlim(XMIN, XMAX); ax.set_ylim(YMIN, YMAX); ax.set_aspect('equal'); ax.axis('off')

    # the liquid, the wall and its hatch, the cylinder
    ax.add_patch(Polygon([[XMIN, 0], [XMAX, 0], [XMAX, YMAX], [XMIN, YMAX]], closed=True, facecolor=LIQUID, edgecolor='none', zorder=0))
    for x0 in np.arange(XMIN - 0.2, XMAX + 0.2, 0.052):
        ax.plot([x0, x0 + 0.062], [0, -0.062], color=FG, linewidth=1.8, solid_capstyle='butt', zorder=1)   # at -45 degrees, as in figure 1 of the paper
    ax.plot([XMIN, XMAX], [0, 0], color=FG, linewidth=5.5, zorder=6)
    ax.add_patch(Circle((0, YC), R, facecolor=SOLID, edgecolor=FG, linewidth=5.5, zorder=5))

    # the streamlines through the gap, equally spaced across it at its narrowest point
    xs = np.linspace(-0.985, 0.985, 1201)
    es = np.linspace(0, 1, 301)
    X, E = np.meshgrid(xs, es)
    Y = E*gap(X)
    through = [float(psi(0.0, f*H0)) for f in (0.14, 0.36, 0.58, 0.80)]
    cs = ax.contour(X, Y, psi(X, Y), levels=sorted(through), colors='none', zorder=2)
    fade = lambda x: np.clip((0.985 - np.abs(x))/0.16, 0, 1)                  # the lines dissolve toward the sides of the cylinder
    lines = {}
    for level, segs in zip(cs.levels, cs.allsegs):
        seg = max(segs, key=len)
        seg = seg[np.argsort(seg[:, 0])]
        lines[round(float(level), 6)] = seg
        pieces = np.stack([seg[:-1], seg[1:]], axis=1)
        ax.add_collection(LineCollection(pieces, colors=[to_rgba(FLOW, a) for a in fade(pieces[:, :, 0].mean(axis=1))], linewidths=3.0,
                                         capstyle='round', zorder=2))
        for x_head in (-0.60, 0.66):                                             # arrowheads: the liquid moves with the wall, to the left
            k = int(np.argmin(np.abs(seg[:, 0] - x_head)))
            ax.annotate('', xy=seg[k - 6], xytext=seg[k + 6], arrowprops=dict(arrowstyle='-|>', color=FLOW, linewidth=0, mutation_scale=26), zorder=3)

    rng = np.random.default_rng(5)
    def dumbbell(center, direction, stretch, color, rest=0.105):
        """A polymer molecule as the dumbbell of the Oldroyd-B model: two beads and a spring, longer and flatter the more it is stretched."""
        direction = direction/np.linalg.norm(direction)
        normal = np.array([-direction[1], direction[0]])
        half, teeth = rest*stretch/2, 5
        t = np.linspace(-1, 1, 2*teeth + 1)
        zig = np.where(np.arange(2*teeth + 1) % 2 == 1, 1.0, 0.0)*np.where(np.arange(2*teeth + 1) % 4 == 1, 1, -1)
        pts = center + np.outer(t*half*0.74, direction) + np.outer(zig*0.030/stretch**0.8, normal)
        ends = center + np.outer([-half, half], direction)
        ax.plot(np.r_[ends[0, 0], pts[:, 0], ends[1, 0]], np.r_[ends[0, 1], pts[:, 1], ends[1, 1]], color=color, linewidth=3.2,
                solid_joinstyle='round', solid_capstyle='round', zorder=4)
        ax.plot(ends[:, 0], ends[:, 1], 'o', color=color, markersize=13, markeredgewidth=0, zorder=4)


    for level, places in [(through[1], (-0.80, -0.36, 0.14, 0.62)), (through[2], (-0.58, -0.10, 0.40))]:
        seg = lines[round(level, 6)]
        for x0 in places:
            k = int(np.argmin(np.abs(seg[:, 0] - x0)))
            tangent = seg[min(k + 3, len(seg) - 1)] - seg[max(k - 3, 0)]
            tangent = tangent/np.linalg.norm(tangent)
            lag = np.exp(-((x0 + 0.16)/0.32)**2)                                # the stretch is largest a little downstream of the gap (to the left)
            turn = (1 - lag)**2*rng.uniform(0.6, 1.0)*rng.choice([-1, 1])       # aligned with the streamline where it is stretched
            direction = np.array([tangent[0]*np.cos(turn) - tangent[1]*np.sin(turn), tangent[0]*np.sin(turn) + tangent[1]*np.cos(turn)])
            dumbbell(seg[k], direction, 1 + 2.2*lag, POLYMER)
    for center, angle in [((-1.12, 0.24), 2.2), ((-1.08, 0.60), 0.5), ((1.10, 0.22), 0.9), ((1.10, 0.62), 2.6)]:   # far from the gap: at rest
        dumbbell(np.array(center), np.array([np.cos(angle), np.sin(angle)]), 1.0, POLYMER)

    # the motion of the wall, the lift and the torque
    arrow = dict(arrowstyle='-|>', mutation_scale=42, linewidth=5.0, shrinkA=0, shrinkB=0)
    label = dict(fontsize=30, va='center', zorder=7)
    ax.add_patch(FancyArrowPatch((0.30, -0.118), (-0.34, -0.118), color=FLOW, zorder=7, **arrow))
    ax.text(0.34, -0.120, 'wall', color=FLOW, ha='left', **label)
    ax.add_patch(FancyArrowPatch((0, 0.48), (0, 0.85), color=FG, zorder=7, **arrow))
    ax.text(-0.06, 0.69, 'lift', color=FG, ha='right', **label)
    # the torque: an arc about the axis of the cylinder (its center is above the picture), in the sense of rolling (clockwise)
    RT, T1, T2 = 0.895, 239, 301
    ax.add_patch(Arc((0, YC), 2*RT, 2*RT, angle=0, theta1=T1 + 2.2, theta2=T2, color=FG, linewidth=5.0, zorder=7))
    tip = np.radians(T1)
    p_tip = np.array([RT*np.cos(tip), YC + RT*np.sin(tip)])
    d_tip = np.array([np.sin(tip), -np.cos(tip)])                              # the clockwise tangent
    ax.add_patch(FancyArrowPatch(p_tip - 0.04*d_tip, p_tip + 0.03*d_tip, color=FG, zorder=7, arrowstyle='-|>', mutation_scale=42, linewidth=0))
    ax.text(0.10, 0.64, 'torque', color=FG, ha='left', **label)


if __name__ == '__main__':
    dark = '--dark' in sys.argv
    XMIN, XMAX, YMIN, YMAX = WINDOW
    canvas = (DARK if dark else LIGHT)['CANVAS']
    fig = plt.figure(figsize=(12, 12*(YMAX - YMIN)/(XMAX - XMIN)), facecolor=canvas)
    draw(fig.add_axes([0, 0, 1, 1]), dark)
    OUT = 'assets/cover' + ('-dark' if dark else '') + '.png'
    fig.savefig(OUT, dpi=150, facecolor=canvas)
    print('wrote', OUT)
