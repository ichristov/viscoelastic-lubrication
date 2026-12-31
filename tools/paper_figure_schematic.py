#!/usr/bin/env python3
"""Figure 1 of the paper: the schematic of the cylinder on the incline and of the film, as a TikZ figure.

Writes figures/paper_schematic.tex and compiles it to figures/paper_schematic.pdf (pdflatex, in a scratch folder). The
drawing follows fixed rules: wall 2.00 pt, every arrow 0.85 pt with one Stealth head
(6.4/4.3/1.2), reference lines and streamlines 0.60 pt, hatch 0.75 pt at 2.30 pt and -45 degrees to the wall in a
7.00 pt band, labels 3.00 pt off the tips on the clockwise side, blue for velocities only, forces from a centroid
marker, dimensions with extension or station lines where they are offset, and a color switch whose mono branch is
pure gray.

Only the streamlines of panel (b) are computed here; they are not traced: Psi = int_0^Y V_x,0 dY for the Newtonian film
with the flux Q_0 = -2/3 (notebooks/oldroydb_cylinder_dilute.ipynb, THE NEWTONIAN FLOW AND ITS STREAMLINES), at levels
equally spaced in Psi, that is, in flux. Run from the root of the repository:

    python3 tools/paper_figure_schematic.py            # color
    python3 tools/paper_figure_schematic.py mono       # the grayscale branch, to figures/paper_schematic_mono.pdf

Two choices, also commented in the .tex: the separating streamline is drawn at the datum weight (1.00 pt) with the
streamline dash, so that it differs from the other streamlines by more than hue; the cylinder is left white (its
2.00 pt outline identifies it) so that the labels on it need no knock-out. Needs NumPy, Matplotlib (for the contours
only) and pdflatex with TikZ.
"""
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt

here = 'figures'
os.makedirs(here, exist_ok=True)
MONO = len(sys.argv) > 1 and sys.argv[1] == 'mono'

# ---------------- panel (b): lengths along the wall in units of l, across the gap in units of h0
SX, SY = 31.0, 21.0                     # points per l and per h0
XL, XR, YTOP = -3.15, 3.15, 4.3
Q0 = -2/3


def streamlines(levels):
    """Polylines of psi = level inside the film, in points, from the contours of psi on a fine grid."""
    x = np.linspace(XL, XR, 1261)
    y = np.linspace(0, YTOP, 861)
    X, Y = np.meshgrid(x, y)
    h = 1 + X**2
    psi = -12*(Q0 + h/2)/h**3/2*(Y**3/3 - Y**2*h/2) - (Y - Y**2/(2*h))
    psi = np.ma.masked_where(Y > h, psi)
    fig, ax = plt.subplots()
    contours = ax.contour(X, Y, psi, levels=sorted(levels))
    lines = {}
    for level, segments in zip(contours.levels, contours.allsegs):
        lines[round(float(level), 6)] = [s[::6] if len(s) > 40 else s for s in segments if len(s) > 8]
    plt.close(fig)
    return lines


def plot(points):
    return ' '.join(f'({SX*px:.2f},{SY*py:.2f})' for px, py in points)


through = [Q0*k/5 for k in (1, 2, 3, 4)]          # five equal parts of the flux through the gap
turning = [Q0*k/5 for k in (6, 7, 8, 9)]          # the same spacing beyond the separating streamline
lines = streamlines(through + turning + [Q0])
stream_tex = ''
for level in through + turning:
    for segment in lines[round(level, 6)]:
        stream_tex += f'  \\draw[stream] plot coordinates {{{plot(segment)}}};\n'
for segment in lines[round(Q0, 6)]:
    stream_tex += f'  \\draw[divide] plot coordinates {{{plot(segment)}}};\n'

x1 = np.sqrt(YTOP - 1)                             # where the surface of the cylinder leaves the panel
surface = [(px, 1 + px**2) for px in np.linspace(-x1, x1, 121)]
film = [(XL, 0), (XR, 0), (XR, YTOP)] + [(px, 1 + px**2) for px in np.linspace(x1, -x1, 121)] + [(XL, YTOP)]

TEX = r'''% paper_schematic.tex -- written by tools/paper_figure_schematic.py; do not edit by hand.
% Schematic for the paper on the sliding cylinder.
% Drawn at 10 pt for a 32 pc text width; include it at its natural size, never scaled.
% (a) plate-aligned frame, rotated by the inclination; geometry chosen here, not traced.
% (b) the film in the lubrication variables: 1 l = @@SX@@ pt along the wall, 1 h0 = @@SY@@ pt across the gap; the
%     streamlines are computed from the Newtonian streamfunction at levels equally spaced in flux.
% Two choices: the separating streamline takes the datum weight (1.00 pt) with the streamline dash, so that it
% differs from the other streamlines by more than hue; the cylinder is left white, its 2.00 pt outline identifying it.
\documentclass[10pt,border=2pt]{standalone}

\usepackage{tikz}
\usetikzlibrary{arrows.meta,patterns.meta}

\newif\ifcolour
@@COLOUR@@
\ifcolour
  \definecolor{filmtint}{HTML}{9FC4E6}   % the tint of the liquid
  \definecolor{velocity}{HTML}{0000FF}   % matplotlib 'blue': velocities only
\else
  \definecolor{filmtint}{gray}{0.752}    % its luminance match
  \colorlet{velocity}{black}
\fi

% ---- scale: drawn at its final size ----------------------------------------
\newcommand{\ptbase}{10}
\pgfmathsetmacro{\gs}{\ptbase/10}
\pgfmathsetmacro{\dsz}{\ptbase/10}
\pgfmathsetmacro{\wallw} {2.00*\dsz}     % wall and cylinder: no-slip boundaries
\pgfmathsetmacro{\arrw}  {0.85*\dsz}     % every arrow
\pgfmathsetmacro{\refw}  {0.60*\dsz}     % reference, extension and station lines; streamlines
\pgfmathsetmacro{\datumw}{1.00*\dsz}     % the separating streamline
\pgfmathsetmacro{\hatchw}{0.75*\dsz}
\pgfmathsetmacro{\hdist} {2.30*\dsz}
\pgfmathsetmacro{\sdon}  {3.20*\dsz}     % streamline dash
\pgfmathsetmacro{\sdoff} {2.20*\dsz}
\pgfmathsetmacro{\dotgap}{1.80*\dsz}
\pgfmathsetmacro{\lgap}  {3.0/\gs}       % labels sit 3.0 pt off their tip
\pgfmathsetmacro{\band}  {7.0/\gs}       % hatched band
\pgfmathsetmacro{\halfw} {0.5*\wallw/\gs}
\pgfmathsetmacro{\extgap}{1.2/\gs}
\pgfmathsetmacro{\extrun}{2.0/\gs}

% ---- geometry of (a), plate-aligned: s down the slope, n out of the wall ----
\newcommand{\al}{22}          % inclination, degrees
\newcommand{\sA}{-56}         % ends of the plate
\newcommand{\sB}{80}
\newcommand{\RR}{27}          % radius of the cylinder
\newcommand{\gap}{4.6}        % gap between the centerlines of the two rules, exaggerated
\pgfmathsetmacro{\cn}{\RR+\gap}          % height of the center
\pgfmathsetmacro{\hangle}{-45-\al}       % patterns do not rotate with the scope
\newcommand{\svx}{75}         % station of the vertex of the angle, on the underside of the plate
\pgfmathsetmacro{\hy}{\svx*sin(\al)+\band*cos(\al)}
\pgfmathsetmacro{\vx}{\svx*cos(\al)-\band*sin(\al)}
\newcommand{\thR}{48}         % radius of the arc of the angle
\newcommand{\cmark}{3.6}         % centroid marker

% ---- geometry of (b) --------------------------------------------------------
\newcommand{\bx}{194}         % origin of (b): the point of the wall under the gap
\newcommand{\by}{-18}
\newcommand{\sx}{@@SX@@}
\newcommand{\sy}{@@SY@@}
\pgfmathsetmacro{\xl}{@@XL@@*\sx}
\pgfmathsetmacro{\xr}{@@XR@@*\sx}
\pgfmathsetmacro{\ytop}{@@YTOP@@*\sy}
\newcommand{\arm}{15}         % the x axis beyond the wall, and the y axis above the surface
\pgfmathsetmacro{\xd}{-0.62*\sx}         % station of the h0 dimension
\pgfmathsetmacro{\yd}{-\band-12}         % level of the l dimension and of the wall's velocity

\begin{document}
\begin{tikzpicture}[
    x={\gs pt}, y={\gs pt},
    head/.style   ={-{Stealth[length=6.4*\dsz pt,width=4.3*\dsz pt,inset=1.2*\dsz pt]}},
    dblhead/.style={{Stealth[length=6.4*\dsz pt,width=4.3*\dsz pt,inset=1.2*\dsz pt]}-{Stealth[length=6.4*\dsz pt,
                              width=4.3*\dsz pt,inset=1.2*\dsz pt]}},
    hatch/.style  ={pattern={Lines[angle=#1,distance=\hdist pt,line width=\hatchw pt]}, pattern color=black},
    wall/.style   ={black, line width=\wallw pt},
    vel/.style    ={velocity, line width=\arrw pt, head},
    aux/.style    ={black, line width=\arrw pt, head},
    dimen/.style  ={black, line width=\arrw pt, dblhead},
    ref/.style    ={black, line width=\refw pt},
    station/.style={black, line width=\refw pt, line cap=round, dash pattern=on 0pt off \dotgap pt},
    callout/.style={black, line width=\refw pt, dash pattern=on \sdon pt off \sdoff pt},
    stream/.style ={black, line width=\refw pt, dash pattern=on \sdon pt off \sdoff pt},
    divide/.style ={black, line width=\datumw pt, dash pattern=on \sdon pt off \sdoff pt},
    lbl/.style    ={inner sep=0pt, outer sep=0pt},
  ]

  % =========================================================================
  % (a) the experiment
  % =========================================================================
  % global frame: the horizontal, the angle and gravity
  \draw[ref] ({\vx-\thR-12},-\hy) -- (\vx,-\hy);
  \draw[dimen] ({\vx-\thR},-\hy) arc[start angle=180, end angle={180-\al}, radius=\thR];
  \node[lbl, anchor=east] at ({\vx-\thR-\lgap},{-\hy+8.5}) {$\alpha$};
  \draw[aux] (64,62) -- (64,36);
  \node[lbl, anchor=west] at ({64+\lgap},49) {$g$};

  \begin{scope}[rotate=-\al]
    % the wall
    \fill[hatch=\hangle] (\sA,0) rectangle (\sB,-\band);
    \draw[wall] (\sA,0) -- (\sB,0);
    % the cylinder, white: its outline identifies it
    \draw[wall, fill=white] (0,\cn) circle (\RR);
    % the radius, its head on the inner face of the rule
    \draw[aux] (0,\cn) -- ++(138:{\RR-\halfw});
    \node[lbl, anchor=south west] at ($(0,\cn)+(138:{0.60*\RR})+(48:\lgap)$) {$a$};
    % the forces, one arrow each from the centroid marker; the speed, in the velocity blue
    \draw[aux] (0,\cn) -- ++(90:44);
    \draw[aux] (0,\cn) -- ++(180:46);
    \draw[vel] (0,\cn) -- ++(0:46);
    % the angular velocity, in the sense of rolling
    \draw[vel] ($(0,\cn)+(335:17.5)$) arc[start angle=335, end angle=205, radius=17.5];
    % the centroid marker: the quartered disc
    \fill[white] (0,\cn) circle (\cmark);
    \fill[black] (0,\cn) -- ++(0:\cmark) arc (0:90:\cmark) -- cycle;
    \fill[black] (0,\cn) -- ++(180:\cmark) arc (180:270:\cmark) -- cycle;
    \draw[black, line width=\refw pt] (0,\cn) circle (\cmark);
    % the film, enlarged in (b): a called-out region
    \draw[callout] (-11,-\band-2.5) rectangle (11,8.5);
    \coordinate (boxcorner) at (-11,-\band-2.5);
    \coordinate (tipU) at ($(0,\cn)+(0:46)$);
    \coordinate (tipL) at ($(0,\cn)+(90:44)$);
    \coordinate (tipD) at ($(0,\cn)+(180:46)$);
    \coordinate (omega) at ($(0,\cn)+(270:10.2)$);
  \end{scope}
  \node[lbl, anchor=west] at ($(tipU)+(\lgap,-1.5)$) {$V$};
  \node[lbl, anchor=west] at ($(tipL)+(\lgap,0)$) {$f_L$};
  \node[lbl, anchor=south] at ($(tipD)+(1,\lgap)$) {$f_D$};
  \node[lbl] at (omega) {$\omega$};
  \draw[ref] (boxcorner) -- ++(-9,-13);
  \node[lbl, anchor=north, font=\footnotesize] at ($(boxcorner)+(-9,-13-\lgap)$) {film, (\textit{b})};
  \node[lbl, anchor=base west] at (-58,78.3) {(\textit{a})};

  % =========================================================================
  % (b) the film in the frame of the cylinder
  % =========================================================================
  \begin{scope}[shift={(\bx,\by)}]
    % the liquid: a tint, enclosed by the wall and the cylinder
    \fill[filmtint] @@FILM@@ -- cycle;
    % the Newtonian streamlines, equally spaced in flux; then the separating one
@@STREAM@@
    % the wall, hatched
    \fill[hatch=-45] (\xl,0) rectangle (\xr,-\band);
    \draw[wall] (\xl,0) -- (\xr,0);
    % the surface of the cylinder
    \begin{scope}
      \clip (\xl,-\band) rectangle (\xr,\ytop);
      \draw[wall, line cap=butt] plot coordinates {@@SURFACE@@};
    \end{scope}
    % the x axis: the wall is the axis, continued as a thinner rule
    \draw[aux] (\xr,0) -- ({\xr+\arm},0);
    \node[lbl, anchor=north west] at ({\xr+\arm},-\lgap) {$x$};
    % the y axis, through the narrowest point of the gap
    \draw[aux] (0,\halfw) -- (0,{\sy+\arm+6});
    \node[lbl, anchor=west] at (\lgap,{\sy+\arm+6}) {$y$};
    % the minimum gap: the wall serves as one extension line, the tangent at the lowest point as the other
    %% (the dimension runs between the inner faces of the two rules, not their centerlines)
    \draw[ref] (-\extgap-\halfw,{\sy-\halfw}) -- ({\xd-\extrun},{\sy-\halfw});
    \draw[dimen] (\xd,\halfw) -- (\xd,{\sy-\halfw-0.5*\refw});
    %% the label is on the tint and over streamlines: knocked out with the color of the region
    \node[lbl, anchor=east, fill=filmtint, inner sep=1.5pt] at ({\xd-\lgap+1.5},{0.5*\sy}) {$h_0$};
    % the length of the film: from the narrowest point to where the gap is 2 h0
    \draw[station] (\sx,{2*\sy-\halfw-\extgap}) -- (\sx,{\yd-\extrun});
    \draw[ref] (0,{-\band-\extgap}) -- (0,{\yd-\extrun});
    \draw[dimen] (0,\yd) -- (\sx,\yd);
    \node[lbl, anchor=north] at ({0.5*\sx},{\yd-\lgap}) {$\ell$};
    % the wall moves with velocity -V
    \draw[vel] ({-1.25*\sx},\yd) -- ({-2.45*\sx},\yd);
    \node[lbl, anchor=north] at ({-1.85*\sx},{\yd-\lgap}) {$V$};
    % the surface
    \node[lbl, anchor=base, font=\small] at (0,{3.42*\sy}) {$y=h_0(1+x^2/\ell^2)$};
    \node[lbl, anchor=base west] at (\xl,{\ytop+6}) {(\textit{b})};
  \end{scope}
\end{tikzpicture}
\end{document}
'''
tex = TEX
for key, value in dict(SX=SX, SY=SY, XL=XL, XR=XR, YTOP=YTOP, COLOUR='\\colourfalse' if MONO else '\\colourtrue',
                       FILM=' -- '.join(f'({SX*px:.2f},{SY*py:.2f})' for px, py in film),
                       STREAM=stream_tex.replace('  \\draw', '    \\draw').rstrip('\n'), SURFACE=plot(surface)).items():
    tex = tex.replace(f'@@{key}@@', str(value))
name = 'paper_schematic_mono' if MONO else 'paper_schematic'
with open(os.path.join(here, name + '.tex'), 'w') as f:
    f.write(tex.replace('\\usetikzlibrary{arrows.meta,patterns.meta}', '\\usetikzlibrary{arrows.meta,patterns.meta,calc}'))
scratch = tempfile.mkdtemp()
run = subprocess.run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error', '-output-directory', scratch,
                      os.path.join(here, name + '.tex')], capture_output=True, text=True, stdin=subprocess.DEVNULL)
if run.returncode != 0:
    print(run.stdout[-1800:])
    sys.exit(1)
shutil.copy(os.path.join(scratch, name + '.pdf'), os.path.join(here, name + '.pdf'))
shutil.rmtree(scratch)
print(f'wrote figures/{name}.tex and figures/{name}.pdf')
