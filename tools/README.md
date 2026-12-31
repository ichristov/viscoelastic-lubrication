# The scripts, the long runs and the data

The notebook [`oldroydb_cylinder_series`](../notebooks/oldroydb_cylinder_series.ipynb) expands the lubrication flow of
the Oldroyd-B model under a cylinder sliding along a wall in powers of the Deborah number, for a cylinder held at rest
and for one free to rotate. The notebook itself runs in about nine minutes on a laptop (of which
about three are the check by the reciprocal theorem), but some computations take hours, so they are done by the scripts here and their output is
recorded in the notebook cells that use it, since a Colab session pulls the notebook alone.

The checks of that notebook are in [`oldroydb_cylinder_series_checks`](../notebooks/oldroydb_cylinder_series_checks.ipynb):
the rotating cylinder of Jeffrey & Onishi (1981), the stresses of Tanner (1966), the channel of Boyko & Stone (2022) and
Housiadas & Beris (2023, 2024), the second implementation, and the Borel-Pade summation on series with known sums (about seven
minutes on a laptop).

## The series to order 13

```bash
python3 tools/oldroydb_cylinder_series_runs.py
```

It needs only [SymPy](https://www.sympy.org) and takes about an hour on a laptop. It runs, in order:

1. the general-purpose engine of the notebook at order 4, for the held and the free cylinder (about ten minutes and half
   an hour), whose coefficients the notebook compares with the fast engine;
2. the fast engine of the notebook to order 13, held and free (a few minutes);
3. the second implementation of `oldroydb_cylinder_series_checks`, which shares no code with either engine, at c = 1/13, 2/13, ..., 13/13 to
   order 13, held and free, compared exactly with the fast engine (about half an hour). The coefficients of order n >= 2
   are polynomials in c of degree at most n - 1 with no constant term, and those of order 1 are proportional to c, so
   these thirteen values determine them.

The engine code in the script is copied from the notebook, cell by cell, so that the script runs on its own. It writes
[`oldroydb_cylinder_series_coefficients.csv`](oldroydb_cylinder_series_coefficients.csv): every nonzero coefficient
through order 13, as a polynomial in c, with q_n and w_n as they are and L_n, D_n and T_n divided by pi. The CSV file is
the archival copy; the notebook's own checks are run against the values written inline in it.

## The dilute limit to order 60

```bash
python3 tools/oldroydb_cylinder_dilute_runs.py
```

At first order in c the polymer stress is computed on the Newtonian flow alone, which makes high orders cheap. The script
runs the two implementations of this limit, the fast engine of the notebook and the second implementation of
`oldroydb_cylinder_series_checks`, to order 60, held
and free, and compares them exactly at every order and with the terms linear in c of the CSV file above at orders 1 to 13
(about seven minutes; needs only SymPy). It writes
[`oldroydb_cylinder_dilute_coefficients.csv`](oldroydb_cylinder_dilute_coefficients.csv): the coefficient of c of every
nonzero q_n, w_n, L_n/pi, D_n/pi and T_n/pi, n = 1, ..., 60. The notebook records those of the lift, the drag and the
surface speed inline.

## The published data of Oratis et al. (2025)

```bash
python3 tools/digitize_oratis_fig3.py path/to/Oratis_2025_EPL_149_63002.pdf
python3 tools/digitize_oratis_supp_fig1.py path/to/Oratis_2025_EPL_149_63002.pdf
```

The two scripts read the data of A. T. Oratis _et al._, _EPL_ **149** (2025) 63002: Fig. 3(a) and 3(b) (U against the
Stokes speed U_St and against their prediction U_th, every cylinder), and Fig. 1 of the Supplementary information,
which is appended to the article's PDF (the shear stress and the first normal-stress difference against the shear
rate). **The article's PDF is not redistributed here**; it is open access at
[doi:10.1209/0295-5075/adbcd2](https://doi.org/10.1209/0295-5075/adbcd2), and its path is passed to each script.

These figures are vector graphics, so no pixel is read. Each page is converted to SVG by `pdftocairo`, and every
marker is a path whose vertices are given exactly: a point is the center of its marker, its series is its fill
color (matched to the legend), and in Fig. 3 its shape is read from the vertices as well. The axes are calibrated
on the exact positions of the major ticks, and checked on the minor ticks of the logarithmic axes, by a linear
fit (of the logarithm on logarithmic axes); the largest deviation is written into each CSV header: in data units,
$1.0\times10^{-3}$ in Supplementary Fig. 1(a), whose linear axes have no minor ticks to check; in decades,
$6.2\times10^{-5}$ in Fig. 3(a), $1.2\times10^{-4}$ in Fig. 3(b) and $4.5\times10^{-5}$ in Supplementary Fig. 1(b). The
error of a reading is therefore not the reading but the plotting program's placement of the marker. With the option
`--overlay DIR`, each script also renders the page at 600 dpi with `pdftoppm` and draws the points read over it,
one image per panel in `DIR`, as a visual check; keep `DIR` outside the repository.

The CSV files are the archival copy of the readings. Needs `pdftocairo` and `pdftoppm` (poppler) and NumPy, and
Pillow for `--overlay`. Poppler and Pillow are not in `environment.yml` or `requirements.txt`, which cover the
notebooks; install them separately to rerun these scripts.

## The finite-c series to order 40

```bash
python3 tools/oldroydb_cylinder_finite_c_runs.py run 1/10 fast DIR      # and b2; c = 1/10, 1/5, 3/10, 2/5
python3 tools/oldroydb_cylinder_finite_c_runs.py compare DIR
```

At a fixed rational c the coefficients are rational numbers, not polynomials in c. Two implementations that share no code
compute them for the torque-free cylinder to order 40: the second implementation of `oldroydb_cylinder_series_checks`, and
the fast engine of the notebook with
its generator c rebound to the constant. Each (c, implementation) is one job, so the eight jobs can run in parallel; the
cost grows as about the sixth power of the order, and the jobs took 5.4 to 8.7 hours each with all eight running on a
laptop. `compare` requires the two to agree exactly at every order and every c, checks orders 0 to 13 against
[`oldroydb_cylinder_series_coefficients.csv`](oldroydb_cylinder_series_coefficients.csv) at that c, and writes
[`oldroydb_cylinder_finite_c_coefficients.csv`](oldroydb_cylinder_finite_c_coefficients.csv): q_n and w_n as they are,
L_n, D_n and T_n divided by pi.

## The dilute benchmark

```bash
python3 tools/oldroydb_cylinder_dilute_benchmark.py
python3 tools/oldroydb_cylinder_dilute_checks.py
```

The notebook [`oldroydb_cylinder_dilute`](../notebooks/oldroydb_cylinder_dilute.ipynb) computes the lift, drag, flux,
torque and surface speed of the cylinder at first order in c for any De, by integrating the polymer stress along the
streamlines of the Newtonian flow; its code is copied here, cell by cell. The first script runs it for twenty values of De
from 0.02 to 10, each with the domain cut at |x| = 40, 80 and 160, with 1.5 times as many streamlines, and at three values
of De with a tighter tolerance, so that the convergence is part of the record (about 70 minutes), and writes
[`oldroydb_cylinder_dilute_benchmark.csv`](oldroydb_cylinder_dilute_benchmark.csv). The second runs two other stresses at
which the streamlines enter the domain, at De = 1, 5 and 10, and the lift near the De at which it changes sign, in four
configurations (about twenty minutes), and writes [`oldroydb_cylinder_dilute_checks.csv`](oldroydb_cylinder_dilute_checks.csv).
The notebook records both inline and runs one value of De itself. Needs NumPy, SciPy and SymPy.

The checks of that notebook (the weights of its force integrals, exactly; the limit of small De; the contraction of Boyko,
Hinch & Stone (2024); positive definiteness; the stress as an integral over the past) are in the notebook
[`oldroydb_cylinder_dilute_checks`](../notebooks/oldroydb_cylinder_dilute_checks.ipynb), which is not the second script
above: that script's output is recorded in `oldroydb_cylinder_dilute` itself. The committed runs took 199 s and 55 s.

## The range of the first-order result

```bash
python3 tools/oldroydb_cylinder_dilute_first_order.py
```

Finds, with the benchmark of [`oldroydb_cylinder_dilute`](../notebooks/oldroydb_cylinder_dilute.ipynb) (code copied cell by
cell, X = 80, the base numbers of streamlines), the De at which the lift, drag correction and surface speed of the free
cylinder at first order in c, each over the first term of its series, fall to 0.9, by Brent's method to 1e-4 in De (about
twenty minutes), and writes [`oldroydb_cylinder_dilute_first_order.csv`](oldroydb_cylinder_dilute_first_order.csv). The
notebook [`oratis_2025_cylinder_incline`](../notebooks/oratis_2025_cylinder_incline.ipynb) records the result inline. Needs
NumPy, SciPy and SymPy.

## Figures of the paper

```bash
python3 tools/paper_figure_schematic.py
python3 tools/paper_figure_dilute.py
python3 tools/paper_figure_growth.py
python3 tools/paper_figure_data.py
```

The four figures of the paper, written to [`figures/`](../figures/) as `paper_schematic.pdf` (with its TikZ source,
`paper_schematic.tex`), `paper_dilute.pdf`, `paper_growth.pdf` and `paper_data.pdf`. The first draws the cylinder on the
incline and the film, with the streamlines of the Newtonian flow computed, not traced; it needs pdflatex with TikZ. The
other three read the committed CSVs of this folder and draw in the style of the paper (Computer Modern, ticks inside on
all four sides); the code they share with the notebooks is copied from them. In the paper c is written beta-tilde. The
two PNG files in [`figures/`](../figures/) are written by the notebooks `oldroydb_cylinder_dilute` and
`oratis_2025_cylinder_incline`.
- `paper_figure_dilute.py` plots the lift and the surface speed over their first terms, and the change of the drag
  (D - D0)/(pi c) itself, at first order in c against De: the benchmark with a spline through it, the first term, and,
  in an inset over 0 <= De <= 1, the first two terms, the Borel-Pade sum of the series at c = 2/5 and, for the lift
  and the surface speed, a bar where the first term is 10 percent off. The main panels mark the zero of the lift, the De up to which the first-order-in-c
  result may be applied at c = 0.3, and the range of De0 of the sliding experiments, which is recorded from
  [`oratis_2025_cylinder_incline`](../notebooks/oratis_2025_cylinder_incline.ipynb). Its Borel-Pade functions are copied
  from the notebooks (about ten seconds).
- `paper_figure_growth.py` plots, for the lift, the drag and the surface speed at first order in c, the ratio of
  successive coefficients as -Theta^2 a_(n+2)/[a_n (n + 2)^2], where Theta = 1.4578 is the smallest time a fluid element
  of the Newtonian flow takes between the zeros of the gap, X = -i and X = +i; the prediction is 1. The inset shows that time
  on each streamline. The two functions that compute it are copied from THE STRESS AS AN INTEGRAL OVER THE PAST of
  [`oldroydb_cylinder_dilute`](../notebooks/oldroydb_cylinder_dilute.ipynb).
- `paper_figure_data.py` plots the master curve of the experiments with the first-order-in-c curves within their range,
  the line of the second-order fluid model (dotted within its range, dashed gray beyond), and Upsilon = K De0^(-1/2)
  through the steel and brass points, all with the viscosity and psi1 that Fig. 3 of the article was plotted with, the
  notebook's primary choice. It copies the cells of
  [`oratis_2025_cylinder_incline`](../notebooks/oratis_2025_cylinder_incline.ipynb) that it needs, one by one; the cells
  that record data inline read the CSVs instead (a few seconds). That notebook runs in ten seconds (9 s for the
  committed run).

Needs NumPy, SciPy, SymPy, mpmath and Matplotlib.

## The cover

```bash
python3 tools/make_cover.py            # and with --dark
python3 tools/make_social_card.py
```

Draws the cover of the README, [`assets/cover.png`](../assets/cover.png), and with `--dark` the one shown on a dark
page, [`assets/cover-dark.png`](../assets/cover-dark.png). It is a cartoon, not a result: the streamlines are those of
the Newtonian flow under a cylinder that does not rotate, with the gap exaggerated, and the polymer molecules are an
illustration. The second script draws the card that GitHub shows where the repository is linked,
[`assets/social-card.png`](../assets/social-card.png), with the same drawing, which it takes from the first. Needs NumPy
and Matplotlib; the second script also needs [Pillow](https://python-pillow.org).

## Consistency of the notebooks

```bash
python3 tools/notebook_consistency.py
```

Compares every function or class defined in more than one place (the notebooks and the scripts here) by the SHA-256
of its source; every value a notebook records inline with the CSV it was recorded from (among them the coefficients
of order 4 from the general-purpose engine and of orders 10 to 13 in `oldroydb_cylinder_series`, and the series to
order 8 in `oldroydb_cylinder_dilute_checks`); and the numbers one notebook, or a figure script, takes from another notebook's
printed output, such as the De at which the lift changes sign, which `oratis_2025_cylinder_incline` takes from
`oldroydb_cylinder_dilute`, and the range of De0 of the experiments in `paper_figure_dilute.py`. Needs SymPy.

## Internal checks

The notebooks `oldroydb_cylinder_series`, `oldroydb_cylinder_dilute` and `oratis_2025_cylinder_incline` have one
`assert` each, their regression guard; their other checks print their result. The scripts here keep their `assert`
statements, so the engine and benchmark functions copied into them differ from the notebook cells in those lines only.

## The scripts and their runs

The scripts that wrote the CSV files are as they were run, except for docstrings and comments, and for two things:
- In `oldroydb_cylinder_series_runs.py`, `oldroydb_cylinder_dilute_runs.py` and `oldroydb_cylinder_finite_c_runs.py`,
  `line_integral` converts the value of `moment` to the rational type of SymPy before it multiplies, so that they also
  run where SymPy has no gmpy2. The runs used gmpy2, and the values are the same.
- `oldroydb_cylinder_dilute_benchmark.py` has an optional `entry` argument, whose default is the computation behind
  [`oldroydb_cylinder_dilute_benchmark.csv`](oldroydb_cylinder_dilute_benchmark.csv). With that argument in place the
  script was run in full (4115 s) and wrote the committed CSV byte for byte.

## Checksums and versions

The files as committed, and the versions with which the scripts were run:

| file | SHA-256 |
| --- | --- |
| `oldroydb_cylinder_series_runs.py` | `8bd5f720c0bef8f993affc71b37c2f3a2097f7a35049cda4abcc4c2b8f76774a` |
| `oldroydb_cylinder_series_coefficients.csv` | `c3d4aae18a1f83ebcb9e4ad7ae07fb732484871fec7c9a98c15787caaaaf40ae` |
| `oldroydb_cylinder_dilute_runs.py` | `fe71450f0aefb31d08d90da3b2545da6cafb9a4a2c8c79d1ee1b90f5c8412191` |
| `oldroydb_cylinder_dilute_coefficients.csv` | `d6d118472da7fdc8ca8127e2d377197b082aa1a5111895860baf6e40ef650d88` |
| `oldroydb_cylinder_finite_c_runs.py` | `1c14b65dd1ad69656d717d073038dd635c0e5eb42f6b8392264cbf2ad3cfba4c` |
| `oldroydb_cylinder_finite_c_coefficients.csv` | `cb1af14e03c07fb67e3704c69745abb3ca91d63d2005855fe0fbff37738edf3a` |
| `oldroydb_cylinder_dilute_benchmark.py` | `befbea6a918f3c5eb5b53b832697015e61d51b3c449f95b4a27948cc6763a7d0` |
| `oldroydb_cylinder_dilute_benchmark.csv` | `3795959191cbb3cf95d50ce3fa071a0fed30f63f79096ab726a904fd589da9ba` |
| `oldroydb_cylinder_dilute_checks.py` | `f39eaefc090072fbe6c0951eeac083d1f5f672c97b12fe0beb7481dce764e081` |
| `oldroydb_cylinder_dilute_checks.csv` | `1d66405d6474cee2271733080006ef930485adfcf2d307b37ca258a83eed1704` |
| `oldroydb_cylinder_dilute_first_order.py` | `55ae065029aca5380ac4efa51047b9ff08bdf737ec2c22f7ebf9d7e2c593f0c9` |
| `oldroydb_cylinder_dilute_first_order.csv` | `0307eebe20035fb9e0b00c8c6e180cc10b06384bd9e1f26041f7112cb6d5aadc` |
| `paper_figure_schematic.py` | `5f13e7289b7beca43edbf502a95725fb767f1dc45d798b9551a89b21240dd3ce` |
| `paper_figure_dilute.py` | `02ce262b64c9b4d00242b6f26bf17301cb8443cc77781f7df351919959779e8b` |
| `paper_figure_growth.py` | `c532762eba7c97165d92605c0699208b616e40c0be362517ddeb57f49fda7867` |
| `paper_figure_data.py` | `0ecc12f5e1d90298831d1dcd894288744b4e7122f38f4cb2f484173c217cf38f` |
| `make_cover.py` | `342e520e75c81b9efa3eaf8f9870a984a63f66beb11be7599f679f65461872a8` |
| `make_social_card.py` | `c3bb8c4e067fdb87e59d6492e2ecbf04dc802461518cb60a393eb6d6ef80a829` |
| `notebook_consistency.py` | `d134054cf3b7d2970f5e86da797e1d7f1c20c2bd7d468acff48df030c5e398a9` |
| `digitize_oratis_fig3.py` | `c309a257b5fe749927f6d5cc984a4e69ce7ab99d7a0f09d78997d3a957fa5c81` |
| `oratis_fig3_digitized.csv` | `43a0c09450bc92e923842601b49f1b238c4a019adc02ac24a344f07f31a3a5c2` |
| `digitize_oratis_supp_fig1.py` | `7608fbfe6f9cbffa20421124401972d3bbe964c7614a87d6e704456150112931` |
| `oratis_supp_fig1_digitized.csv` | `0a8e69f6a0add6c5c1c07d212dff1637ab83ae0821d46dc27c7be81f849ab1d0` |

Python 3.13.11, SymPy 1.14.0, NumPy 2.3.5, SciPy 1.16.3; the notebooks also use mpmath 1.3.0 and Matplotlib 3.10.8; the digitizing
scripts were run with poppler 26.09.0 and Pillow 12.1.0. The arithmetic of `oldroydb_cylinder_series` and
`oldroydb_cylinder_series_checks` is exact: on Linux, with Python 3.11.15 and mpmath 1.4.1, they print the same lines.
The notebooks that integrate numerically depend on the platform in their last digits: there, `oldroydb_cylinder_dilute`
gives the benchmark at De = 1 to within $1.5\times10^{-7}$ of the recorded value, relative, which is beyond its
regression guard of $10^{-7}$ and far within its accuracy. The environment files at the root give lower bounds only,
not pinned versions.
