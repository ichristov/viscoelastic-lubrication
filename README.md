# viscoelastic-lubrication

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25850908.svg)](https://doi.org/10.5281/zenodo.25850908)
[![Code: BSD-3-Clause](https://img.shields.io/badge/code-BSD--3--Clause-blue.svg)](LICENSE)
[![Text, figures and data: CC BY 4.0](https://img.shields.io/badge/text%2C%20figures%20%26%20data-CC--BY--4.0-lightgrey.svg)](LICENSE-TEXT)
[![made with Jupyter](https://img.shields.io/badge/made%20with-Jupyter-F37626?logo=jupyter&logoColor=white)](https://github.com/ichristov/viscoelastic-lubrication/tree/main/notebooks)
[![last commit](https://img.shields.io/github/last-commit/ichristov/viscoelastic-lubrication)](https://github.com/ichristov/viscoelastic-lubrication/commits/main)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/cover-dark.png">
  <img alt="A cylinder above a wall that moves to the left and drags the liquid through the gap between them. Polymer molecules, drawn as beads joined by a spring, are stretched along the streamlines as they pass under the cylinder. Arrows mark the lift and the torque on the cylinder" src="assets/cover.png">
</picture>

This is a GitHub repository for the **lubrication theory of a cylinder sliding along a wall in a viscoelastic liquid**, maintained by Prof. [Ivan C. Christov](https://christov.tmnt-lab.org). It holds the Jupyter notebooks and scripts behind the paper _Torque and lift on a cylinder sliding along a wall in a viscoelastic liquid_ [[1]](#citing).

A cylinder that slides along a wall in a Newtonian liquid experiences neither a lift nor a torque. In a viscoelastic liquid, the normal stresses in the film produce a lift, which has been calculated using the so-called second-order fluid model. Here, the problem is solved for the [Oldroyd-B](https://doi.org/10.1016/j.jnnfm.2021.104668) model in the lubrication limit, in two ways: as an expansion in the Deborah number $\mathrm{De}$ with exact coefficients, of which that lift is only the first term (a torque and a reduced drag appear at second order, a reduced lift at third); and, at first order in the polymer viscosity, at any $\mathrm{De}$. At that order, the first term of the lift is accurate only for $\mathrm{De}$ below about $0.2$, and the coefficients of the expansion grow factorially, at a rate that the Newtonian flow alone predicts. The sliding experiments of Oratis _et al._ [[2]](#citing) in Boger fluids, which are at estimated $\mathrm{De}$ between $1.5$ and $34$, are then reanalyzed.

🚀 Getting started: [oldroydb_cylinder_series](notebooks/oldroydb_cylinder_series.ipynb) sets up the problem and is the place to begin; the other notebooks can be read on their own.

<table>
<thead>
<tr><th>Notebook</th><th>What it does</th><th>In the paper</th><th width="120">Open</th></tr>
</thead>
<tbody>
<tr><td><a href="https://github.com/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_series.ipynb">oldroydb_cylinder_series</a></td><td><b>The expansion in the Deborah number.</b> The lubrication equations of the Oldroyd-B model; the lift, the drag and the torque order by order, with exact coefficients, for a cylinder held from rotating and for one free to rotate; the first three orders again from the reciprocal theorem</td><td>&sect;&sect;&nbsp;2, 3; appendices A, B</td><td><a href="https://nbviewer.org/github/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_series.ipynb"><img src="https://raw.githubusercontent.com/jupyter/design/master/logos/Badges/nbviewer_badge.svg" alt="Open in nbviewer"></a><br><a href="https://colab.research.google.com/github/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_series.ipynb"><img src="https://colab.research.google.com/assets/colab-badge.svg" alt="Open In Colab"></a></td></tr>
<tr><td><a href="https://github.com/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_series_checks.ipynb">oldroydb_cylinder_series_checks</a></td><td>Checks of the expansion: the rotating cylinder of Jeffrey &amp; Onishi (1981), the stresses of Tanner (1966), the channels of Boyko &amp; Stone (2022) and Housiadas &amp; Beris (2023, 2024), a second implementation that shares no code with the first</td><td>&sect;&nbsp;3; appendix B</td><td><a href="https://nbviewer.org/github/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_series_checks.ipynb"><img src="https://raw.githubusercontent.com/jupyter/design/master/logos/Badges/nbviewer_badge.svg" alt="Open in nbviewer"></a><br><a href="https://colab.research.google.com/github/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_series_checks.ipynb"><img src="https://colab.research.google.com/assets/colab-badge.svg" alt="Open In Colab"></a></td></tr>
<tr><td><a href="https://github.com/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_dilute.ipynb">oldroydb_cylinder_dilute</a></td><td><b>Any Deborah number, at first order in the polymer viscosity.</b> The polymer stress integrated along the streamlines of the Newtonian flow; the lift, the drag and the rotation rate up to De = 10; the stress as an integral over the past of each fluid element, and the growth of the coefficients of the expansion that follows from it</td><td>&sect;&sect;&nbsp;4, 5; appendices C, D</td><td><a href="https://nbviewer.org/github/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_dilute.ipynb"><img src="https://raw.githubusercontent.com/jupyter/design/master/logos/Badges/nbviewer_badge.svg" alt="Open in nbviewer"></a><br><a href="https://colab.research.google.com/github/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_dilute.ipynb"><img src="https://colab.research.google.com/assets/colab-badge.svg" alt="Open In Colab"></a></td></tr>
<tr><td><a href="https://github.com/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_dilute_checks.ipynb">oldroydb_cylinder_dilute_checks</a></td><td>Checks of that calculation: the weights of its force integrals, exactly; the limit of small De; the contraction of Boyko, Hinch &amp; Stone (2024); the conformation tensor; the integral over the past</td><td>&sect;&sect;&nbsp;4, 5; appendix C</td><td><a href="https://nbviewer.org/github/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_dilute_checks.ipynb"><img src="https://raw.githubusercontent.com/jupyter/design/master/logos/Badges/nbviewer_badge.svg" alt="Open in nbviewer"></a><br><a href="https://colab.research.google.com/github/ichristov/viscoelastic-lubrication/blob/main/notebooks/oldroydb_cylinder_dilute_checks.ipynb"><img src="https://colab.research.google.com/assets/colab-badge.svg" alt="Open In Colab"></a></td></tr>
<tr><td><a href="https://github.com/ichristov/viscoelastic-lubrication/blob/main/notebooks/oratis_2025_cylinder_incline.ipynb">oratis_2025_cylinder_incline</a></td><td><b>The sliding experiments.</b> The measurements of Oratis <em>et al.</em> (2025), read from their figures, placed on the Deborah-number axis and compared with their theory and with the Oldroyd-B model at first order in the polymer viscosity</td><td>&sect;&nbsp;6</td><td><a href="https://nbviewer.org/github/ichristov/viscoelastic-lubrication/blob/main/notebooks/oratis_2025_cylinder_incline.ipynb"><img src="https://raw.githubusercontent.com/jupyter/design/master/logos/Badges/nbviewer_badge.svg" alt="Open in nbviewer"></a><br><a href="https://colab.research.google.com/github/ichristov/viscoelastic-lubrication/blob/main/notebooks/oratis_2025_cylinder_incline.ipynb"><img src="https://colab.research.google.com/assets/colab-badge.svg" alt="Open In Colab"></a></td></tr>
</tbody>
</table>

## Running the notebooks

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/ichristov/viscoelastic-lubrication/HEAD?labpath=notebooks)

Click a Colab badge in the table, launch the whole repository in Binder, or run locally:

```bash
git clone https://github.com/ichristov/viscoelastic-lubrication
cd viscoelastic-lubrication
python3 -m pip install -r requirements.txt     # or: conda env create -f environment.yml
jupyter lab notebooks/
```

Each notebook runs top to bottom on a fresh kernel and reads no data files. On a laptop, `oldroydb_cylinder_series` takes about nine minutes, its checks about seven, `oldroydb_cylinder_dilute` about three and a half, its checks one, and `oratis_2025_cylinder_incline` ten seconds. The long computations (the expansion to orders 13, 40 and 60, the sweep in $\mathrm{De}$), which take from minutes to hours, are not repeated in the notebooks: the scripts in [`tools/`](tools/) did them, and their output is recorded in the cells that use it. But the notebooks are likely not long-term robust: they may need updates on other platforms, or as the Python libraries evolve. ⚠️

The notebooks are committed executed, so they can also be read on GitHub without running them. The figures of the paper are in [`figures/`](figures/), with the scripts that draw them in [`tools/`](tools/).

💡 To run a notebook as a standalone Python script (stripping all the Markdown commentary), convert it:

```bash
cd notebooks
jupyter nbconvert oratis_2025_cylinder_incline.ipynb --to python --PythonExporter.exclude_markdown=True
ipython oratis_2025_cylinder_incline.py
```

Run the script from `notebooks/`, as the notebooks themselves run: they save their figures in `../figures/`. Run it with `ipython`, not `python`, because the notebooks use IPython "magic" commands such as `%matplotlib inline`.

## Reading a notebook

- **The notation is close to that of the paper**: the polymer viscosity ratio, $\tilde\beta$ in the paper, is written $c$ in the notebooks, and a few other symbols differ too (the exponent $\mu$ of &sect;&nbsp;5 is $p$, for example). In the code, the scaled variables keep lowercase names, and the speed and the radius are `U` and `R` ($V$ and $a$ in the text).
- **Every coefficient of the expansion is exact** ✅, a polynomial in $c$ with rational coefficients (times $\pi$ in the forces), computed twice by implementations that share no code and that agree at every order.
- **What a notebook records, it says where from.** Each recorded value names the script and the file in [`tools/`](tools/) that it comes from, and [`tools/notebook_consistency.py`](tools/notebook_consistency.py) compares the values recorded in the code cells with their files, and every function copied from one notebook into another, or into a script, with its original.
- **The measurements are not ours.** The values of Oratis _et al._ [[2]](#citing) were read from the vector graphics of their figures by the scripts in [`tools/`](tools/); their article is open access and is not redistributed here.
- **Each of the three main notebooks has a section NUMBERS BEHIND THE PAPER**: one cell that prints most of what the paper quotes from it; the rest is printed where it is computed.

The scripts, the long runs, the data files and their checksums are described in [`tools/README.md`](tools/README.md).

## Citing

To cite the notebooks themselves, cite the Zenodo archive of the release you used. The DOI [10.5281/zenodo.25850908](https://doi.org/10.5281/zenodo.25850908) always resolves to the latest release, and each release has a DOI of its own (v1.0.0: [10.5281/zenodo.25850909](https://doi.org/10.5281/zenodo.25850909)).

Please cite the paper whose results you use:

1. I. C. Christov, Torque and lift on a cylinder sliding along a wall in a viscoelastic liquid (preprint, 2027).

The experiments reanalyzed in [oratis_2025_cylinder_incline](notebooks/oratis_2025_cylinder_incline.ipynb) are those of:

2. A. T. Oratis, K. van den Berg, V. Bertin, J. H. Snoeijer, [Viscoelastic lubrication of a submerged cylinder sliding down an incline](https://doi.org/10.1209/0295-5075/adbcd2), _EPL_ **149** (2025) 63002.

Each notebook's REFERENCES cell has the full entries of the works it uses.

## AI use

This repository&mdash;the notebooks, their organization, this README and the supporting scripts&mdash;was written with Claude (Anthropic; Opus, Sonnet and Fable models), in multi-agent workflows through Claude Code, as a coding and calculation assistant 🤖 and as an adversary asked to find errors, under I.C.C.'s direction. Each series was computed by two implementations that share no code and agree exactly at every order, the method reproduces published results for channels and for a cylinder next to a wall, and the results were then audited by independent agents of a second model, GPT-6.3 Astra (OpenAI). All results were checked by I.C.C., who is responsible for the content.

## Licenses

Two licenses, split by what the thing is, cell by cell:

- **Code &mdash; [BSD-3-Clause](LICENSE).** The code cells of the notebooks, and the scripts and configuration files.
- **Text, figures and data &mdash; [CC-BY-4.0](LICENSE-TEXT).** The markdown cells of the notebooks, the READMEs, the figures, the cover art, and the data files that record the results of the scripts.

Neither covers the article whose experiments are reanalyzed: it is its authors' work, published under CC BY 4.0, cited and quoted with attribution, and not redistributed here. The values read from its figures are reproduced with attribution.
