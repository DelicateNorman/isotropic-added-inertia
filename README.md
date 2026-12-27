# Can kites and isosceles triangles realize the largest added inertia at fixed added masses?

In two-dimensional ideal flow, measure the two principal translational added masses of a convex section. How much fluid kinetic energy can remain in a unit rotation when the pivot is chosen to minimize it? We ask if an isosceles triangle or a convex kite can always match both measurements and give at least that much energy.

[24-page analysis](proof.pdf) · [source text](proof.md) · [verification notes](log.md)

**Results for review.** For equal principal masses we obtain the equilateral triangle as the unique maximizer up to similarity. At mass ratio 13:3 we give a kite that beats every matching isosceles triangle and rhombus. We do not know if the proposed family suffices for all ratios.

![Three numerical sections with matched masses, and the pivot minimizing rotational energy for each](shapes.png)

Here r is the difference of the principal added masses divided by their sum. With m their arithmetic mean and I the reduced added moment, the dimensionless comparison is R = πI/m². The fluid density is one.

## Checking the two theorems

Tested with Python 3.12.3. The first script uses only the standard library.

```sh
python isotropic.py
python -m pip install python-flint==0.9.0
python kite.py
python kite.py --bits 224 --modes 156
```

[isotropic.py](isotropic.py) checks the rational inequalities on pages 9–18, including the two finite combinations of coefficient inequalities, linear variation and tail bounds. [kite.py](kite.py) checks the two endpoint signs and the continuous comparisons on page 20. Both calculations depend on the analytical reductions in the note.

## Testing a counterexample

```sh
python kite.py --coeff 1/5 1/7 --coeff 1/50 1/40
python kite.py --exclude 5/8 5/8 2/5 --modes 64
python kite.py --coeff 1/3 0 --exclude 59/100 61/100 1/4
```

Each --coeff supplies the rational real and imaginary parts of b₂, b₃, ... in sequence, with explicit zero pairs when needed. See page 3 for the exterior map. The first command checks a polynomial and prints enclosures of r and R. The second tests a loose upper bound on the entire comparison family at r = 5/8 and can take several seconds. The last command is an intentional rejection: the ellipse has R = 0.18.

Only the combined mode can issue a counterexample certificate. With --exclude A B S the candidate must have r in [A,B] and R strictly above S; the comparison family must be strictly below S wherever its r lies in that band. Pages 19–22 give the enclosure formulas, convexity test and proof of polynomial sufficiency. Failed tests, exhausted --limit, unresolved signs and numerical exceptions never certify a comparison. No counterexample is claimed here.

## Independent diagnostics and typesetting

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2
MPLBACKEND=Agg python boundary.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

[boundary.py](boundary.py) uses boundary integration and a real energy matrix. It also regenerates the illustration. The PDF requires Pandoc, TeX Live and the fonts in [layout.tex](layout.tex). The [85 development records](development.jsonl) are selected excerpts, including source checks, exploratory outputs, proof drafts, a revision, program fragments and validation. Use the final files here for reproduction.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each), including equal supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with search, derivation, programming, verification and writing.

Text, figure and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). The OpenRSI Foundation may archive and redistribute the pinned materials under these terms.
