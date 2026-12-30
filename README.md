# The maximum mixed-unitary rank at Choi rank five is nineteen

**Jérôme Nicolas** · [ORCID](https://orcid.org/0009-0000-8574-8103) · Manuscript v03a · 30 December 2026

[Read the paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Verification guide](checks/README.md) · [Download certificates only](M5_Certificates_v03.zip)

A quantum channel of Choi rank five can be represented by five Kraus operators. If it is a mixture of unitary conjugations, how many terms can the shortest such mixture require? Theorem 1.1 gives the sharp answer over all matrix sizes.

$$M(5)=19.$$

The example is a Schur multiplier on $6\times6$ matrices. Every integer from 5 to 19 occurs as a mixed-unitary rank at Choi rank five in every matrix size at least six. Together with the two earlier papers below, this gives $M(r)=r^2-r-1$ for $r=3$ and every $r\ge5$. The remaining alternatives at rank four are 10 and 11.

## Why nineteen terms are necessary

A kernel vector of the Schur symbol forces every unitary in every decomposition to give a closed, labeled hexagon with side lengths $(615,622,611,1974,1994,1963)$. A Hermitian form reaches its maximum at exactly nineteen such hexagons up to rotation. Their phase matrices are linearly independent. At the barycenter of these nineteen matrices, every decomposition must use maximizing hexagons, and independence determines every weight.

| Part of the proof | Location | How it is checked |
| --- | --- | --- |
| Reduction to polygons and the obstruction from symmetry | Sections 2–4 | Mathematical arguments in the paper |
| Nineteen stationary points of equal height and independence | Section 5 | A validated zero of a system of 76 equations |
| Exclusion of other maximizers | Section 6 | A global interval cover with 220,312 terminal boxes |
| Passage to channels and the upper bound | Section 7 and Appendix B | Mathematical arguments in the paper |
| Distances and the projection onto attainable probabilities | Sections 7–8 | Additional enclosures in [geometry.py](checks/src/geometry.py) |

Section 8 describes the sphere of shortest decompositions near the relative interior of the simplex facet. Section 9 discusses the remaining rank-four question.

## Reproducing the proof

From the repository root, use a fresh Python environment with assertions enabled. The reference environment is CPython 3.12.16 on Linux with python-flint 0.9.0. The [archive named in Appendix A](M5_Certificates_v03.zip) contains the certificates separately from the manuscript. Its contents are also unpacked in [checks](checks). The digests in [SHA256SUMS](SHA256SUMS) identify the manuscript, source and archive.

~~~sh
python3 -m pip install -r checks/requirements.txt
python3 -B checks/run.py --hashes
python3 -B checks/src/geometry.py
~~~

The main verification prints `VERIFIED: exactly 19 maximizers with independent matrices.` The separate geometry check ends with `Additional geometry checks passed.` Compare the results with the [reference logs](checks/reference).

To regenerate the data and run the eleven negative tests, use a C++17 compiler and run the following optional command. Run the geometry check separately even when using `--all`.

~~~sh
python3 -B checks/run.py --all --hashes
~~~

## Compiling the manuscript

The figures and bibliography are included in [main.tex](paper/main.tex). Compile it three times with pdfLaTeX for the table of contents and cross-references.

~~~sh
cd paper
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

## Citation and related papers

Jérôme Nicolas, *The maximum mixed-unitary rank at Choi rank five is nineteen*, version v03a, 30 December 2026.

- [Quadratic growth of the mixed-unitary rank of quantum channels](https://doi.org/10.13140/RG.2.2.20559.52648) proves the general upper bound and determines $M(3)$.
- [The maximum mixed-unitary rank at fixed Choi rank](https://doi.org/10.13140/RG.2.2.15034.02245/1) determines $M(r)$ for $r\ge6$ and proves $18\le M(5)\le19$. Its [manuscript and certificates](https://github.com/JeromeNicolas2026/maximum-mixed-unitary-rank) are available separately.
