# Middle-layer rupture inside a cylindrical tube

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each), including equal supervision and computational resources. 19 December 2026 UTC.

[13-page proof for review](proof.pdf) · [source](proof.md) · [literature and checks](log.md) · [38 selected research tool events](trace.jsonl)

Does the middle film in the specified three-interface long-wave equation really reach contact in finite time, with all other distances staying positive? We use the initial data and parameters of [Traore and Halpern, Fig. 14](https://arxiv.org/abs/2608.19417v1), and differentiate the **nonlinear** pressure jumps of (4.14)–(4.16). See §2 of the note for an important sign distinction.

![Normalized mobility on a path to contact and linearized growth rates](layers.png)

## Reproduction

Tested with CPython 3.12.3, SymPy 1.14.0, python-flint 0.9.0 and NumPy 2.5.5.

```sh
python -B verify.py
python -B audit.py
```

- [Symbolic and interval results](check_output.txt): twelve flux coefficients, deliberate corruptions, the positive matrix margin, 537 complex root disks and excitation of the fastest mode. The printed centers are approximations: each **root** is certified within radius 1e-9 of the internal center. See §§10–11 for the exclusion of all remaining modes.
- [Independent computations](audit_output.txt): the six integration constants of the radial velocity field, annular quadrature, complex-step versus real centered derivatives, rates from the radius equations and a path to contact. These checks are numerical diagnostics, not enclosures.
- The quadratic mobility argument and conditional noncontact theorem in §§4–9 are analytic. Neither program simulates the full nonlinear evolution or verifies a claim of finite-time rupture.

To rebuild the diagram and PDF use Matplotlib 3.11.2, Pandoc, pdfLaTeX and the packages in [layout.tex](layout.tex):

```sh
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, code and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Source excerpts retain their original attribution.
