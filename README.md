# Two unlabelled spectra in a cubic crystal

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), 50% each as proposers, including equal supervision and computational resources. 19 December 2026 UTC.

[16-page proof for review](proof.pdf) · [source](proof.md) · [research log](log.md) · [28 selected research tool events](trace.jsonl)

Can a measurement error of size ε hide a difference much larger than ε^(1/9) in an anisotropic response tensor? Consider one cubic site orbit measured in two uniaxial strains, [111] and [136], with equal strengths and known Lorentzian width. We prove a global guarantee with exponent 1/24, improve it to 1/8 away from zero and construct a ninth-order obstruction at zero. The proposed endpoint 1/9 remains open.

![Almost indistinguishable broad profiles and a ninth-order example](profiles.png)

## Verification

Tested with GCC 13.3.0 (Linux, signed 128-bit integers), CPython 3.12.3, python-flint 0.9.0, SymPy 1.14.0 and mpmath 1.3.0. Use assertions and overflow checks.

```sh
g++ -std=c++17 -O3 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all inject.cpp -o inject
./inject
g++ -std=c++17 -O3 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all replay.cpp -o replay
./replay
python -B verify.py
python -B audit.py
```

- [Primary output](injection.txt), [independent replay](replay.txt): two exhaustive checks for real tensor pairs (§§5–7). Different coordinate systems and pairing orders give different counts. Any arithmetic exception, sanitizer report or premature termination invalidates the run.
- [Box and cluster checks](check_output.txt): exact rational existence proof for the hard pair and a finite linear-algebra certificate for the maximum multiplicity (§§9–11).
- [Elimination and numerical audit](audit_output.txt): the [210] control, exact sign-reversal resultants, two symbolic identities and a direct high-precision evaluation of the line profiles. The last part illustrates, but is not needed for, the obstruction.
- The scripts check the partial results. They do not decide the proposed uniform ninth power inequality. A polynomial formulation for testing a proposed answer is in §15.

To rebuild the diagram and PDF use NumPy 2.5.5, Matplotlib 3.11.2, Pandoc, pdfLaTeX and the packages in [layout.tex](layout.tex):

```sh
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, code and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Source excerpts retain their original attribution.
