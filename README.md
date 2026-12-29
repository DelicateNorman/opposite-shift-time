# Two orbitals moving in opposite directions

[Research note](proof.pdf) · [source](proof.md) · [checks and limits](log.md)

The problem asks whether moving the two orbitals of an infinite one-dimensional walk in opposite directions by exactly three cells can take less than 2π. The generators are translation invariant, traceless, of range one or less and of operator norm at most one. The note establishes the answer for every finite sequence of constant pulses. The measurable-control question remains open.

## Reproduction

Tested on Python 3.12.3 with normal assertions enabled.

```sh
python3 -m pip install numpy==2.5.5 scipy==1.18.1
sh run.sh
```

Compare with [output.txt](output.txt). The exact checker [verify.py](verify.py) uses only the Python standard library. The separate ring test [direct.py](direct.py) uses NumPy and SciPy.

### Pulse data

The file [pulses.json](pulses.json) contains entries [d, word] for d in the order 1, 2, 3, 4, 5, 8, 13, 16. Each word is a list in physical time order. Each pulse contains fifteen integers.

- The first three integers are a common positive denominator h and the numerators of the cosine and sine of the pulse duration in (0,π/2].
- The next twelve give the three real 2-by-2 matrices in row order, each divided by h. They multiply z⁻¹, 1 and z respectively and describe the step propagator.
- Section 6 explains how to recover the Hamiltonian and verify unitary evolution in the allowed time. The checker limits data magnitudes and word lengths for these examples. These input conventions place no restrictions on the research question.

The exact check uses rational Laurent multiplication with no momentum sampling. Separately the ring calculation recovers each generator from the skew part of its real-space propagator, exponentiates it and checks both the final operator and the rank across two cuts. It also tests random complex hopping matrices, cancellations of dispersive phases and a five-point sampling ambiguity. These diagnostics and the 46 rejection tests supplement the exact construction checks. The lower bounds rely on the proofs in the note.

## Rebuild the PDF

Use Pandoc and TeX Live with [layout.tex](layout.tex).

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions including equal supervision and computing resources. Text and data under CC BY 4.0. Code under Apache-2.0.
