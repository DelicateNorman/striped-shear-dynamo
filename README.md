# Can a longer magnetic period help a striped shear dynamo?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Research note](proof.pdf) · [Markdown](proof.md) · [Limiting window checker](window.py) · [Kernel checks](audit.py) · [Finite torus](torus.py) · [Line computation](layer.py)

The question is Eq. (3). A sinusoidal shear moves through stationary stripes of **scalar** magnetic diffusivity. Both the stripe spacing and diffusion length shrink. Does allowing magnetic periods longer than a single stripe period along the flow improve the limiting rate of exponential growth? The note gives arguments for review on the limit at fixed contrast and on the common weak-contrast leading coefficient. Equal leading terms do not establish exact equality for fixed contrast.

## Reproduction

Use Python 3.10 or later with assertions enabled. Only the first program is an exclusion checker. It uses integers and rational arithmetic for Eq. (34), conditional on the limiting argument in the note. It does **not** check finite contrast.

```
python3 -B window.py
python3 -B window.py --trial 0.0228 0.214 0.004
```

The trial arguments are the real part of the scaled exponent, the scaled vertical frequency and the coefficient of the imaginary linear potential in Eq. (32). Supply exact decimal or fractional strings. “Inconclusive” is not a certificate of existence. Seven exclusion checks and an interior control exercise the necessary bound.

For numerical cross-checks install mpmath, NumPy and SciPy:

```
python3 -B audit.py
OPENBLAS_NUM_THREADS=1 python3 -B torus.py
OPENBLAS_NUM_THREADS=1 python3 -B layer.py
```

The first evaluates a heat kernel, its independent Airy representation and a regularization of the cell integral. The second compares two Fourier assemblies, one with both curls and the other with the reduced system. The last probes the infinite-cylinder model using finite differences and artificial end conditions. In layer.py, beta means the phase parameter divided by the sixth power of the contrast; the shear sign is an additional multiplier in the linear potential. The numerical programs target just a few eigenvalues. Small residuals on these matrices do not control spectral error on the original problem.

[Selected research and validation tool excerpts](development.jsonl) include an earlier fixed-profile probe explicitly distinguished from the striped model. The two proposers shared supervision and computing resources equally. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, code and writing.

The PDF uses Pandoc, pdfLaTeX and [layout.tex](layout.tex). Author text and data: CC BY 4.0. Code: Apache-2.0. Third-party excerpts retain their original attribution and rights.
