# Transverse growth in an exponential square lattice

[Seven-page note](proof.pdf) · [Mathematical text and references](proof.md) · [Research record](log.md) · [Selected tool events](trace.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal contributions as proposers. 18 December 2026. For review.

Does one continuous threshold with a single minimum describe the entire transverse instability diagram of the axial line pulse? We prove a single instability band for sufficiently large pulse parameter, with both edge asymptotics. On the transverse slice q = π/2 we certify three individual amplitude tests. The global question is unresolved.

![Scattering approximation compared with finite-window calculations](band.png)

## Certified checks

Use Python 3.12 and python-flint 0.9.0 (Arb) in this directory:

```sh
python3 -B bounds.py
python3 -B cell.py
```

- [Tail estimates](bounds.py) · [output](bounds.out). Bounds the coefficients, energy amplification, comparison inequalities, time Taylor and determinant errors used in sections 5 and 6.
- [Interval checker](cell.py) · [output](cell.out). At transverse parameter 2, checks the exterior count and any supplied real bracket for the cases in the note. Rejects three wrong brackets and two out-of-range inputs. The finite matrix is used with the analytic infinite-lattice error bound, not with a periodic boundary assumption.

To test a candidate on this slice use an ordinary decimal pulse parameter between 12.89 and 13, expected exterior count 0 or 1 and optionally the two ends of a negative real bracket for a single growing multiplier:

```sh
python3 -B cell.py 12.91 0
python3 -B cell.py 13 1 -1.018 -1.017
```

Use the same bounds check above. The conservative unit-circle margin can fail even inside this amplitude range; a rejected candidate proves nothing by itself. The checker does not decide the proposed global shape. For example two certified points with growth followed by no growth as amplitude increases at a fixed transverse frequency would refute the threshold assertion.

## Numerical diagnostics

With NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2:

```sh
OPENBLAS_NUM_THREADS=1 python3 -B compare.py
python3 -B plot.py
```

[Open-window solver](shoot.py) · [Scattering and edge comparisons](compare.py) · [diagnostics](compare.out) · [plot code](plot.py). The plot uses the stored edge estimates; the scattering curve is not a validated critical locus. The numerical solver has open ends and no error certificate. Its basis groups positions and velocities separately, unlike the interval program which pairs them by site.

The PDF uses Pandoc, pdfLaTeX and [layout.tex](layout.tex). Original text and data: CC BY 4.0. Original code: Apache-2.0. Prior literature and quoted metadata remain attributed to their sources.
