# Polarization landscapes for outgoing Maxwell fields

Read `output/pdf/PC1963.pdf` first. The source is `PC1963.tex`. The two figure files are included.

## Claims and limits

Sections 2–5 construct the operator and matrix density from the relative permittivity, a spectral window and the chosen geometry. They use the outgoing volume Green operator. The longitudinal projection includes the distributional contact term. The electric energy is normalized inside the observation box or periodic cell, including its vacuum portions.

A bound for all poles in a window need not prove that any pole lies there. The additional profile test gives both an error bound and sufficient conditions for counting poles. The scalar reduction and comparison are in section 3.

The examples have different hypotheses.

- Sections 6–7 use a periodic square cell with three or two layers of separate finite grains. The analytic limits and finite-index tests retain all spatial modes. Section 11 removes reflection restrictions in the three-layer asymptotic result. It counts a pair with multiplicity.
- Section 8 uses a different periodic cell with 16 grains, index three and extremely narrow horizontal cuts. It treats one reflection sector. A real-frequency transfer profile and a bound on all higher orders give a quality factor above one million. The source-radiation comparison refers to a single grain. It gives no lower bound on error in the total far field of the array.
- Sections 9–10 use an 18-grain sample with laterally varying index. The 244-dimensional model has one simple pole in the test disk. The 364-dimensional model has none there. The test at dimension 1352 is numerical. None of these calculations assigns a continuum pole to this sample.
- Section 12 gives error bounds for controlled continuum approximation. The examples do not establish a transition to Anderson localization in a random ensemble.

## Checks

Run from this directory with Python assertions enabled. For deterministic resource use the following settings restrict common linear algebra backends to one thread.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
shasum -a 256 -c SHA256SUMS
```

The certificate scripts need Python and `python-flint`. Each script exits on a failed inequality. The proofs explain why its scalar or matrix bounds suffice. No external data are needed.

```sh
python check_moments.py
python check_mirrors.py
python supplement/PC1963-finite-index.py
python supplement/PC1963-transfer.py
python check_slab.py
python supplement/PC1963-refine.py
```

| Script | Calculation |
| --- | --- |
| `check_moments.py` | Section 7, exact polynomial integrals and 144-bit balls for 14 cases |
| `check_mirrors.py` | Section 8, exact transfers, analytic error bounds and the individual-source obstruction |
| `PC1963-finite-index.py` | Four finite-index checks using the real-frequency inverse and the disks of section 6 |
| `PC1963-transfer.py` | Eight tests in a variant where each layer is cut only horizontally |
| `check_slab.py` | Section 9, three real frequencies and the finite matrix of dimension 244 |
| `PC1963-refine.py` | Section 10, an independent weak formulation with exact interface jumps at dimension 364 |

The two continuum supplements have matching Markdown proofs. The note `supplement/PC1963-a-posteriori.md` gives a convergent construction for bounding continuum errors from finite matrices.

The independent floating-point checks use mpmath for the uncut reference stack and NumPy and SciPy for the projected slab. The figure scripts use NumPy and Matplotlib. The slab map also uses SciPy. The map scripts overwrite the included figures.

```sh
python supplement/PC1963-mirror-independent.py
python supplement/PC1963-independent.py
python map_mirrors.py
python map_slab.py
```

The first check matches counterpropagating waves from the top of the reference stack. Its uncut result gives Q of about 1,042,764. Only the analytic estimates in section 8 justify the result at positive shrinkage.

The second check uses a weak formulation and Gaussian quadrature. It checks the finite-model pole and observed fractions after the real-frequency prediction. It does not enter any proof of existence.

## Rebuilding the PDF

Use a LaTeX installation with the packages listed in the source. The two passes resolve cross-references. The last step adds running headers and page numbers with `pypdf` and `reportlab`.

```sh
mkdir -p tmp/pdfs
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs PC1963.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs PC1963.tex
python typeset.py
```

The local checks used Python 3.13.13, mpmath 1.4.1, python-flint 0.9.0, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2, pypdf 7.4.2 and ReportLab 5.1.3. The checksums apply to the distributed files before regenerating figures or rebuilding the PDF.

