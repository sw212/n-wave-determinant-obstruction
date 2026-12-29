# A finite-separability obstruction for the N-wave determinant

**Stefan Welsh · Research draft v0.1.2 · 29 December 2026**

[Read the paper](paper/N-Wave-Determinant-Obstruction-v0.1.2.pdf) · [LaTeX source](paper/N-Wave-Determinant-Obstruction-v0.1.2.tex) · [Exact checks](verification) · [Citation](CITATION.cff)

Can a conserved quantity for the periodic N-wave equation agree with $\det(A-H)$ on every spatially constant field if it only uses finitely many local averages?

**The proposed answer is no for four distinct positive widths, each occurring twice.** The paper also constructs a conserved quantity that uses spatial ordering. Four spatial points suffice, and the draft proves that fewer cannot work in the multiple-integral class defined in §6. Independent human review is pending.

**New for five distinct doublets:** Six ordered spatial positions are necessary and sufficient for a conserved functional with the same determinant calibration in the following class: finite sums of ordered integrals with smooth autonomous kernels of finitely many field jets, each kernel vanishing if **any** slot is the zero jet. Five cannot work even with joint (not necessarily separable) kernels. The argument also classifies the autonomous polynomial single-mean conservation laws. It does **not** settle five versus six for unrestricted position-dependent, spectator or distributional kernels.

## What the proof tests

Take $A=\mathrm{diag}(a,a,b,b,c,c,d,d)$ and a smooth periodic Hermitian field $H$ with zero diagonal blocks of size two. The evolution is

```math
H_t = AH_x + H_xA + i[A,H^2].
```

A local average integrates a smooth density depending on position, the field and finitely many of its spatial derivatives. The proposed obstruction covers any smooth function of finitely many such averages near the zero field, including finite sums of products. Section 9 extends the impossibility to **arbitrary smooth joint spatial kernels** with finite field-jet order, even without finite separation rank. It also proves a separate velocity-count obstruction for value-only ordered kernels: at least five positions at all four-width tuples, and six generically. The derivative-bearing ordered four-point construction is unaffected.

The proof selects four directed five-cycles. Each cycle visits all four widths and repeats a different one. Conservation forces the sum of their four coefficients in the constant-field Taylor expansion to vanish. For widths 1, 2, 4 and 8, the determinant gives the following values.

| Repeated width | 1 | 2 | 4 | 8 | Sum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Determinant coefficient | −64 | −32 | −16 | −8 | **−120** |

For general widths the sum is $-(abc+abd+acd+bcd)$, which is strictly negative.

## Revision v0.1.2

- Manuscript §§10–11 constructs a six-position invariant for five doublets and gives the grade-ten residue contradiction for lower-cost scalar charge polynomials, with an actual complex-pencil realization at every distinct positive width tuple.
- §§12–14 classify the local conserved means (19 real directions at weight two, four at each higher weight), compute the separated-pulse symbols and descend through ordered length five. Finite Taylor projection extends the determinant lower bound to smooth anchored joint kernels without assuming analyticity.
- The [fixed-cut raw block supplement](paper/Fixed-Cut-Raw-Block-Supplement.md) treats a separate finite-measurement model, without assuming each raw entry is conserved. The [new exact checks](verification/five_doublets.py) include rational residues, transport resonances, spin contractions and the finite Chen expansion.
- [Release v0.1.2](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.2).

## Revision v0.1.1

- Extends finite separability to smooth joint spatial and finite-jet kernels at any finite spatial arity by Fourier homogenization.
- Uses an eight-edge Euler tour to force derivative-free spatial arity at least equal to the number of distinct pair velocities (five or six). The bound also holds for uniformly continuous value-only kernels with finite-difference locality.
- Quantifies vacuum-jet growth for four-position derivative-bearing candidates, without claiming their impossibility. The related five-doublet problem remains separate.
- Preserves the original proof and exact checks; adds a finite cycle-cover verification script and reference output.

The initial [immutable v0.1.0 release](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.0) is preserved. The four-doublet revision accompanies [v0.1.1](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.1).

## Guide to the argument

| Question | Paper |
| --- | --- |
| Why does a smooth function of averages reduce to a polynomial conservation law? | §1 |
| Why can products of averages contribute none of the four selected coefficients? | §§2–3 |
| How do transport and the local block traces force the zero sum? | §§4–5 |
| How does spatial ordering recover the determinant, and why are four points minimal? | §§6–7 |
| Which exact calculations can be reproduced? | §8 |
| What changes for arbitrary joint smooth or value-only ordered kernels? | §9 |
| What five-doublet kernel class has minimum six, and where does the scalar contradiction come from? | §§10–11 |
| Why do the local-law classification and separated-pulse tests imply the lower bound for ordered, smooth joint kernels? | §§12–14 |

## Reproduce the checks

From the repository root, run the following commands with Bash, Python 3 and GNU coreutils. The reference run used Python 3.12.16 and only the standard library.

```bash
sha256sum --check SHA256SUMS
bash verification/check.sh
```

[residues.py](verification/residues.py) checks all 16 rational residue entries in §5 and computes the determinant coefficients separately. [characters.py](verification/characters.py) enumerates four spaces of monomials and checks ranks 2, 4, 5 and 24 using exact arithmetic. The [reference output](verification/verification.log) distinguishes rows with nonzero entries from full target dimensions. These calculations check the example. The proof for arbitrary widths is in the paper. [velocities.py](verification/velocities.py) independently verifies the eight-cycle parity and width-pair count, and tests exact contractions on 495 integer width quadruples. See [velocity reference](verification/velocity-reference.log). The runner compares these and the [five-doublet reference output](verification/five-doublets-reference.log) byte-for-byte. These are finite checks of stated identities, not computational substitutes for the analytic proofs.

To rebuild the PDF with a full TeX Live installation, run the following from the repository root.

```bash
cd paper
pdflatex -halt-on-error N-Wave-Determinant-Obstruction-v0.1.2.tex
pdflatex -halt-on-error N-Wave-Determinant-Obstruction-v0.1.2.tex
```

## Contributions and review

Stefan Welsh directed the investigation. OpenAI ChatGPT and Codex agents contributed to the mathematical arguments, prepared the manuscript from the research notes, and wrote and ran the exact checks. The draft has received internal AI review. Independent mathematical review and counterexamples are welcome. Please include the version and the relevant section, equation or code line when reporting a gap.

## Citation

Welsh, Stefan. *A finite-separability obstruction for the N-wave determinant*. Research draft v0.1.2, 29 December 2026. [Versioned source and verification files](https://github.com/sw212/n-wave-determinant-obstruction/tree/v0.1.2).
