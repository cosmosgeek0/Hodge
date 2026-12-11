# Hodge

**Two hypersurface certificates.** The paper gives the Fermat sextic projection witness and a smooth Pfaffian cubic in explicit coordinates. [Read the PDF](hypersurface-certificates.pdf) · [LaTeX](hypersurface-certificates.tex).

**Gluing and Yoneda obstructions.** The paper describes a local determinantal smoothing, the effect of restriction of scalars on the central class, and the surviving global component in a composition. [Read the PDF](gluing-and-yoneda-obstructions.pdf) · [LaTeX](gluing-and-yoneda-obstructions.tex).

**Marked codes and Gaussian lattice intersections.** Exact relation and quotient computations show which symmetry-based inferences are valid. [Read the PDF](marked-codes-and-gaussian-intersections.pdf) · [LaTeX](marked-codes-and-gaussian-intersections.tex).

**A translated cup-product correction.** Two cochain representatives differ by an explicit nonzero term whose coboundary interpretation is given. [Read the PDF](translated-cup-correction.pdf) · [LaTeX](translated-cup-correction.tex).

**Length-six localization arithmetic.** The ten balanced partitions give two exact rational-function identities. Their geometric interpretation requires the stated additional inputs. [Read the PDF](length-six-localization.pdf) · [LaTeX](length-six-localization.tex).

Research notes on explicit algebraic cycles and the limits of two detection constructions. The results have been checked within the research project. Historical priority has not been established.

- **Cycle Detection, Monodromy, and a Chow Projector on a Cubic Fourfold.** An explicit pencil has a single reducible fibre. The paper computes the exact image in the Chow group and exhibits classes missed by two proposed detection procedures. [PDF](hodge-cycle-detection.pdf) · [LaTeX](hodge-cycle-detection.tex) · [Exact checks](hodge-cycle-detection-verifier.py) · [Recorded results](hodge-cycle-detection-checks.json).
- **An explicit Frobenius–Pfaffian orientation cycle on powers of a finite-field K3 surface.** A construction from divisors and the graph of Frobenius yields a nonzero alternating class after a finite extension in odd characteristic. Lifting the cycle to the original characteristic-zero surface remains open. [PDF](k3_frobenius_pfaffian_audit.pdf) · [LaTeX](k3_frobenius_pfaffian_audit.tex).

## Reproducing the Fermat-quartic example

The [replay package](fermat-quartic-replay.zip) contains the 20 selected line equations as CSV, two Python checkers, their recorded outputs, and the geometric assumptions. The selected intersection matrix has determinant −64. Subtracting the twentieth line from each of the other nineteen gives determinant −256 and, with the graph factor in Appendix A, an orientation pairing of 4096. The separate Pfaffian checker tests the arithmetic identities.

## A worked Fourier–McKay kernel on a generalized Kummer variety

For a principally polarized complex abelian surface and each $N\ge3$, the paper specifies a locally free self-equivalence kernel of rank $N!N^{2N-4}$ and constructs the polarization on the true dual lattice. A three-by-three example exhibits the error caused by substituting a different lattice. The paper credits earlier constructions and all-dimensional Lefschetz results. [PDF](kummer-fourier-mckay-kernel.pdf) · [LaTeX](kummer-fourier-mckay-kernel.tex) · [Arithmetic checks](kummer-kernel-check.py).

## Five exact calculations

[Download the input data, programs, and mathematical guide](hodge-original-input-supplement.zip). These examples include a Fermat sextic fourfold tangent-space calculation, 29 independent relations for a marked binary code, an explicit smooth Pfaffian cubic, a three-plane degeneration, and conditional length-six Kummer localization arithmetic. The guide identifies the supplied equations and the geometric conclusions each calculation supports. The three-plane control includes the multiplicity change under restriction of scalars.

## Three exact local counterchecks

[Fixed inputs, proofs and standard-library checkers](intersection-and-cup-checks.zip). A Gaussian lattice intersection has quotient ℤ[i]/(3), contradicting annihilation by 1+i for the enlarged orbit. A separate Yoneda composition retains a global H¹ component under every normal-only correction considered. The cup-product calculation gives different cochain representatives and exhibits their difference as a coboundary. The three examples include the later restrictions that determine where each conclusion applies.
