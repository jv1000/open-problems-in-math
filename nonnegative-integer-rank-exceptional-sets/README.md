# Exact exceptional sets for nonnegative integer rank under symmetric shifts

Jennifer Voitle · 21 December 2026 (revision 4) · Computational supplement for [hexagon:2612.05429](https://hexagonmath.org/2612.05429)

The manuscript source is in `src/main.tex`. Build and verification instructions appear in `REPRODUCE.md`. Review history and AI contributions appear in `CONTRIBUTIONS.md`. The main paper contains the mathematical arguments. The supplement contains the finite checks and certificates.

For the example following Proposition 2.2, run python3 -B checks/margin29.py. The expected output is in checks/margin29.txt.

## Figure 1 and the integer midpoint

Run python3 -B checks/midpoint29.py and compare with checks/midpoint29.txt. This standalone check verifies the common left factor, its injectivity, all three products and the plotted coordinates using rational arithmetic. It does not exclude other factors. Proposition 2.2 and the boundary29.py enumeration supply that step. The figure is drawn directly in LaTeX and requires no external image.

## Where to begin

* For the general result, read Sections 14 and 15. Theorem 14.2 retains the constant directions in the signed product classification. Theorem 15.1 uses these directions to locate the possible departures from periodic behavior. Theorem 15.2 compares two resulting lists of departures. Its conclusion is effective but carries no efficiency claim.
* For a short test case, read Section 16. The signed products match in both directions. An obstruction in the nonnegative factors distinguishes the ranks at infinitely many parameters.
* For the powers of five, read Sections 17 and 18. The minimum index claim is restricted to the stated planar interior hypotheses and unimodular forms. The starts 114 and 5658 are sharp for their respective examples.
* For the examples with many allowed primes, read Sections 4–6, followed by the perturbation results in Sections 7–13. The results on the symmetric minimum order invoke the companion paper.
* Appendix A allows a rectangular matrix with two strictly positive null relations. Its output is a finite table. It makes no general claim about the frequency of disagreement in this larger class.
* Appendix B applies Lemma 14.1 to exact simulation of a Markov transition with prescribed independent uniform draws. The example with six states is the most accessible entry point for readers interested in inference. The revised proof identifies the precise ambiguity for two pooled states and distinguishes the draw sizes (9,20) and (9,60) in Example B.2.

## Suggested order of proof review

1. Check both directions of the lattice parameterization, including primitivity and the order calculation in Theorem 14.2.
2. Check that the finite search for a bounded side is complete in both orientations. Verify the valuation split for each power family, especially at nontrivial common divisors.
3. Check whether the eventual comparison discards only effectively bounded overlaps. Test the case of different ordinary ranks but identical periodic functions.
4. Verify the index-five obstruction independently of the tabulated small calculations, then inspect the infinite coverage and last exclusion for each of the two powers-of-five examples.
5. Check the lifting and stopping argument for Appendix A separately.
6. Review Appendix B independently. Check the size constraints on each of the two uniform draws, the implication from stationary observations at lags one and two, and where the trace is needed. The observation law is for the pooled labels, while the simulation must reproduce the full transition matrix.

The manuscript and supplement have not undergone external peer review. A successful computation checks its stated finite inputs only.
