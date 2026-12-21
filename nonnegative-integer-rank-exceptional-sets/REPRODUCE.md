# Reproducing Paper Two

This supplement accompanies Jennifer Voitle, *Exact exceptional sets for nonnegative integer rank under symmetric shifts*, 21 December 2026 (revision 4). The standalone source is src/main.tex. The code, explicit factors, numerical inputs and expected text outputs are in checks. CONTRIBUTIONS.md records the research history and AI use.

## Figure 1 and the integer midpoint

Run python3 -B checks/midpoint29.py and compare with checks/midpoint29.txt. This standalone check verifies the common left factor, its injectivity, all three products and the plotted coordinates using rational arithmetic. It does not exclude other factors. Proposition 2.2 and the boundary29.py enumeration supply that step. The figure is drawn directly in LaTeX and requires no external image.

## Manuscript

Run pdfLaTeX three times on main.tex from src. An ordinary TeX Live installation with amsart, Latin Modern, mathtools, microtype, booktabs, geometry, xcolor and hyperref suffices. The references are internal. No bibliography processor, shell escape or network access is needed.

## Section 2 feasibility margin

Run the following additional check from the extracted root. It uses only the Python standard library and is separate from the original regression suite.

    python3 -B checks/margin29.py

Compare the output with checks/margin29.txt. The calculation verifies the rational factorization after clearing denominators, reconstructs the 13 rows and 57 triples, solves for signed coefficients at all four parameters and checks the exhibited maximizing triple. The two outside products are given explicitly in the script. Exhaustiveness at 439 uses Proposition 2.2.

## Computations

Use Python 3.12 with SymPy 1.14.0. Run the following command from the extracted root with assertions enabled.

    python3 -B run_checks.py

The runner checks SHA-256 digests before execution. It compares the fourteen Python outputs with their reference files, ignoring only platform line endings. The order-eight exclusions take the longest. With g++ or clang++ available it also runs the other order-four exclusion, written in C++17. That program is optional for the Python pass and provides a separate direct enumeration. It can also be compiled from checks.

    g++ -O2 -std=c++17 alternate439.cpp -o check439
    ./check439

The fourteen Python checks and the C++ check all ran successfully in preparing this packet. The recorded outputs are finite checks. The proofs in the manuscript explain which of them suffice for infinite conclusions.

| File | Purpose |
|---|---|
| prime29.py | Uses the indices printed in Section 2. Solves the two kinds of three-by-three systems by determinants. Checks all 84 products and their lift identities with ordinary Python integers. |
| complete29.py | Checks every N from 13 to 439 except the power 29, handled by Theorem 2.1. Uses extra29.json for 29 products. Tests every split at all 51 proposed sporadic failures, reproduces the triple counts in Proposition 2.2 and verifies the product at 39 and its lifts. |
| boundary29.py | Rebuilds products for 440 through 698, including the separate 443 product. At 439, the congruence test leaves 13 rows and 57 determinant candidates. |
| alternate439.cpp | Uses only the entry bounds, affine relation and weighted sum after the direction argument. Enumerates 39,913,740 triples and tests every nonsingular one. The full row entries are bounded by 29. |
| order4.py | Checks the power-of-three formulas on 10,017 inputs and uses direct rank-one term searches at 2 through 12 and 27. |
| split_lattice.py | Builds exact bases and factors for 15 large inputs, with two assignments of the growing powers and three choices of extra point. This checks the construction in Lemma 7.2. It does not prove the general theorem. |
| graphs.py | Enumerates the 2,116 graphs for the order-eight example and checks the displayed small-power product and nine Gram moduli. |
| early.py | Verifies the 16 initial products in seeds.txt and exhausts the remaining splits in Section 11. |
| verify32.py | Checks all 75 explicit products in the two JSON files and the coverage bounds in Section 12. Uses only Python integers. |
| order32.py | Reconstructs the exact perturbations, Gram vectors and earlier endpoints. The M CSV files use the original larger starts. For a new start add it to every entry of the corresponding W CSV. |
| test_witnesses.py | Replays the earlier circulant, path, height-six and lifting checks. Its output is results.txt. The shared helper is witnesses.py. |
| zero_family.py | Checks 198 instances with a nontrivial reduced denominator, verifies the determinant identities in Proposition 4.2 and prints the full factors at N = 21. |
| census.py | Uses graphs.py, verifies the inverses and enumerates all first powers at both bases in Section 10. |
| divisor32.py | Tests the remaining order-32 endpoint gaps against every divisor. Uses the products checked by verify32.py. |
| ternary.py | Checks all singletons and ordered pair conditions on six concrete bases or signs, the F24 products, the new pair and determinant-six products for three dimensions. The m = 12 case also checks the index-six calculation and the product at 1024 in Example 13.5. |

## Additional audit of Proposition 2.2

Run the following command separately with a C++17 compiler available.

    python3 -B run_extra_check.py

The program checks the manifest, compiles checks/small_side29.cpp in a temporary directory and compares its output with checks/small_side29.txt. It does not import the original enumeration or use the recorded seed products. The original suite is unchanged.

For every one of the 51 listed values, the proof in Proposition 2.2 gives h = 29. Transpose the factors if necessary to put the smaller constant p on the left. Thus p is at least 2, divides 29N and satisfies p² ≤ 29N. Each column (a,b,c,a+b−c) of the left factor has all entries between 0 and p because the primitive direction s is positive and As = p1. The identity gh = 29p gives g = p, so 3a + 25b + c is a multiple of p. Those conditions alone determine the candidate columns used by this check.

There are 93 choices of (N,p). The published orientation in the first enumeration requires one weight to be coprime to 29. This broader loop also considers the redundant pair of weights 29 and 87 at N = 87. Their product is 29 × 87. Both are divisible by 29, which the modular rank argument already rules out. The extra case explains why the number of choices here exceeds 39 + 53 by one.

The upper left block of the target has determinant 29²N. A valid left factor therefore has an invertible leading block with three distinct columns. All unordered triples suffice. For each pair of columns the program computes the four Cramer numerators of the coordinate belonging to the third column. If these include both signs, no common nonzero denominator can give four nonnegative coefficients. This discards the entire group without iterating over each third column. For all remaining triples the program checks nonsingularity, integrality and nonnegativity. The fourth row follows from the common affine relation. Column entries in the exclusion run are at most 31 and target entries at most 524, well within the range of signed 64-bit determinant calculations. All computations use integers.

The candidate pools contain 1,668,175,400 triples before testing signs. The code visits 875,311,052 triples after the sign test, of which 860,404,419 are nonsingular. None yields a product. It also excludes N = 29 and verifies all sixteen entries of a valid product at each of eight positive controls, including 440 and 443. These controls test the acceptance path. The original suite verifies all 634 positive certificates on the two intervals.

This audit still depends on the structural reduction to h = 29, the positivity of the directions and the affine identities. It avoids the specific determinant value and modular filter used in the original finite enumeration. It is an additional implementation by Astra, separate from the checks Fable reported.

## Interpreting the computations

Each entry in extra29.json is represented by an integer key N and a pair of nonnegative matrices A, B in row order. The program uses the string form of each key when reading JSON. It checks every entry of AB against the directly constructed target. For exclusions, complete29.py solves for the missing factor by Cramer's rule after filtering the proposed inner columns or rows by the necessary determinant. Removing a proposed exception from the list would require supplying a product for it. Adding an incorrect exception would cause the exhaustive test to fail.

Run the supplied scripts without optimization. The command above makes no intentional changes to the data. The --write switch of order32.py is for regenerating those inputs in a separate working copy only. The hashes cover the distributed files, excluding the manifest itself. The source compiles independently of the checks.

## Interior configurations and index examples

Run the following command from the extracted root. This part uses the Python standard library and a C++17 compiler. It reads the manuscript source and compiles in a temporary directory.

    python3 -B run_interior.py

The runner verifies the recorded checksums, compares the program output to the files next to the programs, tests printed products, and runs the index-ten replay. Keep the relative paths intact. To repeat all parts use these four commands from a fresh extraction with Python 3.12, SymPy 1.14.0 and g++ or clang++ installed.

    python3 -B run_checks.py
    python3 -B run_extra_check.py
    python3 -B run_interior.py
    python3 -B checks/observations.py

| Section | Check under checks/ | What the check establishes |
|---|---|---|
| 14–15 | interior/check.py | Checks 5,090 constructed products and compares all 2,694 intermediate lattices in 252 small instances to the predicted distributions of the three direction invariants. The general theorem relies on its proof. |
| 16 | interior/crosscheck.py | Tests the two formula thresholds and the single negative entry. Enumerates right factors under the direction constraints in the hand proof. |
| 16–17 | interior/printed.py | Reads the five displayed products from src/main.tex, checks the nonnegative factors, and verifies the transformation in Section 16. |
| 17 | index10/verify.py | Checks the planar lists, affine symmetries and the sharpness construction. |
| 18 | index10/initial.cpp, ten.py and replay.py | Exhausts the 107 parameters from 7 to 113, verifies each of the 74 successes, matches all 32 additional exceptions besides 25 to the text, and checks all 13 rows of the printed table. A separate search tests 113. |
| 18 | index25/verify.py and certificates.json | Verifies 100 products, the linear and mixed increments, the residue thresholds, the three special parameters, and the final obstruction at 5657. The proof explains why the finite set covers the whole tail. |

The finite enumeration for Theorem 18.1 and the certificate bank for Proposition 18.2 are part of the evidence for the stated exact cutoffs. The programs do not check the general mathematical deductions, including Theorems 15.1 and 15.2 or Appendix A. These require mathematical review. No formal proof assistant is used.

## Appendix B

Run 'python3 -B checks/observations.py' and compare the output with checks/observations.txt. This uses the standard library. It checks 30 parameter pairs, including orders through 153, with integer arithmetic. The six-state test multiplies out the encoder and decoder counts, checks the two diagonal blocks of the first 30 powers, and sums the probabilities of all 21,844 pooled words of lengths one through seven by their common-denominator numerators. The proof establishes equality for arbitrary word lengths. The integer lower bound uses Lemma 14.1. As with the other computations, this test does not prove the general claims.

For Appendix B also run 'python3 -B checks/recovery.py' and compare with checks/recovery.txt. The script checks the length-four reconstruction, the equal-column special case, both indices and the exact labeled and unlabeled counts in Example B.2. All computations use integers. The leading 3 by 3 block has determinant 270. Thus every width-three factorization restricts to an invertible encoder on those rows. Its first three rows determine the decoder by the adjugate formula and the remaining encoder rows by affine coordinates. Relabeling permutes encoder columns and decoder rows together. The count concerns factor matrices, without counting assignments of individual draw outcomes.

The revised PDF was built with three passes of pdfLaTeX with shell escape disabled. Page breaks may differ across engines.
