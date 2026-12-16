# Private verification of the first Hexagon preprint

Jennifer Voitle · IEPM · 16 December 2026

This supplement is for the research archive. Upload only the separate source ZIP to Hexagon.

## Scope

Astra wrote a separate C++17 checker using the six ranges and predictions in Fable's final report. The implementation reads no other verification code. Each test constructs the matrix, determines its nonnegative integer rank by exact search, and compares the answer to the stated rule. The 217 inputs comprise 206 distinct matrices because eleven Section 11 inputs occur in both samples. This is a finite cross-check. The general results rely on the proofs.

## Reproduction

From the extracted folder, run these commands with a C++17 compiler.

~~~sh
g++ -std=c++17 -O2 -Wall -Wextra order_three.cpp -o check
./check
~~~

Compare the output with results.txt. All six lines must match. The program exits on the first disagreement. It needs no external libraries or network access.

## Completeness of the finite test

Every input has three rows in a plane. The code checks that the first two rows project to independent vectors on coordinates one and three, and that all three rows lie in their span. In a width-two product both generator rows must belong to that plane. Each generator is used with a positive integer coefficient in some input row, which bounds it componentwise by that row. The code enumerates all possible first and last coordinates and determines the middle coordinate from the plane equation.

A nonzero nonnegative generator projects to a nonzero point in the closed first quadrant because projection is injective on the plane. Order the two generator rays by slope. In any nonnegative product all row projections lie between the two rays, including the boundary. The determinant inequalities enforce this necessary condition without division. For each surviving pair, Cramer's rule gives the unique coefficients of every row. The program requires nonnegative integral coefficients and checks every entry of any accepted product. Failure of this exhaustive search leaves rank three by the identity factorization. No symmetry of factors is used.

## Reference key for the 33-page draft

The two-prime matrix is Proposition 6.3. The simplex weights are in Proposition 10.2 and its numerical example is Example 10.3. The divisibility by the discriminant expression is equation (13.5). Some numbers in Fable's informal review differ from the source. The operational test for Proposition 6.3 includes the condition that c is even on the composite branch.

The file edits.diff gives the exact changes from the affiliation-corrected source to the upload source. The edits leave all numbered theorem, lemma, proposition and corollary statements unchanged. The original file is preserved separately.
