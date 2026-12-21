# Research contributions and AI use

## Exact exceptional sets for nonnegative integer rank under symmetric shifts

Jennifer Voitle directed the investigation, selected questions and coordinated the iterative testing and revision. OpenAI ChatGPT (Astra) and Anthropic Claude (Fable) contributed to discovery, proofs, computation, literature searches, writing and review. AI systems generated much of the mathematical text. These project credits describe the research process. They make no assertion of priority in the literature.

### Order four

Astra constructed the powers-of-29 example and obtained the least start of 440. Given the matrix and the question for N at least 14, Fable independently recovered 440 and listed the 50 further exceptions in that positive domain. Astra checked the list with a separate enumeration and extended it to the first nonnegative input, N = 13. Fable identified products of pairing 841 at 39 and 97. Astra obtained the explicit lift from 39 and the complete criterion for this pairing in Proposition 2.2.

Fable posed the single odd-prime question. Fable and Astra independently obtained the example for powers of three, up to isometry and relabeling. Fable also supplied the rectangle that shows why the interior argument needs strict positivity. Section 3 deals separately with a boundary point.

### The simplex, support and variable height

Fable contributed the sharpened gcd hypothesis, the height cost, the circulant, the even-modulus path construction, the order-eight examples and the initial tail result at height six. Both systems found the single-column change for composite moduli independently. Astra developed the odd-modulus repair and the exact support construction. Fable contributed a one-sided balance argument, the divisibility refinement, the sign bound and the comparison leading to the change of scale.

After pointing out a gap in a preliminary zero-direction argument, Fable supplied a repair for the case of pairing m. Astra obtained the exact denominator and the family realizing every divisor of m. Fable then gave a lattice-index proof of the stronger divisibility c | δ_N and of the identities for the two directions and their pairing. Astra gave a different proof by determinants in Proposition 4.2 and proved the additional conclusions P > 1 and gcd(P,m) = 1. These exclude a zero in either direction on supported inputs. Fable's first verdict had retained a possible second family with a zero direction for a fixed supported cofactor. Fable withdrew that claim after checking Proposition 4.2. Theorem 9.1 uses a single finite list in the intermediate case.

Astra proved the splitting lemma and the results for two growing prime powers and a fixed cofactor. Fable independently identified the supported-input dichotomy and the arithmetic distinction between the three regimes. Fable had left the general construction with two growing parts and the large-gcd existence step with a cofactor as conjectures in that review.

### Finite lists and examples

Fable observed that an earlier large-gcd construction ignored the last point. Astra proved the general large-gcd case, the exact finite list test, the scale bound, the column lattice characterization and the Gram family at modulus two. The two systems independently obtained finiteness, the sign inequality for the intermediate case, exclusion of zeros there, the odd cycle criterion, the subset obstruction at modulus two, the short-point certificate with threshold 49 and the count of 2,116 graphs. Fable supplied the coset description, Corollary 10.3, the original count of 320 points and the exact power transition for the Gram example at m = 6.

Astra constructed the 75 order-32 products and their lifts. Fable lowered the Gram sufficient start to 14,629,141 by allowing another divisor. The other sufficient start is 6,087,934. Neither value is claimed to be least.

Fable's ternary example prompted Section 13 and appears in Example 13.3. Astra proved the general singleton theorem and the ordered pair criterion in Theorem 13.2 and supplied Examples 13.4 and 13.5. Fable verified the singletons on the original example, derived a pair criterion in terms of congruences and supplied a different Gram construction for a pair. The first proof of that criterion incorrectly assumed a unimodular complementary block. The manuscript proves necessity directly from the row congruence. Fable knew the headlines about the denominators, determinant bound and ternary subsets before that pass. The later overlap on those questions is recorded as corroboration where applicable.

### Review and corrections

Fable's first verdict addressed the questions for Draft 2 before seeing the full standalone manuscript. It incorrectly asserted that the second index divides M. Theorem 8.6 shows that the index divides m. Example 13.5 realizes the second index 2 at m = 12 and M = 3, with absolute determinant 6. Fable reproduced that example using separate code in the second pass and withdrew the stronger restriction. The pair criterion survives this correction.

The second pass used Draft 3. Fable checked the five requested targets, ran the manuscript suite and wrote additional checks for Sections 2, 4, 7 and 13. This pass did not re-audit Sections 5, 6 and 11, recount the triples independently or verify the cited companion paper. The computational certificates used by the manuscript are in this supplement. The reviews were part of the AI-assisted research process. There has been no external peer review.

### Review of the 16 December arithmetic revision

Fable reported further hand checks on selected results, independent small-input calculations and a successful rerun of the manuscript suite. The new report covers parts of Sections 5, 6 and 11 that were outside the previous pass. It describes an independent brute-force verification for N = 13 through 34 in the order-four example for 29. The original files for those latest independent calculations are separate from this supplement. No claim of a full independent proof audit is made.

The 17 December revision incorporates Fable's suggestions about the introduction, notation, dependence on the companion paper, the three different starting values, and the size of the finite searches. Astra prepared the revisions and added the smaller-side enumeration in small_side29.cpp to check every sporadic exclusion in Proposition 2.2. The mathematical scope and limitations of that check are recorded in REPRODUCE.md. Both systems had access to the existing manuscript and the new enumeration is an informed cross-check. This is an AI-assisted internal review.

### Revision of 18 December 2026

This revision preserves the main proofs and numbering of Sections 2–13. It brings together the project's work on the constant directions, the comparison of rank sequences, the one-negative-entry example, the obstruction at index five and two realizations of the powers of five. The appendix describes a finite construction for the two-sided interior problem. Astra assembled the manuscript, adapted the proofs, linked the lower bound at index ten to the general description, and added checks of the typeset tables.

The earlier exchanges with Fable included the geometry at index five, the difference between the two rank sequences and the index-25 example with a sufficient start at 15625. That work preceded the present sharp cutoff of 5658 and the full comparison theorem. It does not amount to an independent audit of this revision. The proof of the comparison theorem, the new cutoffs and minimality claims, and the general table in the appendix should be reviewed on their own terms. The historical comments above apply to the drafts they name. External review and a comprehensive priority check remain open.

### Revision of 19 December 2026

Jennifer Voitle asked for applications and connections with sparse observations and spectral methods. ChatGPT constructed the paired shifts in Appendix B, derived the observation argument, the two-state recovery result and the fixed-draw factorizations, and wrote the finite checks. This work is subsequent to Fable's review of the December 18 text. The revised sections distinguish the previous results of the companion paper, clarify seed order and divisor choices, sharpen the coordinate and boundary explanations, and identify the relevant files in the full supplement. The earlier AI proof review relied on the cited minimum-order and multiplier results of the companion paper. It excluded priority. The application, literature comparisons and new wording have not had independent review. No authorship of the new appendix is attributed to Fable.

### Second revision of 19 December 2026

At Jennifer Voitle’s request, Claude (Opus 5) reviewed Appendix B separately after the 18 December review. Opus derived recovery from length-four words when the visible columns differ and suggested comparing the two difference lattices and stating the draw-size dependence prominently. Astra reran the three review programs, checked the derivations, counted the admissible hidden blocks when the columns agree (including the single choice at r = 2), and supplied exact supplementary checks. The new wording has not been externally reviewed. The six labeled solutions in the smallest case are one count-matrix solution up to message permutations. No universal rank-four upper bound at every admissible shift is asserted. The earlier sections retain their results. Section 19 adds a question about larger message gaps. No empirical application is part of this manuscript.

### Submission copy of 20 December 2026

Astra made the dimension and form assumptions of Sections 14 and 15 explicit in the abstract and changed the title-page date. Everything after the abstract is identical to the second 19 December revision. The computational files are unchanged.

### Editorial revision of 20 December 2026

Jennifer Voitle requested greater prominence for the application in Appendix B. Following Neon’s blind AI review, ChatGPT revised the abstract, opening motivation, guide to the proofs and Section 19. The discussion distinguishes observed entropy rates from the minimum message alphabet for exact one-step simulation with fixed draws. Appendix B and its theorem statements are unchanged. The proof of Corollary 15.3 specifies the divisibility hypothesis. Sections 2, 3, 7, 15 and 18 include local proof clarifications. The negative sign in the third row of Proposition 18.2 was already correct in the source. No computational data or programs changed. This revision has not received external peer review.

### Revision 3 of 20 December 2026

Jennifer Voitle requested an explanation of why 439 matters for optimization. Neon (Gemini) suggested the arithmetic and geometric interpretation. ChatGPT derived the restricted feasibility margins, added the real triangle construction and the signed integral product, and wrote margin29.py to verify the comparison and the two alternative splits. The earlier programs and certificates are unchanged.

### Revision 4 of 21 December 2026

Following Jennifer Voitle’s discussion of Neon’s graphic, ChatGPT derived the common-factor midpoint example, drew Figure 1 and supplied the rational check. The text distinguishes the obstruction for one fixed factor from the exhaustive proof and the permanent obstruction for powers of 29. No theorem or prior verification program changed.
