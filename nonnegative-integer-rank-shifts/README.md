# Nonnegative integer rank under shifts: verification

Supporting material for the preprint

> Jennifer Voitle, *Exceptional growth and sharp dimensions for nonnegative integer rank under shifts*, preprint, 16 December 2026, [hexagon:2612.02963](https://hexagonmath.org/2612.02963).

The proofs in the paper do not depend on this code. It is an independent finite cross-check of the order-three examples: a C++17 program that computes the nonnegative integer rank of each matrix by exhaustive search and compares it with the rule stated in the paper (217 tests on 206 distinct matrices, 0 disagreements).

## Contents

| Path | What it is |
|---|---|
| `verification.zip` | The verification archive exactly as produced on 16 December 2026. |
| `verification/` | The same five files, unpacked. Its `README.md` explains the method and the reference key to the paper. (It was first written as an internal archive note, hence the title "Private verification".) |
| `verification/order_three.cpp` | The checker. |
| `verification/results.txt` | Expected output. |
| `verification/edits.diff` | Wording changes between the internal draft and the uploaded source. No numbered statement changed. |
| `verification/SHA256SUMS.txt` | SHA-256 checksums of the files above and of the paper source. |
| `source/main.tex` | The LaTeX source as uploaded, included so every checksum can be verified. |

## Run the check

```sh
cd verification
g++ -std=c++17 -O2 -Wall -Wextra order_three.cpp -o check
./check
```

The six output lines must match `results.txt`. No external libraries or network access are needed.

## Verify the checksums

```sh
cd verification
cp ../source/main.tex .
sha256sum -c SHA256SUMS.txt
rm main.tex
```

## AI use

AI systems (OpenAI's ChatGPT and Anthropic's Claude) were used extensively for discovery, proofs, writing, programming and checking. See the disclosure section of the paper.
