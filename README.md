# Reed-Solomon Codes Implementation in C

Implementation of Reed-Solomon encoding and decoding over $\mathbb{Z}/p\mathbb{Z}$.

The problem that coding theory tries to solve is the following: Suppose that we want to transmit
a message w across an unreliable channel. This means that this channel can introduce errors into
our message and the intended recipient will receive instead a corrupted message w′. How does this
recipient recover the original message w?

Coding theory mathematically models the following idea: add additional information to the message
w so that, even if errors are introduced during the transmission, the original message w can be recovered. The process of adding this additional information to w is called encoding while the process
of recovering w from the (potentially faulty) transmission of the encoding of w is called decoding.
Procedures for encoding and decoding together form a code.

## Files Included

- `main.c` — Implementation of Reed-Solomon encoding, error-free decoding, Welch-Berlekamp decoding, Cooley-Tukey FFT/IFFT, FFT-accelerated Welch-Berlekamp decoding, and Task 4.4 benchmarks.
- `finite_field_arithmetic.c` / `finite_field_arithmetic.h` — Provided finite field arithmetic library over $\mathbb{F}_p$.
- `Makefile` — Build script for compiling and running the program.

## Requirements

- `gcc` (C compiler)
- `make` (optional, for using the Makefile)

## How to Compile and Run

### Using `make` (recommended)

```bash
make
./main
```

## Notes

An AI assistant was used as a supplementary tool for debugging and clarifying theoretical concepts during development.
