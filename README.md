# PractRand

This is a fork of [PractRand](https://pracrand.sourceforge.net/), a library and command-line suite for statistically testing random number generators.  It started from pre0.95 and has since taken in most of 0.96.  The fork targets Linux and is updated to C++23.  It fixes many compiler and clang-tidy warnings and many upstream bugs, and its `RNG_test` runs faster.

## Relation to upstream

The test batteries, the RNGs, and the `RNG_test` options are 0.96's, so results differ from those of pre0.95.  RNG names that 0.96 renamed or removed, such as `ibaa8`, `rarns16`, and `xsm32`, no longer work.

The fork differs from 0.96 in these ways.

- It fixes bugs that 0.96 still has.  NS3 and DC7 no longer stop an expanded-battery run with "garbage p-value", and LBGP no longer crashes under `-te 20 -multithreaded`.  NS3's `hw:core` score is normalized correctly, and its `hw:all-` result prints a p-value that matches its R.  NS3's p-values account for the skew of its scores, so good generators no longer draw too many small ones on short or folded streams.  Folded FPF/64 results no longer depend on the reporting checkpoints.
- `-seed` with piped input also seeds the RNG that some tests use internally, so a piped run can be repeated exactly.
- `RNG_test` exits with status 1 when it aborts, including when piped input ends before `-tlmax`, where 0.96 often exits with status 0.
- sfc64 keeps the rotate of 24 from the published sfc version 4, where 0.96 changed it to 25.

## Requirements

- Linux on a little-endian CPU
- GCC with C++23 support, including `<print>` (tested with GCC 16)
- GNU Make
- [TestU01](https://simul.iro.umontreal.ca/testu01/tu01.html), only for `RNG_to_TestU01`

## Build

```sh
make -j $(nproc)
make install PREFIX=$HOME/.local
```

The Makefile builds with `-march=native`, so the binaries may not run on a different CPU.

`tools/RNG_to_TestU01` runs TestU01's batteries on a PractRand RNG.  Neither `make` nor `make install` builds it, so build it with `make tools/RNG_to_TestU01`.

Do not run `./configure`.  It is upstream's script, and it overwrites the Makefile.

## Usage

```sh
tools/RNG_test jsf32 -multithreaded -tlmax 1GB
tools/RNG_test jsf32 -multithreaded -te 1 -tlmax 1GB    # the expanded battery
some_generator | tools/RNG_test stdin64 -multithreaded
tools/RNG_test --list_recommended_rngs
tools/RNG_test -help
```

[How to Test with PractRand](https://www.pcg-random.org/posts/how-to-test-with-practrand.html) explains how to read the results.
