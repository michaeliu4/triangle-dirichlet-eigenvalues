# Which three Dirichlet eigenvalues determine a triangle?

Computational supplement, version 1.0.0

This repository contains the 30 regional verification programs for the first three eigenvalues, their exact input data, and the analytic estimates that connect the computations to the Dirichlet spectrum. It also includes the scalar bounds for the two counterexample constructions and a script for Figure 2.

Start with the [guide to the proof](GUIDE.md). Each numbered group corresponds to a row of the table in Section 4 of the paper. The [index of analytic notes](analytic/INDEX.md) lists the individual arguments. To read the formulas offline, [download the tagged archive](https://github.com/michaeliu4/triangle-dirichlet-eigenvalues/archive/refs/tags/v1.0.0.zip), extract it, and open `notes.html` in a browser. The Markdown files are authoritative.

## What the programs check

Each [regional calculation](checks.json) bounds quantities over an entire parameter region using exact or outward-rounded arithmetic. The proofs of spectral isolation, derivative estimates and control of omitted modes are in the analytic notes. Floating-point eigensolves propose trial coefficients. Three programs use stored integer coefficients so that reproducing those searches is unnecessary.

## Requirements and commands

Use Python 3.12, NumPy, SciPy and SymPy, and GNU C++17 with OpenMP support. The underlying verifiers were replayed with Python 3.12.16, NumPy 2.3.5, SciPy 1.18.1 and GCC 15.2.0. The supporting symbolic scalar check also runs with SymPy 1.14.0. Install the Python packages in an environment with `python3 -m pip install -r requirements.txt`. For these tested Python package versions use `python3 -m pip install -r requirements-tested.txt`. Other versions may work. All assertions must pass. The C++ programs invoke `g++` on PATH. On macOS, Apple’s `g++` may be Clang. Ensure that `g++` resolves to GNU C++ with OpenMP. The thin-arm kernels require signed-integer-overflow instrumentation. Do not disable assertions or remove overflow checks. Compiler/environment failures are failed reproductions, not accepted certificates.

Run these commands from the repository root.

```sh
python3 run.py --list
python3 run.py --validate
python3 run.py --scalar
python3 run.py --check triangle_inner_compressions
python3 run.py --all
```

`--validate` checks file integrity, syntax, data types, array shapes and their source bindings without running spectral calculations. `--scalar` runs the exact scalar checks and compares the included angular and thin-kernel outputs with every required table entry. `--all` reruns all 30 primary programs, then checks the newly generated angular output and both newly captured thin-kernel outputs, together with the scalar checks. The narrow-cap computations can be expensive. Run checks serially. The launcher sets numerical-library and OpenMP thread counts to one, enables assertions, stops on an error, and writes fresh output under `generated-output/`. It neither changes the proof sources nor requires network access.

The two supporting scalar programs `scalar/triangle_pointed_support.py` and `scalar/triangle_airy_log_cone.py` run with `--scalar` and `--all`, and can also be run directly. Their formulas are detailed in the corresponding analytic notes. Their broader asymptotic conclusions are not additional global inputs to the main theorem.

## Figure 2

The optional script `airy-illustration.py` uses SciPy to evaluate the matching equation in Section 2 on a grid of 41 base positions, including the limiting endpoint. It locates the two intersections with the horizontal line at 1.86. The graph illustrates the argument. No inequality in the proof uses these numerical values.

## Contents and limitations

- `analytic/`: detailed local arguments, infinite-dimensional transfers, parameter ranges and explicit finite inequalities. Original equation numbering and most local filenames are retained for cross-reference. The index identifies the excerpts.
- `verification/`: the 30 primary verifier sources, their C++ companions and the pinned-witness loader. The three accepted corrected proposal sources replace their earlier versions. Their verification thresholds, grids and analytic target bounds are unchanged.
- `witnesses/`: five compressed NPZ files containing signed integer arrays (not pickles), metadata binding each to the exact source, and the two reference raw integer kernel outputs.
- `scalar/`: exact rational comparisons, angular-output checks and thin-wedge table comparisons.
- `reference-output/`: the actual angular integer output needed for the isolated table check. It is reference evidence, not a replacement for rerunning its generator.
- `SHA256SUMS`: integrity manifest for this distribution. Use this to check file integrity.

## Reproduction record

All 30 regional verifiers have passing runs with assertions enabled. The distributed Python verifier files and their five C++ companions were compared byte for byte with the sources used for those runs. Of the 30 programs, 27 passed without changes. The remaining three passed after corrections to the construction of trial functions or trial values. The thresholds, grids and arithmetic tests were kept fixed. The corrected thin-arm programs first construct the low-mode space before an in-place factorization. The broad program starts from the Rayleigh quotient of the aligned vector. For these three runs the included integer coefficients let readers skip the floating-point search.

On one Apple silicon machine, the recorded elapsed times for the 30 successful checks sum to about 125 minutes. This is a guide to cost. Hardware, library versions and the use of fixed trial coefficients affect the time. There is no reliable peak-memory measurement for the complete collection.

The assembled distribution has also passed the file and witness checks, all ten scalar and table checks, and two regional reruns (equilateral compressions and the frozen-sector tail). The full collection was run before packaging. The new launcher has not been tested in a single continuous 30-program run. File integrity and successful executions address the finite inequalities only. The arguments for controlling omitted modes and identifying the true spectrum are in the analytic notes.

Some notes also discuss earlier ratio cutoffs and attempts at global reconstruction. Only the regional statements identified in the guide are used. The main paper gives the global winding argument and the proof of parity on the isosceles boundary.
