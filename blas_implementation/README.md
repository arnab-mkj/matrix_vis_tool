# BLAS/LAPACK Implementation

A C++ reimplementation of the computational core of the Matrix Visualizer &
Eigen-Solver backend, using **LAPACK** and **BLAS** instead of the hand-rolled
numerical routines in [`complex_matrix.py`](../complex_matrix.py) and
[`matrix_visualization.py`](../matrix_visualization.py).

The **idea is unchanged**: take a square (possibly complex) matrix and return
its determinant, eigenvalues, and right eigenvectors. Only the engine changed.

## What maps to what

| Original (Python)                                   | Here (C++ / LAPACK / BLAS)                                  |
| --------------------------------------------------- | ----------------------------------------------------------- |
| `MatrixS.det()` — partial-pivot Gaussian elimination | `determinant()` — LAPACK **`zgetrf`** (LU), `det = ±∏ diag(U)` |
| `MatrixS.eigs()` — balancing + Hessenberg + QR        | `eigen()` — LAPACK **`zgeev`** (general complex eigensolver) |
| `Complex` class + `normalizeComplexVector()`          | `std::complex<double>` throughout                           |
| *(new)* trust-but-verify check                        | BLAS **`zgemv`** residual `‖A·v − λ·v‖ / ‖v‖`               |
| Flask JSON response                                   | `--json` output in the same shape                           |

Working on a complex general matrix, `zgeev` replaces the whole custom
eigen-pipeline (the original's eigenvector back-transformation was explicitly
noted as a weak point — LAPACK handles it correctly).

## Build

Install the dev package, then `make`:

```bash
# Debian / Ubuntu
sudo apt-get install liblapacke-dev

# Fedora / RHEL
sudo dnf install lapack-devel

# macOS (Homebrew) — or link -framework Accelerate instead
brew install lapack openblas
```

```bash
make          # builds ./matrix_eigen
make test     # runs the bundled examples/
make clean
```

On macOS with Accelerate:

```bash
make LDLIBS="-framework Accelerate"
```

## Usage

```bash
./matrix_eigen [--json] [matrix_file]
```

Reads from `matrix_file`, or from **stdin** if no file is given.

### Input format

```
N                 # the dimension
a11 a12 ... a1N   # N rows of N whitespace-separated entries
...
aN1 aN2 ... aNN
```

Entries may be real (`2`, `-1.5`) or complex (`1+2i`, `-3i`, `i`, `-i`).
`j` is accepted as an alias for the imaginary unit.

### Examples

```bash
$ ./matrix_eigen examples/3x3.txt
Matrix size : 3 x 3
Determinant : 4

Eigenvalues and eigenvectors (right):
  lambda[1] = 3.41421
    v = [ -0.5, 0.707107, -0.5 ]
    ||A v - lambda v|| / ||v|| = 2.92e-15
  ...
```

```bash
$ printf "2\n0 -i\ni 0\n" | ./matrix_eigen --json
{
  "size": 2,
  "determinant": "-1",
  "eigenvalues": ["1", "-1"],
  "eigenvectors": [
    ["-0.707107i", "0.707107"],
    ["0.707107", "-0.707107i"]
  ]
}
```

The `--json` output matches the shape the Flask `/calculate` endpoint returned
(`determinant`, `eigenvalues`, `eigenvectors`), so this binary can serve as a
drop-in compute core for that backend.

## Files

- `matrix_eigen.cpp` — the solver (parser, `zgetrf` determinant, `zgeev`
  eigensolver, `zgemv` residual check, human/JSON output).
- `Makefile` — build + `make test`.
- `examples/` — sample 2×2, 3×3, 4×4, and complex 2×2 matrices.

## Notes

- Eigenvectors from `zgeev` are returned with unit Euclidean norm; the printed
  phase is LAPACK's convention and may differ from the Python output by an
  overall unit-modulus factor (`e^{iθ}`), which does not change the eigenpair.
- The residual line is the BLAS self-check; values near machine epsilon
  (`~1e-15`) confirm the result.
