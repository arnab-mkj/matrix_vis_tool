// matrix_eigen.cpp
//
// C++/LAPACK/BLAS reimplementation of the computational core of the
// Matrix Visualizer & Eigen-Solver backend (matrix_visualization.py +
// complex_matrix.py).
//
// It keeps the ORIGINAL IDEA intact:
//   * accept a square matrix whose entries may be complex (e.g. "1+2i",
//     "-3i", "2"),
//   * compute the determinant,
//   * compute all eigenvalues and (right) eigenvectors,
//   * print the results (human-readable, or JSON with --json so it can act
//     as a drop-in compute core for the Flask `/calculate` endpoint).
//
// What changed is the ENGINE. The hand-rolled Gaussian elimination
// (MatrixS.det) and the custom balancing + Hessenberg + shifted-QR
// eigensolver (MatrixS.eigs) are replaced by battle-tested library calls:
//
//   determinant            -> LAPACK zgetrf (LU with partial pivoting),
//                             det = (+/-) * prod(diag(U))
//   eigenvalues/vectors    -> LAPACK zgeev (general complex eigensolver)
//   A*v = lambda*v residual -> BLAS  zgemv (matrix-vector product)
//
// Build:  see Makefile  (g++ ... -llapacke -llapack -lblas)
//
// -----------------------------------------------------------------------

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

// Tell LAPACKE to use std::complex<double> as its complex type instead of
// the C99 `double _Complex`. The two are binary compatible, and this lets
// us use std::complex arithmetic throughout.
#define LAPACK_COMPLEX_CUSTOM
typedef std::complex<float>  lapack_complex_float;
typedef std::complex<double> lapack_complex_double;

#include <lapacke.h>
#include <cblas.h>

using cdouble = std::complex<double>;

// ---------------------------------------------------------------------------
// Input parsing: a small complex-number parser, matching the kinds of values
// the original backend received (plain reals and complex literals a+bi).
// ---------------------------------------------------------------------------

static std::string strip(std::string s) {
    s.erase(std::remove_if(s.begin(), s.end(),
                           [](unsigned char c) { return std::isspace(c); }),
            s.end());
    return s;
}

// Parse one token into a complex number. Accepts:
//   "2", "-1.5", "i", "-i", "3i", "-2.5i", "1+2i", "1-2i", "-3+4i", "j" forms.
static cdouble parseComplex(const std::string& raw) {
    std::string s = strip(raw);
    if (s.empty()) return {0.0, 0.0};

    // Accept 'j' as an alias for the imaginary unit as well.
    bool hasImag = (s.back() == 'i' || s.back() == 'j');
    if (!hasImag) {
        try {
            return {std::stod(s), 0.0};
        } catch (...) {
            throw std::runtime_error("cannot parse number '" + raw + "'");
        }
    }

    // Drop the trailing i/j. What remains is the imaginary coefficient,
    // possibly prefixed by a real part: "a+b", "a-b", "b", "", "+", "-".
    std::string t = s.substr(0, s.size() - 1);

    // Find a sign that separates the real part from the imaginary part.
    // Skip a leading sign and skip signs that belong to an exponent (e+/e-).
    int split = -1;
    for (size_t k = 1; k < t.size(); ++k) {
        if ((t[k] == '+' || t[k] == '-') && t[k - 1] != 'e' && t[k - 1] != 'E')
            split = static_cast<int>(k);
    }

    auto toImag = [&](const std::string& im) -> double {
        if (im.empty() || im == "+") return 1.0;
        if (im == "-") return -1.0;
        return std::stod(im);
    };

    try {
        if (split < 0) {
            return {0.0, toImag(t)};
        }
        std::string reStr = t.substr(0, split);
        std::string imStr = t.substr(split);  // keeps its sign
        double re = reStr.empty() ? 0.0 : std::stod(reStr);
        return {re, toImag(imStr)};
    } catch (...) {
        throw std::runtime_error("cannot parse complex number '" + raw + "'");
    }
}

// Read a matrix. Input format (from a file or stdin):
//   first integer  : N   (the dimension)
//   then N*N tokens: the entries, row by row (whitespace separated)
static std::vector<cdouble> readMatrix(std::istream& in, int& n) {
    if (!(in >> n)) throw std::runtime_error("could not read matrix size N");
    if (n <= 0)  throw std::runtime_error("matrix size must be positive");
    if (n > 1000) throw std::runtime_error("matrix size too large (max 1000)");

    std::vector<cdouble> A(static_cast<size_t>(n) * n);
    for (size_t idx = 0; idx < A.size(); ++idx) {
        std::string tok;
        if (!(in >> tok))
            throw std::runtime_error("not enough matrix entries (need N*N)");
        A[idx] = parseComplex(tok);
    }
    return A;
}

// ---------------------------------------------------------------------------
// Pretty-printing of complex numbers, echoing complex_matrix.Complex.__str__.
// ---------------------------------------------------------------------------

static std::string fmt(double x) {
    if (std::abs(x) < 1e-12) x = 0.0;  // kill -0 and tiny noise
    std::ostringstream os;
    os << x;
    return os.str();
}

static std::string fmtComplex(const cdouble& c) {
    double re = c.real(), im = c.imag();
    if (std::abs(re) < 1e-10) re = 0.0;
    if (std::abs(im) < 1e-10) im = 0.0;

    if (im == 0.0) return fmt(re);
    std::string ims = (im == 1.0) ? "i"
                    : (im == -1.0) ? "-i"
                    : fmt(im) + "i";
    if (re == 0.0) return ims;
    std::string sign = (im > 0.0) ? "+" : "";
    return fmt(re) + sign + ims;
}

// JSON string escaping is trivial here (our tokens contain no quotes),
// so we just wrap the formatted value in quotes.
static std::string jstr(const std::string& s) { return "\"" + s + "\""; }

// ---------------------------------------------------------------------------
// Determinant via LAPACK LU factorization (zgetrf).
//   A = P * L * U  =>  det(A) = det(P) * prod(diag(U))
// This is the library-backed analogue of MatrixS.det()'s partial-pivot
// Gaussian elimination.
// ---------------------------------------------------------------------------

static cdouble determinant(const std::vector<cdouble>& A, int n) {
    std::vector<cdouble> lu = A;  // zgetrf overwrites its input
    std::vector<lapack_int> ipiv(n);

    lapack_int info = LAPACKE_zgetrf(LAPACK_ROW_MAJOR, n, n, lu.data(), n,
                                     ipiv.data());
    if (info < 0)
        throw std::runtime_error("zgetrf: illegal argument " +
                                 std::to_string(-info));
    if (info > 0)
        return {0.0, 0.0};  // U has a zero on the diagonal => singular

    cdouble det(1.0, 0.0);
    for (int i = 0; i < n; ++i) {
        det *= lu[static_cast<size_t>(i) * n + i];
        // ipiv is 1-based; a swap of row i flips the sign of the determinant.
        if (ipiv[i] != i + 1) det = -det;
    }
    return det;
}

// ---------------------------------------------------------------------------
// Eigenvalues and right eigenvectors via LAPACK zgeev.
// Replaces MatrixS.eigs() (balancing + Hessenberg + shifted QR).
// eigenvectors[j] is the eigenvector for eigenvalues[j].
// ---------------------------------------------------------------------------

static void eigen(const std::vector<cdouble>& A, int n,
                  std::vector<cdouble>& eigenvalues,
                  std::vector<std::vector<cdouble>>& eigenvectors) {
    std::vector<cdouble> a = A;         // zgeev overwrites its input
    std::vector<cdouble> w(n);          // eigenvalues
    std::vector<cdouble> vr(static_cast<size_t>(n) * n);  // right eigenvectors

    lapack_int info = LAPACKE_zgeev(LAPACK_ROW_MAJOR,
                                    'N',          // no left eigenvectors
                                    'V',          // compute right eigenvectors
                                    n, a.data(), n,
                                    w.data(),
                                    nullptr, 1,   // VL unused
                                    vr.data(), n);
    if (info < 0)
        throw std::runtime_error("zgeev: illegal argument " +
                                 std::to_string(-info));
    if (info > 0)
        throw std::runtime_error("zgeev: QR iteration failed to converge "
                                 "(eigenvalues 1.." + std::to_string(info) +
                                 " did not converge)");

    eigenvalues.assign(w.begin(), w.end());

    // In row-major storage, eigenvector j occupies column j of VR:
    // element (row i, col j) = vr[i*n + j].
    eigenvectors.assign(n, std::vector<cdouble>(n));
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
            eigenvectors[j][i] = vr[static_cast<size_t>(i) * n + j];
}

// ---------------------------------------------------------------------------
// BLAS sanity check: for each eigenpair (lambda, v) compute ||A*v - lambda*v||
// using zgemv (general matrix-vector multiply). A tiny residual confirms the
// LAPACK result. This is the "keep the idea, trust but verify" step.
// ---------------------------------------------------------------------------

static double residual(const std::vector<cdouble>& A, int n,
                       const cdouble& lambda, const std::vector<cdouble>& v) {
    std::vector<cdouble> Av(n, cdouble(0.0, 0.0));
    const cdouble alpha(1.0, 0.0), beta(0.0, 0.0);

    // Av = alpha * A * v + beta * Av
    cblas_zgemv(CblasRowMajor, CblasNoTrans, n, n,
                &alpha, A.data(), n,
                v.data(), 1,
                &beta, Av.data(), 1);

    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; ++i) {
        num += std::norm(Av[i] - lambda * v[i]);  // |A v - lambda v|^2
        den += std::norm(v[i]);
    }
    if (den < 1e-30) return std::sqrt(num);
    return std::sqrt(num / den);
}

// ---------------------------------------------------------------------------
// Output
// ---------------------------------------------------------------------------

static void printHuman(const std::vector<cdouble>& A, int n,
                       const cdouble& det,
                       const std::vector<cdouble>& eigvals,
                       const std::vector<std::vector<cdouble>>& eigvecs) {
    std::cout << "Matrix size : " << n << " x " << n << "\n";
    std::cout << "Determinant : " << fmtComplex(det) << "\n\n";
    std::cout << "Eigenvalues and eigenvectors (right):\n";
    for (int j = 0; j < n; ++j) {
        std::cout << "  lambda[" << (j + 1) << "] = " << fmtComplex(eigvals[j])
                  << "\n";
        std::cout << "    v = [ ";
        for (int i = 0; i < n; ++i) {
            std::cout << fmtComplex(eigvecs[j][i]);
            if (i + 1 < n) std::cout << ", ";
        }
        std::cout << " ]\n";
        std::cout << "    ||A v - lambda v|| / ||v|| = "
                  << residual(A, n, eigvals[j], eigvecs[j]) << "\n";
    }
}

static void printJson(int n, const cdouble& det,
                      const std::vector<cdouble>& eigvals,
                      const std::vector<std::vector<cdouble>>& eigvecs) {
    // Mirrors the JSON the Flask /calculate endpoint returned:
    //   { "determinant": "...", "eigenvalues": [...], "eigenvectors": [[...]] }
    std::cout << "{\n";
    std::cout << "  \"size\": " << n << ",\n";
    std::cout << "  \"determinant\": " << jstr(fmtComplex(det)) << ",\n";

    std::cout << "  \"eigenvalues\": [";
    for (int j = 0; j < n; ++j) {
        std::cout << jstr(fmtComplex(eigvals[j]));
        if (j + 1 < n) std::cout << ", ";
    }
    std::cout << "],\n";

    std::cout << "  \"eigenvectors\": [\n";
    for (int j = 0; j < n; ++j) {
        std::cout << "    [";
        for (int i = 0; i < n; ++i) {
            std::cout << jstr(fmtComplex(eigvecs[j][i]));
            if (i + 1 < n) std::cout << ", ";
        }
        std::cout << "]";
        if (j + 1 < n) std::cout << ",";
        std::cout << "\n";
    }
    std::cout << "  ]\n";
    std::cout << "}\n";
}

// ---------------------------------------------------------------------------
// main
// ---------------------------------------------------------------------------

static void usage(const char* prog) {
    std::cerr <<
        "Usage: " << prog << " [--json] [matrix_file]\n"
        "\n"
        "Reads a square (possibly complex) matrix and prints its determinant,\n"
        "eigenvalues and right eigenvectors, computed with LAPACK/BLAS.\n"
        "\n"
        "Input format (file or stdin):\n"
        "  N\n"
        "  a11 a12 ... a1N\n"
        "  ...\n"
        "  aN1 aN2 ... aNN\n"
        "\n"
        "Entries may be real (\"2\", \"-1.5\") or complex (\"1+2i\", \"-3i\", \"i\").\n"
        "\n"
        "Options:\n"
        "  --json   emit results as JSON (same shape as the Flask backend)\n"
        "  -h       show this help\n";
}

int main(int argc, char** argv) {
    bool json = false;
    std::string file;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--json")      json = true;
        else if (arg == "-h" || arg == "--help") { usage(argv[0]); return 0; }
        else if (!arg.empty() && arg[0] == '-') {
            std::cerr << "Unknown option: " << arg << "\n";
            usage(argv[0]);
            return 2;
        } else {
            file = arg;
        }
    }

    try {
        int n = 0;
        std::vector<cdouble> A;
        if (file.empty()) {
            A = readMatrix(std::cin, n);
        } else {
            std::ifstream f(file);
            if (!f) throw std::runtime_error("cannot open file '" + file + "'");
            A = readMatrix(f, n);
        }

        cdouble det = determinant(A, n);

        std::vector<cdouble> eigvals;
        std::vector<std::vector<cdouble>> eigvecs;
        eigen(A, n, eigvals, eigvecs);

        if (json) printJson(n, det, eigvals, eigvecs);
        else      printHuman(A, n, det, eigvals, eigvecs);
    } catch (const std::exception& e) {
        if (json) std::cout << "{\n  \"error\": " << jstr(e.what()) << "\n}\n";
        else      std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
