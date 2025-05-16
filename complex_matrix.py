import math
import cmath
import random
import numpy as np

class Complex:
    def __init__(self, re, im=0):
        self.re = float(re)
        self.im = float(im)

    def mag2(self):
        return self.re * self.re + self.im * self.im

    def abs(self):
        return math.sqrt(self.mag2())

    def conj(self):
        return Complex(self.re, -self.im)

    def add(self, that):
        return Complex(self.re + that.re, self.im + that.im)

    def sub(self, that):
        return Complex(self.re - that.re, self.im - that.im)

    def mul(self, that):
        return Complex(
            self.re * that.re - self.im * that.im,
            self.re * that.im + self.im * that.re
        )

    def div(self, that):
        r2 = that.mag2()
        return Complex(
            (self.re * that.re + self.im * that.im) / r2,
            (self.im * that.re - self.re * that.im) / r2
        )

    def sin(self):
        return Complex(
            math.sin(self.re) * math.cosh(self.im),
            math.cos(self.re) * math.sinh(self.im)
        )

    def cos(self):
        return Complex(
            math.cos(self.re) * math.cosh(self.im),
            -math.sin(self.re) * math.sinh(self.im)
        )

    def log(self):
        return Complex(
            0.5 * math.log(self.mag2()),
            math.atan2(self.im, self.re)
        )

    def atan(self):
        d = self.re * self.re + (1.0 - self.im) * (1.0 - self.im)
        if not math.isfinite(d):
            return Complex((1 if self.re > 0 else -1) * (0.5 * math.pi), 0)
        t1 = Complex(
            (1.0 - self.mag2()) / d,
            -2.0 * self.re / d
        ).log()
        return Complex(-0.5 * t1.im, 0.5 * t1.re)

    def sqrt(self):
        m = self.abs()
        s = 1.0 if self.im > 0 else -1.0
        return Complex(
            math.sqrt(0.5 * (m + self.re)),
            s * math.sqrt(0.5 * (m - self.re))
        )

    def __str__(self):
        re = str(self.re)
        im = str(self.im)
        if im[0] != '-':
            im = '+' + im
        return f"{re}{im}i"

    def toFixed(self, n):
        re = f"{self.re:.{n}f}"
        im = f"{self.im:.{n}f}"
        if im[0] != '-':
            im = '+' + im
        return f"{re}{im}i"

def toReal(x):
    if isinstance(x, (int, float)):
        return x
    if isinstance(x, Complex):
        return x.re
    return [toReal(xi) for xi in x]

def normComplexVector(v):
    sumsqr = 0.0
    for vi in v:
        sumsqr += vi.mag2()
    return math.sqrt(sumsqr)

def normalizeComplexVector(v):
    sumsqr = Complex(0)
    maxv = Complex(0)
    for vi in v:
        m2 = vi.mul(vi.conj())
        sumsqr = sumsqr.add(m2)
        if vi.abs() > maxv.abs():
            maxv = vi
    if maxv.abs() != 0.0:
        m = Complex(maxv.abs()).div(sumsqr.sqrt().mul(maxv))
        v = [vi.mul(m) for vi in v]
        m = Complex(1.0 if v[-1].re >= 0.0 else -1.0)
        v = [vi.mul(m) for vi in v]
    return v

class MatrixS:
    def __init__(self, N, diag=0.0):
        self.N = N
        self.v = [[Complex(diag) if i == j else Complex(0.0) for j in range(N)] for i in range(N)]

    def toPython(self):
        res = [f"[{','.join(str(self.v[i][j].re) for j in range(self.N))}]" for i in range(self.N)]
        return f"[{','.join(res)}]"

    def toOctave(self):
        res = [','.join(str(self.v[i][j].re) for j in range(self.N)) for i in range(self.N)]
        return f"[{';&nbsp;'.join(res)}]"

    def resize(self, N):
        res = MatrixS(N)
        mN = min(res.N, self.N)
        for i in range(mN):
            for j in range(mN):
                res.v[i][j] = self.v[i][j]
        return res

    def toComplex(self):
        res = self.copy()
        for i in range(self.N):
            for j in range(self.N):
                if not isinstance(res.v[i][j], Complex):
                    res.v[i][j] = Complex(res.v[i][j])
        return res

    def toReal(self):
        res = self.copy()
        for i in range(self.N):
            for j in range(self.N):
                if isinstance(res.v[i][j], Complex):
                    res.v[i][j] = res.v[i][j].re
        return res

    def copy(self):
        res = MatrixS(self.N)
        for i in range(self.N):
            for j in range(self.N):
                res.v[i][j] = self.v[i][j]
        return res

    def mul(self, that):
        res = MatrixS(self.N)
        for i in range(self.N):
            for j in range(self.N):
                res.v[i][j] = 0.0
                for k in range(self.N):
                    res.v[i][j] += self.v[i][k] * that.v[k][j]
        return res

    def cmul(self, that):
        res = MatrixS(self.N)
        for i in range(self.N):
            for j in range(self.N):
                v = Complex(0)
                for k in range(self.N):
                    v = v.add(self.v[i][k].mul(that.v[k][j]))
                res.v[i][j] = v
        return res

    def cvecmul(self, v):
        res = [Complex(0) for _ in range(self.N)]
        for i in range(self.N):
            s = Complex(0)
            for j in range(self.N):
                s = s.add(self.v[i][j].mul(v[j]))
            res[i] = s
        return res

    def transpose(self):
        res = MatrixS(self.N)
        for i in range(self.N):
            for j in range(self.N):
                res.v[i][j] = self.v[j][i]
        return res

    def determinant(self):
        EPSILON = 1e-12
        M = [row[:] for row in self.toComplex().v]
        d = Complex(1)
        for i in range(self.N):
            P = M[i]
            maxj, maxv = i, P[i].abs()
            for j in range(i + 1, self.N):
                if M[j][i].abs() > maxv:
                    maxj, maxv = j, M[j][i].abs()
            if maxj != i:
                for k in range(i, self.N):
                    M[i][k], M[maxj][k] = M[maxj][k], M[i][k]
                d = d.mul(Complex(-1))
            d = d.mul(P[i])
            if maxv < EPSILON:
                return d
            for j in range(i + 1, self.N):
                Q = M[j]
                if Q[i].abs() > EPSILON:
                    m = Q[i].div(P[i])
                    for k in range(i + 1, self.N):
                        Q[k] = Q[k].sub(m.mul(P[k]))
        return d

    def _eigenBalance(self, U=None):
        v = self.v
        while True:
            last = True
            for i in range(self.N):
                r, c = 0.0, 0.0
                for j in range(self.N):
                    if j != i:
                        c += abs(v[j][i])
                        r += abs(v[i][j])
                if c == 0.0 or r == 0.0:
                    continue
                g = 0.5 * r
                f, s = 1.0, c + r
                while c < g:
                    f *= 2.0
                    c *= 4.0
                g = r * 2.0
                while c > g:
                    f /= 2.0
                    c /= 4.0
                if (c + r) / f < 0.95 * s:
                    last = False
                    for j in range(self.N):
                        v[i][j] /= f
                        v[j][i] *= f
                    if U is not None:
                        for j in range(self.N):
                            U[j][i] *= f
            if last:
                break

    def _eigenToHessenberg(self, U=None):
        v = self.v
        for i in range(1, self.N):
            maxj, maxv = i, 0.0
            for j in range(i, self.N):
                if abs(v[j][i - 1]) > abs(maxv):
                    maxv, maxj = v[j][i - 1], j
            if maxj != i:
                for j in range(self.N):
                    v[maxj][j], v[i][j] = v[i][j], v[maxj][j]
                    v[j][maxj], v[j][i] = v[j][i], v[j][maxj]
                if U is not None:
                    for j in range(self.N):
                        U[j][maxj], U[j][i] = U[j][i], U[j][maxj]
            if abs(maxv) < 1e-12:
                continue
            for j in range(i + 1, self.N):
                m = v[j][i - 1] / maxv
                for k in range(self.N):
                    v[j][k] -= m * v[i][k]
                    v[k][i] += m * v[k][j]
                if U is not None:
                    for k in range(self.N):
                        U[k][i] += m * U[k][j]

    def _eigenQrStep(self, M, iter, U=None):
        A = self.v
        half = Complex(0.5)
        one = Complex(1.0)
        tr = A[M - 2][M - 2].add(A[M - 1][M - 1])
        det = A[M - 2][M - 2].mul(A[M - 1][M - 1]).sub(A[M - 1][M - 2].mul(A[M - 2][M - 1]))
        sqrtdelta = tr.mul(tr).sub(det.mul(Complex(4))).sqrt()
        mu1 = tr.add(sqrtdelta).mul(half)
        mu2 = tr.sub(sqrtdelta).mul(half)
        mu = mu1 if mu1.sub(A[M - 1][M - 1]).mag2() < mu2.sub(A[M - 1][M - 1]).mag2() else mu2
        if iter in (10, 20):
            r1 = abs(A[M - 1][M - 2].re)
            r2 = abs(A[M - 2][M - 3].re) if M > 2 else 0.0
            mu = Complex(r1 + r2)
        mu = mu.mul(Complex(1.0 + 1e-6 * (random.random() - 0.5)))
        M0 = M - 3
        while M0 > 0 and A[M0][M0 - 1].abs() > 1e-12:
            M0 -= 1
        M0 = max(M0 - 1, 0)
        M1 = self.N
        for i in range(M1):
            A[i][i] = A[i][i].sub(mu)
        R = [row[:] for row in self.v]
        for i, j in zip(range(M0 + 1, M), range(M0, M)):
            if R[i][j].abs() < 1e-12:
                continue
            theta = R[i][j].div(R[j][j]).atan()
            a, b = theta.cos(), theta.sin()
            c, d = theta.sin().mul(Complex(-1)), theta.cos()
            if math.sqrt(c.mag2() + d.mag2()) > 1e2:
                d = R[j][j].div(R[i][j]).mul(Complex(-1))
                c, b, a = Complex(1), Complex(-1), Complex(0)
            for k in range(M1):
                R[j][k], R[i][k] = R[j][k].mul(a).add(R[i][k].mul(b)), R[j][k].mul(c).add(R[i][k].mul(d))
            for k in range(max(j - 1, 0), M1):
                A[j][k], A[i][k] = A[j][k].mul(a).add(A[i][k].mul(b)), A[j][k].mul(c).add(A[i][k].mul(d))
            for k in range(min(i + 2, M1)):
                A[k][j], A[k][i] = A[k][j].mul(d).sub(A[k][i].mul(c)), A[k][i].mul(a).sub(A[k][j].mul(b))
            if U is not None:
                for k in range(self.N):
                    U[k][j], U[k][i] = U[k][j].mul(d).sub(U[k][i].mul(c)), U[k][i].mul(a).sub(U[k][j].mul(b))
        for i in range(M1):
            A[i][i] = A[i][i].add(mu)
        for i in range(2, self.N):
            for j in range(i - 1):
                if A[i][j].abs() > 1e-8:
                    raise ValueError(f"Nonzero element below diagonal ({i},{j},{A[i][j]})")

    def eigs(self):
        A = self.toReal().copy()
        U = MatrixS(self.N, 1.0)
        A._eigenBalance(U.v)
        A._eigenToHessenberg(U.v)
        A = A.toComplex()
        U = U.toComplex()
        EPSILON = 1e-12 * max(math.pow(abs(A.determinant().abs()), 1.0 / self.N), 1.0)
        eigs = []
        M = A.N

        def pushEigen(U, eigval, M, N):
            eigvec = [Complex(0) for _ in range(N)]
            A1 = A.resize(M)
            for i in range(M):
                A1.v[i][i] = A1.v[i][i].sub(eigval)
            H = A1.v
            zeroDiagonals = []
            for i in range(M - 1):
                if H[i][i].abs() < EPSILON:
                    j = i + 1
                    if H[j][i].abs() < EPSILON:
                        zeroDiagonals.append(i)
                        continue
                    else:
                        for k in range(M):
                            H[i][k], H[j][k] = H[j][k], H[i][k]
                j = i + 1
                m = H[j][i].div(H[i][i])
                for k in range(M):
                    H[j][k] = H[j][k].sub(m.mul(H[i][k]))
            if zeroDiagonals:
                goods, bads = [], []
                for i, h in enumerate(range(M)):
                    maxj, maxv = 0, 0.0
                    for j in range(h, i + 1):
                        if H[j][i].abs() > maxv:
                            maxj, maxv = j, H[j][i].abs()
                    if maxv < EPSILON:
                        bads.append([h - 1, i])
                        h -= 1
                        continue
                    for k in range(i, M):
                        H[h][k], H[maxj][k] = H[maxj][k], H[h][k]
                    for j in range(i + 1):
                        if j != h:
                            m = H[j][i].div(H[h][i])
                            for k in range(i, M):
                                H[j][k] = H[j][k].sub(m.mul(H[h][k]))
                    h1 = i
                    while H[h1][i].abs() < EPSILON and h1 >= h:
                        h1 -= 1
                    if h1 >= h or not goods:
                        goods.append([h1, i])
                    else:
                        bads.append([h1, i])
                i1 = bads[-1][1]
                eigvec[i1] = Complex(1)
                for h, i in goods:
                    eigvec[i] = H[h][i1].div(H[h][i]).mul(Complex(-1))
            else:
                eigvec[M - 1] = Complex(1)
                for i in range(M - 2, -1, -1):
                    v = Complex(0)
                    for j in range(M - 1, i, -1):
                        v = v.sub(H[i][j].mul(eigvec[j]))
                    eigvec[i] = v.div(H[i][i])
            v2, Av2 = 0.0, 0.0
            for i in range(M):
                v2 += eigvec[i].mag2()
                s = Complex(0)
                for j in range(M):
                    s = s.add(A1.v[i][j].mul(eigvec[j]))
                Av2 += s.mag2()
            err = math.sqrt(Av2 / v2)
            if err > 1000.0 * EPSILON:
                raise ValueError(f"Failed to assert Ax=λx (err={err})")
            eigvec = U.cvecmul(eigvec)
            eigvec = normalizeComplexVector(eigvec)
            eigs.insert(0, [eigval, eigvec])

        MAXITER = 1000 * A.N
        totiter = 0
        iter = 0
        while totiter < MAXITER:
            while M > 1 and A.v[M - 1][M - 2].abs() < EPSILON:
                pushEigen(U, A.v[M - 1][M - 1], M, self.N)
                M -= 1
                iter = 0
            if M == 1:
                pushEigen(U, A.v[0][0], M, self.N)
                break
            if iter > 1000:
                raise ValueError(f"Maximum number of iterations exceeded. (|subdiag|={A.v[M - 1][M - 2].abs()})")
            A._eigenQrStep(M, iter, U.v)
            for i in range(2, M):
                A.v[i][i - 2] = Complex(0.0)
            totiter += 1
            iter += 1
        return eigs

def normalizeComplexVector(v):
    sumsqr = Complex(0)
    maxv = Complex(0)
    for vi in v:
        m2 = vi.mul(vi.conj())
        sumsqr = sumsqr.add(m2)
        if vi.abs() > maxv.abs():
            maxv = vi
    if maxv.abs() != 0.0:
        m = Complex(maxv.abs()).div(sumsqr.sqrt().mul(maxv))
        v = [vi.mul(m) for vi in v]
        m = Complex(1.0 if v[-1].re >= 0.0 else -1.0)
        v = [vi.mul(m) for vi in v]
    return v

# class PRNG:
#     def __init__(self, seed):
#         self.seed = round(seed)

#     def randi(self):
#         self.seed = (self.seed * 1664525 + 1013904223) % 4294967296
#         return self.seed + (4294967296 if self.seed < 0 else 0)

#     def randb(self):
#         return ((self.randi() >> 15) & 1) == 1

#     def randf(self):
#         return (self.randi() + 0.5) / 4294967296

#     def randn(self):
#         u, v = self.randf(), self.randf()
#         return math.sqrt(-2.0 * math.log(u)) * math.sin(2.0 * math.pi * v)

#     def randTestMatrix(self):
#         allInteger = self.randb()
#         N = 1 + (self.randi() % 5)
#         A = MatrixS(N)
#         for i in range(N):
#             for j in range(N):
#                 v = self.randn()
#                 if allInteger:
#                     v = int(2.0 * v)
#                 A.v[i][j] = v
#         return A

# def _testCase(A):
#     N = A.N
#     det = A.determinant()
#     eigs = A.eigs()
#     EPSILON = 1e-8

#     def _assert(x, message):
#         if not x:
#             raise ValueError(message)

#     def _assertEqual(x1, x2, message):
#         _assert(abs(x2 - x1) < EPSILON or
#                 (x2 - x1 * (1.0 + EPSILON)) * (x2 - x1 * (1.0 - EPSILON)) < 0.0,
#                 f"{message} ({x1}, {x2})")

#     def _assertEqualC(x1, x2, message):
#         _assertEqual(x1.re, x2.re, message)
#         _assertEqual(x1.im, x2.im, message)

#     _assert(len(eigs) == N, "N eigenvalues")
#     eigProd = Complex(1)
#     eigSum = Complex(0)
#     trace = 0.0
#     for i in range(N):
#         eigProd = eigProd.mul(eigs[i][0])
#         eigSum = eigSum.add(eigs[i][0])
#         trace += A.v[i][i].re if isinstance(A.v[i][i], Complex) else A.v[i][i]
#     _assertEqualC(eigProd, det, "∏λ ≠ det")
#     _assertEqualC(eigSum, Complex(trace), "∑λ ≠ trace")

#     D = MatrixS(N).toComplex()
#     P = MatrixS(N, Complex(0))
#     for i in range(N):
#         D.v[i][i] = eigs[i][0]
#         P.v[i] = eigs[i][1]
#     P = P.transpose()
#     AP = A.toComplex().cmul(P)
#     PD = P.cmul(D)

#     def hashMat(mat):
#         s = 0.0
#         prng = PRNG(100)
#         for i in range(N):
#             for j in range(N):
#                 if prng.randb():
#                     s += abs(mat.v[i][j].re + 0.5) + math.asinh(mat.v[i][j].im - 0.3)
#                 else:
#                     s += abs(mat.v[i][j].im - 0.8) + math.atan(mat.v[i][j].re + 0.2)
#         return s

#     _assertEqual(hashMat(AP), hashMat(PD), "AP ≠ PD")

# def _batchTest():
#     NUM_TESTS = 10000
#     for seed in range(1, NUM_TESTS + 1):
#         if seed % 100 == 0:
#             print(f"{seed}/{NUM_TESTS}")
#         A = PRNG(seed).randTestMatrix()
#         try:
#             _testCase(A)
#         except Exception as e:
#             print(f"Error: {e}")
#             print(f"seed = {seed}")
#             print(f"A = {A.toPython()}")
#             print(f"A = {A.toOctave()}")

# if __name__ == "__main__":
#     _batchTest()

#     M = MatrixS(3)
#     M.v = [[0, -2, 0], [3, 0, -1], [0, -1, 0]]
#     print("matrix", M.toOctave())
#     print("det", M.determinant().re)

#     eigs = M.eigs()
#     for eigval, eigvec in eigs:
#         d = 6
#         print(f"{eigval.toFixed(d)} {','.join(x.toFixed(d) for x in eigvec)}")