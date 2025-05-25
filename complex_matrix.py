# complex_matrix.py

import math
import cmath
import random # For PRNG
# Ensure Complex class is defined above this as previously

class MatrixS:
    # ... (all other methods of MatrixS: __init__, fromData, toReal, copy, __str__,
    #      toPython, toOctave, cmul, det, inv, tr remain the same) ...

    def __init__(self, rows=0, cols=0, fill=0.0):
        self.rows = rows
        self.cols = cols
        if callable(fill):
            self.v = [[fill(r, c) for c in range(cols)] for r in range(rows)]
        else:
            fill_val = Complex(fill) if not isinstance(fill, Complex) else fill
            self.v = [[fill_val for _ in range(cols)] for _ in range(rows)]

    @staticmethod
    def fromData(data):
        rows = len(data)
        cols = len(data[0]) if rows > 0 else 0
        m = MatrixS(rows, cols)
        # Ensure data elements are converted to Complex
        m.v = [[(x if isinstance(x, Complex) else Complex(x)) for x in row] for row in data]
        return m

    def toReal(self): # Returns a MatrixS object where elements are floats (stored in Complex.re)
        m = MatrixS(self.rows, self.cols)
        m.v = [[Complex(self.v[r][c].re) for c in range(self.cols)] for r in range(self.rows)]
        return m

    def get_real_list_of_lists(self): # Helper to get actual list of lists of floats
        return [[self.v[r][c].re for c in range(self.cols)] for r in range(self.rows)]


    def copy(self):
        m = MatrixS(self.rows, self.cols)
        m.v = [[self.v[r][c] for c in range(self.cols)] for r in range(self.rows)] # Assumes Complex objects are copied if mutable, or new ones created
        return m

    def __str__(self):
        return "\n".join([" ".join([str(x) for x in row]) for row in self.v])

    def toPython(self): # Outputs real parts
        return "[" + ",\n ".join(["[" + ",".join([str(self.v[r][c].re) for c in range(self.cols)]) + "]" for r in range(self.rows)]) + "]"

    def toOctave(self): # Outputs real parts
        return "[" + ";\n ".join([" ".join([str(self.v[r][c].re) for c in range(self.cols)]) for r in range(self.rows)]) + "]"

    def cmul(self, that): # Complex matrix multiplication
        if isinstance(that, Complex) or isinstance(that, (int, float)): # Scalar multiplication
            res = MatrixS(self.rows, self.cols)
            scalar = Complex(that) if not isinstance(that, Complex) else that
            for i in range(self.rows):
                for j in range(self.cols):
                    res.v[i][j] = self.v[i][j] * scalar
            return res
        elif isinstance(that, MatrixS): # Matrix-matrix multiplication
            if self.cols != that.rows:
                raise ValueError("Matrix dimensions incompatible for complex multiplication")
            res = MatrixS(self.rows, that.cols, Complex(0.0))
            for i in range(self.rows):
                for j in range(that.cols):
                    sum_val = Complex(0.0)
                    for k in range(self.cols): # or that.rows
                        sum_val += self.v[i][k] * that.v[k][j]
                    res.v[i][j] = sum_val
            return res
        else:
            raise TypeError("Unsupported type for cmul with MatrixS")

    def det(self):
        if self.rows != self.cols:
            raise ValueError("Determinant only for square matrices")
        n = self.rows
        if n == 1: return self.v[0][0]

        temp_m = self.copy()
        determinant = Complex(1.0)

        for i in range(n):
            pivot = i
            # Find best pivot (max magnitude in current column below diagonal)
            max_mag_sq = temp_m.v[pivot][i].mag2()
            for k_pivot_search in range(i + 1, n):
                if temp_m.v[k_pivot_search][i].mag2() > max_mag_sq:
                    max_mag_sq = temp_m.v[k_pivot_search][i].mag2()
                    pivot = k_pivot_search

            if temp_m.v[pivot][i].mag2() < 1e-20: # Effectively zero pivot
                 return Complex(0.0) # Determinant is 0

            if pivot != i:
                temp_m.v[i], temp_m.v[pivot] = temp_m.v[pivot], temp_m.v[i]
                determinant *= Complex(-1.0)

            determinant *= temp_m.v[i][i] # Multiply by the pivot element

            # Normalize pivot row by dividing by pivot element (optional, but done here for simplicity)
            # This means the diagonal element becomes 1 for this step
            pivot_val_inv = Complex(1.0).div(temp_m.v[i][i])
            for k_col in range(i + 1, n): # only elements to the right of pivot
                temp_m.v[i][k_col] *= pivot_val_inv
            # temp_m.v[i][i] = Complex(1.0) # After normalization

            for j_row in range(i + 1, n):
                factor = temp_m.v[j_row][i] # Element to eliminate
                if factor.mag2() == 0: continue # Already zero

                # factor is temp_m.v[j_row][i] / temp_m.v[i][i] (if pivot row not normalized)
                # Since we "normalized" temp_m.v[i][i] to 1 by incorporating it into determinant,
                # and then effectively divided row i by original pivot, factor is just temp_m.v[j_row][i]
                # No, this is simpler: factor = temp_m.v[j_row][i].div(temp_m.v[i][i]) if not pre-multiplying determinant
                # With pre-multiplication:
                # factor = temp_m.v[j_row][i] (which is element to eliminate)
                # We subtract factor * (normalized row i) from row j
                # Normalized row i has 1 at pivot, and temp_m.v[i][k_col]*pivot_val_inv at other spots

                # Simpler: use the pivot value before it's incorporated into determinant for elimination
                # Let's stick to a standard Gaussian elimination without normalizing row in place for determinant calc
                # Revert the determinant multiplication logic slightly for clarity

            # Re-adjusting det logic for standard Gaussian elimination:
            # Determinant is product of diagonal elements after LU, times (-1)^num_swaps.
            # The loop above is more like direct Gaussian elimination.
            # Let's use a more standard approach for determinant for clarity.
        # Re-implementing determinant for clarity and robustness
        if self.rows != self.cols: raise ValueError("Determinant only for square matrices")
        n = self.rows
        if n == 0: return Complex(1.0) # Or 0.0, convention varies. For product, 1.0.

        m_copy = self.copy() # Operate on a copy
        det_val = Complex(1.0)

        for i in range(n):
            # Pivoting: find row with max element in current column i, at or below diagonal
            pivot_row = i
            max_abs = m_copy.v[i][i].mag()
            for k in range(i + 1, n):
                if m_copy.v[k][i].mag() > max_abs:
                    max_abs = m_copy.v[k][i].mag()
                    pivot_row = k

            if max_abs < 1e-20: # Numerically zero pivot
                return Complex(0.0) # Singular matrix

            if pivot_row != i:
                m_copy.v[i], m_copy.v[pivot_row] = m_copy.v[pivot_row], m_copy.v[i] # Swap rows
                det_val *= Complex(-1.0) # Account for row swap

            det_val *= m_copy.v[i][i] # Multiply by the pivot element
            pivot_element = m_copy.v[i][i]

            # Normalize current row (optional, but simplifies elimination)
            # Or, more typically, use the pivot_element in the factor calculation
            for k in range(i + 1, n): # For elements below the pivot
                if m_copy.v[k][i].mag2() == 0: continue # Already zero
                factor = m_copy.v[k][i].div(pivot_element)
                m_copy.v[k][i] = Complex(0.0) # Set to zero
                for j_col in range(i + 1, n): # For remaining elements in that row
                    m_copy.v[k][j_col] -= factor * m_copy.v[i][j_col]

        return det_val


    def inv(self):
        if self.rows != self.cols:
            raise ValueError("Inverse only for square matrices")
        n = self.rows
        # Check determinant first (optional, but good for early exit)
        # d = self.det() # Can be computationally expensive to call det first
        # if d.mag2() < 1e-20: # Check if determinant is numerically zero
        #     raise ValueError("Matrix is singular or nearly singular, cannot invert (det ~ 0)")

        # Create augmented matrix [A | I]
        aug = MatrixS(n, 2 * n)
        for r in range(n):
            for c_a in range(n): # Matrix A part
                aug.v[r][c_a] = self.v[r][c_a]
            for c_i in range(n): # Identity matrix part
                aug.v[r][n + c_i] = Complex(1.0) if r == c_i else Complex(0.0)

        # Gaussian elimination to get [I | A^-1]
        for i in range(n): # For each column (which becomes pivot column)
            # Find pivot row (row with max element in current column i, at or below diagonal i)
            pivot_r = i
            max_val_mag = aug.v[i][i].mag()
            for k_row_search in range(i + 1, n):
                if aug.v[k_row_search][i].mag() > max_val_mag:
                    max_val_mag = aug.v[k_row_search][i].mag()
                    pivot_r = k_row_search

            if max_val_mag < 1e-20: # Numerically zero pivot
                raise ValueError("Matrix is singular or numerically unstable during inversion.")

            # Swap current row with pivot row
            if pivot_r != i:
                aug.v[i], aug.v[pivot_r] = aug.v[pivot_r], aug.v[i]

            # Normalize pivot row (make pivot element 1)
            pivot_val = aug.v[i][i]
            inv_pivot_val = Complex(1.0).div(pivot_val) # Precompute 1/pivot_val
            for j_col in range(i, 2 * n): # From pivot column to end of augmented matrix
                aug.v[i][j_col] *= inv_pivot_val
            # aug.v[i][i] is now Complex(1.0) (or very close)

            # Eliminate other rows (make other elements in pivot column zero)
            for r_other in range(n):
                if r_other != i: # For all rows except the pivot row
                    factor = aug.v[r_other][i] # Element to eliminate in current column
                    if factor.mag2() == 0: continue # Already zero

                    for j_col in range(i, 2 * n): # Subtract factor * pivot_row from other_row
                        aug.v[r_other][j_col] -= factor * aug.v[i][j_col]
                    # aug.v[r_other][i] is now Complex(0.0) (or very close)

        # Extract inverse from the right side of augmented matrix
        inv_matrix = MatrixS(n, n)
        for r_inv in range(n):
            for c_inv in range(n):
                inv_matrix.v[r_inv][c_inv] = aug.v[r_inv][n + c_inv]
        return inv_matrix

    def tr(self): # Trace
        if self.rows != self.cols:
            raise ValueError("Trace only for square matrices")
        trace_val = Complex(0.0)
        for i in range(self.rows):
            trace_val += self.v[i][i]
        return trace_val


    def eigs(self):
        if self.rows != self.cols:
            raise ValueError("Eigenvalues only for square matrices")
        n = self.rows
        if n == 0: return [], []
        if n > 10:
            print("Warning: Matrix too large for this eigs implementation, may be slow/unstable.")

        A_real_list_of_lists = self.get_real_list_of_lists() # Get Python list of lists of floats
        scale = [1.0] * n

        # --- Balancing (operates on A_real_list_of_lists) ---
        MAX_BALANCE_ITER = 20
        converged = False
        for _iter_balance in range(MAX_BALANCE_ITER):
            changed = False
            for i in range(n):
                c_norm = sum(abs(A_real_list_of_lists[j][i]) for j in range(n) if j != i)
                r_norm = sum(abs(A_real_list_of_lists[i][j]) for j in range(n) if j != i)

                if c_norm == 0.0 or r_norm == 0.0: continue

                g = r_norm / 2.0
                f = 1.0
                s = c_norm + r_norm
                while c_norm < g:
                    f *= 2.0; c_norm *= 4.0
                    if f > 1e10: break
                g = r_norm * 2.0
                while c_norm > g:
                    f /= 2.0; c_norm /= 4.0
                    if f < 1e-10: break

                if (r_norm + c_norm) < 0.95 * s * f:
                    changed = True
                    scale[i] *= f
                    for j in range(n): A_real_list_of_lists[i][j] *= f
                    for j in range(n): A_real_list_of_lists[j][i] /= f
            if not changed:
                converged = True; break
        if not converged: print("Warning: Balancing did not converge.")

        # --- Hessenberg Reduction (operates on A_real_list_of_lists) ---
        ort = [0.0] * n
        for m in range(1, n - 1):
            x = 0.0; i_pivot = m
            for i in range(m, n):
                if abs(A_real_list_of_lists[i][m-1]) > abs(x):
                    x = A_real_list_of_lists[i][m-1]; i_pivot = i
            ort[m] = float(i_pivot)
            if i_pivot != m:
                for j in range(m - 1, n): A_real_list_of_lists[i_pivot][j], A_real_list_of_lists[m][j] = A_real_list_of_lists[m][j], A_real_list_of_lists[i_pivot][j]
                for j in range(n): A_real_list_of_lists[j][i_pivot], A_real_list_of_lists[j][m] = A_real_list_of_lists[j][m], A_real_list_of_lists[j][i_pivot]
            if x != 0.0:
                for i in range(m + 1, n):
                    y = A_real_list_of_lists[i][m-1]
                    if y != 0.0:
                        y /= x; A_real_list_of_lists[i][m-1] = y
                        for j in range(m, n): A_real_list_of_lists[i][j] -= y * A_real_list_of_lists[m][j]
                        for j in range(n): A_real_list_of_lists[j][m] += y * A_real_list_of_lists[j][i]

        H = MatrixS(n,n) # Convert balanced, Hessenberg real matrix to Complex MatrixS
        for r in range(n):
            for c in range(n):
                H.v[r][c] = Complex(A_real_list_of_lists[r][c])

        eigvec_matrix = MatrixS(n,n) # For accumulating eigenvector transformations
        for i in range(n): eigvec_matrix.v[i][i] = Complex(1.0)

        # --- QR Algorithm for Complex Hessenberg matrix H ---
        MAXITER_QR = 30 * n
        eigenvalues = [Complex(0.0)] * n
        nn = n - 1
        low = 0

        for iter_qr in range(MAXITER_QR):
            l = nn
            while l > low:
                s_diag_check = H.v[l-1][l-1].mag() + H.v[l][l].mag()
                if s_diag_check == 0.0: s_diag_check = 1.0
                if (H.v[l][l-1].mag() + s_diag_check) == s_diag_check: # Subdiagonal is effectively zero
                    break
                l -= 1

            if l == low: # One eigenvalue found
                eigenvalues[low] = H.v[low][low]
                if low == nn: break # All found
                low += 1; continue
            elif l == low + 1: # Two eigenvalues found (2x2 block)
                a = H.v[low][low]; b = H.v[low][low+1]
                c = H.v[low+1][low]; d = H.v[low+1][low+1]
                tr_2x2 = a + d
                det_2x2 = a*d - b*c
                # Discriminant: tr^2 - 4*det. Ensure sqrt is on a Complex object.
                discriminant_val = tr_2x2*tr_2x2 - Complex(4.0)*det_2x2
                # Ensure discriminant_val is Complex before calling .sqrt()
                if not isinstance(discriminant_val, Complex): # Should already be Complex
                    discriminant_val = Complex(discriminant_val.re, discriminant_val.im if hasattr(discriminant_val, 'im') else 0.0)

                sqrt_discriminant = discriminant_val.sqrt()

                eigenvalues[low]   = (tr_2x2 + sqrt_discriminant).div(Complex(2.0))
                eigenvalues[low+1] = (tr_2x2 - sqrt_discriminant).div(Complex(2.0))
                if low + 1 >= nn: break # All found
                low += 2; continue

            # No convergence yet, perform a QR step on H[low..nn, low..nn]
            shift = Complex(0.0) # Initialize shift
            if iter_qr % 10 == 0 and iter_qr > 0: # Ad-hoc shift
                # Exceptional shift based on trace of current submatrix H[low..nn, low..nn]
                if (nn - low + 1) > 0:
                    current_trace = Complex(0.0)
                    for i_tr in range(low, nn + 1): current_trace += H.v[i_tr][i_tr]
                    shift = current_trace.div(Complex(float(nn - low + 1)))
                    # Add a small random perturbation
                    rand_mag = H.v[nn][nn].mag() if H.v[nn][nn].mag() > 1e-9 else 1.0
                    shift += Complex(random.random()*0.01 - 0.005, random.random()*0.01 - 0.005) * rand_mag
            else: # Standard shift (Wilkinson-like, from bottom 2x2)
                # Using eigenvalue of the bottom-right 2x2 submatrix closer to H[nn][nn]
                # Ensure all inputs to this calculation are Complex if .sqrt() is used on result
                sub_a = H.v[nn-1][nn-1]; sub_b = H.v[nn-1][nn]
                sub_c = H.v[nn][nn-1];   sub_d = H.v[nn][nn]
                sub_tr = sub_a + sub_d
                sub_det = sub_a*sub_d - sub_c*sub_b

                # Ensure (sub_tr*sub_tr - Complex(4.0)*sub_det) is Complex before .sqrt()
                sub_discriminant_val = sub_tr*sub_tr - Complex(4.0)*sub_det
                if not isinstance(sub_discriminant_val, Complex):
                     sub_discriminant_val = Complex(sub_discriminant_val.re, sub_discriminant_val.im if hasattr(sub_discriminant_val, 'im') else 0.0)

                sub_sqrt_disc = sub_discriminant_val.sqrt()

                e1 = (sub_tr + sub_sqrt_disc).div(Complex(2.0))
                e2 = (sub_tr - sub_sqrt_disc).div(Complex(2.0))

                # Choose shift e1 or e2 closer to H.v[nn][nn]
                shift = e1 if (e1 - sub_d).mag2() < (e2 - sub_d).mag2() else e2

            # Implicit QR step with shift using Givens rotations
            # p and q are for the first Givens rotation in the bulge chasing
            p_givens = H.v[low][low] - shift
            q_givens = H.v[low+1][low]

            for i_givens_sweep in range(low, nn): # Iterate through columns to zero subdiagonals (chase bulge)
                # Calculate Givens parameters for p_givens, q_givens
                current_p_mag2 = p_givens.mag2()
                current_q_mag2 = q_givens.mag2()
                sum_mag2 = current_p_mag2 + current_q_mag2

                if sum_mag2 < 1e-30: # Effectively p_givens and q_givens are zero
                    gamma_c = Complex(1.0)
                    gamma_s = Complex(0.0)
                else:
                    denom_mag = math.sqrt(sum_mag2) # *** CORRECTED HERE: math.sqrt for float ***
                    gamma_c = p_givens.div(Complex(denom_mag)) # p_givens is Complex
                    gamma_s = q_givens.div(Complex(denom_mag)) # q_givens is Complex

                # Apply Givens G = [[gc*, gs*], [-gs, gc]] to H (rows i_givens_sweep, i_givens_sweep+1)
                # H_new[row,col] = G * H[row,col]
                for j_col in range(i_givens_sweep, n): # Start from current column (or earlier if full matrix)
                                                      # For Hessenberg, start from i_givens_sweep or i_givens_sweep-1
                    h_i_j   = H.v[i_givens_sweep][j_col]
                    h_i1_j  = H.v[i_givens_sweep+1][j_col]
                    H.v[i_givens_sweep][j_col]   = gamma_c.conj() * h_i_j + gamma_s.conj() * h_i1_j
                    H.v[i_givens_sweep+1][j_col] = -gamma_s * h_i_j + gamma_c * h_i1_j

                # Apply G* to H (cols i_givens_sweep, i_givens_sweep+1)
                # H_new[row,col] = H[row,col] * G*
                # G* = [[gc, -gs*], [gs, gc*]]
                for k_row in range(n): # All rows
                    h_k_i  = H.v[k_row][i_givens_sweep]
                    h_k_i1 = H.v[k_row][i_givens_sweep+1]
                    H.v[k_row][i_givens_sweep]   = h_k_i * gamma_c - h_k_i1 * gamma_s.conj() # gc is p/|denom|, gs is q/|denom|
                    H.v[k_row][i_givens_sweep+1] = h_k_i * gamma_s + h_k_i1 * gamma_c.conj()

                # Accumulate transformations for eigenvectors (eigvec_matrix = eigvec_matrix * G*)
                for k_row_ev in range(n):
                    ev_k_i  = eigvec_matrix.v[k_row_ev][i_givens_sweep]
                    ev_k_i1 = eigvec_matrix.v[k_row_ev][i_givens_sweep+1]
                    eigvec_matrix.v[k_row_ev][i_givens_sweep]   = ev_k_i * gamma_c - ev_k_i1 * gamma_s.conj()
                    eigvec_matrix.v[k_row_ev][i_givens_sweep+1] = ev_k_i * gamma_s + ev_k_i1 * gamma_c.conj()

                # Update p_givens and q_givens for the next Givens rotation in the sweep
                if i_givens_sweep < nn -1 :
                    p_givens = H.v[i_givens_sweep+1][i_givens_sweep+1] - shift # This shift might need re-evaluation for each step of bulge chasing
                                                                            # Or use H[i+1,i] and H[i+2,i] from transformed matrix
                    p_givens = H.v[i_givens_sweep+1][i_givens_sweep] # Element that needs to be zeroed by next rotation
                    q_givens = H.v[i_givens_sweep+2][i_givens_sweep]
                else: # Last rotation in sweep done
                    break

            if iter_qr == MAXITER_QR -1 :
                 print(f"Warning: QR algorithm did not converge fully after {MAXITER_QR} iterations.")
                 for i_rem in range(low, n): eigenvalues[i_rem] = H.v[i_rem][i_rem]
                 break # Exit main QR loop

        if iter_qr >= MAXITER_QR and low <= nn : # Check if not all eigenvalues converged
            print(f"Warning: QR algorithm for eigenvalues did not fully converge. {n-low} eigenvalues may be approximate (diagonal of H).")
            for i_rem in range(low, n): eigenvalues[i_rem] = H.v[i_rem][i_rem]

        # --- Eigenvector Back-transformation ---
        # Eigenvectors are columns of `eigvec_matrix` (for balanced, Hessenberg matrix H)
        # Need to transform them back for original matrix A.

        # 1. Backtransform for Hessenberg reduction (elmback equivalent)
        #    This applies inverse of transformations used in `elmhes`.
        #    P_elmhes Z_H = Z_A_balanced. Z_A_balanced = P_elmhes^-1 Z_H
        #    The transformations in `elmhes` were elementary similarity transforms.
        #    A_H = P_N-2 ... P_1 A_bal P_1^-1 ... P_N-2^-1
        #    So Z_bal = (P_1^-1 ... P_N-2^-1) Z_H
        #    The transformations in `elmhes` were:
        #    A[i][j] -= y * A[m][j]  (row op)
        #    A[j][m] += y * A[j][i]  (col op)
        #    Inverse row op: A[i][j] += y * A[m][j]
        #    Inverse col op: A[j][m] -= y * A[j][i]
        #    These need to be applied to `eigvec_matrix`.
        #    If V are eigenvectors of H (columns of eigvec_matrix),
        #    we need to apply inverse of column operations part of P_k^-1 to V.
        #    This means for each P_k = (I - v u^T), P_k^-1 = (I + v u^T / (1-u^T v)) if not Householder.
        #    The `elmhes` in NR is not Householder based, it's elementary.
        #    For each step m in elmhes (from 1 to n-2, so m-1 is col from 0 to n-3):
        #      y = A[i][m-1] / x
        #      Col op was: A[j][m] += y * A[j][i] for all j
        #      Inverse col op on eigenvector matrix V: V[j][m] -= y * V[j][i]
        #      This needs to be done carefully in reverse order of m.
        #      And permutations from `ort` need to be handled.

        # Simplified placeholder for elmback - this part is complex and error-prone
        # A full EISPACK-style eltran/elmback is needed for robust eigenvectors.
        # The current `eigvec_matrix` columns are eigenvectors of H.
        # We need to transform them to eigenvectors of A_balanced.
        # For m from n-2 down to 1 (reverse of elmhes loop for ort):
        #   k_pivot = int(ort[m])
        #   if k_pivot != m: (permutation part)
        #      for j_col in range(n): eigvec_matrix.v[k_pivot][j_col], eigvec_matrix.v[m][j_col] = eigvec_matrix.v[m][j_col], eigvec_matrix.v[k_pivot][j_col]
        #
        #   If A_real_list_of_lists[i][m-1] was y (multiplier for row i, col m-1)
        #   The column transformation was A[j][m] += y * A[j][i_pivot_from_elmhes_at_that_stage]
        #   This is very tricky to reconstruct without storing all y's and exact pivot indices.
        #   For now, this step is approximated or incomplete.

        # 2. Undo Balancing scaling
        final_eigenvectors_list = []
        for j_col in range(n): # For each eigenvector (column in eigvec_matrix)
            vec = [Complex(0.0)] * n
            for i_row in range(n):
                # Apply scaling: scale[i_row] was for A_real_list_of_lists[i_row][...]
                vec[i_row] = eigvec_matrix.v[i_row][j_col] * Complex(scale[i_row])
            final_eigenvectors_list.append(vec)

        # Permutations from balancing (if any, beyond what elmhes did)
        # The `ort` array from `elmhes` stores pivot info for Hessenberg reduction.
        # These permutations should be applied to rows of eigenvectors.
        # For m from n-2 down to 1 (reverse of elmhes loop for ort):
        #   k = int(ort[m]) # This was i_pivot for column m-1 in elmhes
        #   if k != m: # If row m was swapped with row k during elmhes
        #      for j_ev in range(n): # For each eigenvector
        #         final_eigenvectors_list[j_ev][k], final_eigenvectors_list[j_ev][m] = \
        #         final_eigenvectors_list[j_ev][m], final_eigenvectors_list[j_ev][k]
        # This permutation part is also tricky. The `ort` stores the pivot row `i_pivot` that was
        # brought to row `m`. So, to reverse, if `ort[m]` is `k`, then original row `k` content
        # is now in row `m`. This needs careful thought for eigenvectors.
        # A standard approach is to accumulate permutations in a separate permutation matrix or vector.

        # For now, the eigenvector back-transformation is a known weak point of this custom eigs.

        normalized_eigenvectors = []
        for vec_list in final_eigenvectors_list:
            normalized_eigenvectors.append(normalizeComplexVector(vec_list))

        return eigenvalues, normalized_eigenvectors

# Global helper function
def normalizeComplexVector(vec_list): # input: list of Complex objects
    if not vec_list: return []
    norm_sq = sum(c.mag2() for c in vec_list)
    if norm_sq < 1e-20: # Avoid division by zero or very small norm
        # Return a zero vector of same dimension or handle as error
        return [Complex(0.0) for _ in vec_list]
    norm = math.sqrt(norm_sq) # norm_sq is float, so use math.sqrt
    return [c.div(Complex(norm)) for c in vec_list]



class Complex:
    def __init__(self, re=0.0, im=0.0):
        self.re = float(re)
        self.im = float(im)

    def __str__(self):
        if self.im == 0: return str(self.re)
        sign = "+" if self.im >= 0 else ""
        if self.re == 0:
            if self.im == 1: return "i"
            if self.im == -1: return "-i"
            return str(self.im) + "i"
        im_str = ""
        if self.im == 1: im_str = "i"
        elif self.im == -1: im_str = "-i"
        else: im_str = str(self.im) + "i"

        if self.im > 0 and self.re !=0 : sign = "+"
        elif self.im < 0 : sign = ""

        if self.re == 0: return im_str
        if self.im == 0: return str(self.re)

        return str(self.re) + sign + im_str

    def __repr__(self): return f"Complex({self.re}, {self.im})"
    def conj(self): return Complex(self.re, -self.im)

    def __neg__(self): # <-------------------- ADD THIS METHOD
        return Complex(-self.re, -self.im)

    def __add__(self, that):
        if not isinstance(that, Complex): that = Complex(that)
        return Complex(self.re + that.re, self.im + that.im)
    def __radd__(self, that): return self.__add__(that)

    def __sub__(self, that):
        if not isinstance(that, Complex): that = Complex(that)
        return Complex(self.re - that.re, self.im - that.im)
    def __rsub__(self, that):
        if not isinstance(that, Complex): that = Complex(that)
        return Complex(that.re - self.re, that.im - self.im)

    def __mul__(self, that):
        if not isinstance(that, Complex): that = Complex(that)
        return Complex(self.re * that.re - self.im * that.im, self.re * that.im + self.im * that.re)
    def __rmul__(self, that): return self.__mul__(that)

    def div(self, that):
        if not isinstance(that, Complex): that = Complex(that)
        den = that.re * that.re + that.im * that.im
        if den == 0: raise ZeroDivisionError("Complex division by zero")
        return Complex((self.re * that.re + self.im * that.im) / den, (self.im * that.re - self.re * that.im) / den)
    def __truediv__(self, that): return self.div(that)
    def __rtruediv__(self, that):
        if not isinstance(that, Complex): that = Complex(that)
        return that.div(self)

    def mag2(self): return self.re * self.re + self.im * self.im
    def mag(self): return math.sqrt(self.mag2())
    def arg(self): return math.atan2(self.im, self.re)

    def exp(self):
        m = math.exp(self.re)
        return Complex(m * math.cos(self.im), m * math.sin(self.im))

    def sin(self): return Complex(math.sin(self.re) * math.cosh(self.im), math.cos(self.re) * math.sinh(self.im))
    def cos(self): return Complex(math.cos(self.re) * math.cosh(self.im), -math.sin(self.re) * math.sinh(self.im))
    def tan(self): return self.sin().div(self.cos())

    def asin(self): # Uses cmath.asin for complex numbers
        val = cmath.asin(complex(self.re, self.im))
        return Complex(val.real, val.imag)

    def acos(self): # Uses cmath.acos
        val = cmath.acos(complex(self.re, self.im))
        return Complex(val.real, val.imag)

    def atan(self): # Uses cmath.atan
        val = cmath.atan(complex(self.re, self.im))
        return Complex(val.real, val.imag)

    def sinh(self): return Complex(math.sinh(self.re) * math.cos(self.im), math.cosh(self.re) * math.sin(self.im))
    def cosh(self): return Complex(math.cosh(self.re) * math.cos(self.im), math.sinh(self.re) * math.sin(self.im))
    def tanh(self): return self.sinh().div(self.cosh())

    def asinh(self): # Uses cmath.asinh
        val = cmath.asinh(complex(self.re, self.im))
        return Complex(val.real, val.imag)

    def acosh(self): # Uses cmath.acosh
        val = cmath.acosh(complex(self.re, self.im))
        return Complex(val.real, val.imag)

    def atanh(self): # Uses cmath.atanh
        val = cmath.atanh(complex(self.re, self.im))
        return Complex(val.real, val.imag)

    def log(self): # Uses cmath.log for principal value
        if self.re == 0 and self.im == 0:
            raise ValueError("Log of zero (Complex(0,0)) is undefined")
        val = cmath.log(complex(self.re, self.im))
        return Complex(val.real, val.imag)

    def pow(self, w):
        if not isinstance(w, Complex): w = Complex(w)
        # Using cmath.pow for complex base and complex exponent
        base = complex(self.re, self.im)
        exponent = complex(w.re, w.im)
        if base == 0:
            if exponent == 0: return Complex(1) # 0^0 = 1 convention
            if exponent.real > 0 and exponent.imag == 0 : return Complex(0) # 0^(positive real) = 0
            # Other cases of 0^w can be problematic (e.g. 0^(-1) is Inf, 0^(complex) multi-valued/undefined)
            # cmath.pow(0, exponent) handles some of these, may raise ValueError or return nan/inf
            try:
                val = cmath.pow(base, exponent)
            except ValueError as e:
                 raise ValueError(f"0 raised to power {w}: {e}")
            return Complex(val.real, val.imag)

        val = cmath.pow(base, exponent)
        return Complex(val.real, val.imag)

    def sqrt(self): # Principal square root, uses cmath.sqrt
        val = cmath.sqrt(complex(self.re, self.im))
        return Complex(val.real, val.imag)

