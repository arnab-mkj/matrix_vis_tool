# matrix_visualization.py

from flask import Flask, request, render_template, jsonify
import complex_matrix # Assuming complex_matrix.py is in the same directory or PYTHONPATH
import math

app = Flask(__name__)

@app.route('/')
def index():
    return render_template('index.html')

@app.route('/calculate', methods=['POST'])
def calculate():
    try:
        data = request.get_json()
        matrix_data_str = data.get('matrix')

        if not matrix_data_str or not isinstance(matrix_data_str, list) or not all(isinstance(row, list) for row in matrix_data_str):
            return jsonify({"error": "Invalid matrix data format. Expected list of lists."}), 400

        rows = len(matrix_data_str)
        if rows == 0:
            return jsonify({"error": "Matrix cannot be empty."}), 400
        cols = len(matrix_data_str[0]) if rows > 0 else 0 # Ensure cols is defined even for empty row list (though caught above)
        if not all(len(row) == cols for row in matrix_data_str):
            return jsonify({"error": "All matrix rows must have the same number of columns."}), 400
        if rows != cols:
            return jsonify({"error": "Matrix must be square for determinant and eigenvalues."}), 400
        if rows > 10:
             return jsonify({"error": f"Matrix size {rows}x{rows} is too large for this tool (max 10x10)."}), 400

        matrix_values = []
        for i in range(rows):
            row_values = []
            for j in range(cols):
                comp_val = None  # <--- KEY CORRECTION: Initialize comp_val for each cell
                original_input_val = matrix_data_str[i][j] # For more informative error messages

                try:
                    if isinstance(original_input_val, (int, float)):
                        comp_val = complex_matrix.Complex(float(original_input_val))
                    elif isinstance(original_input_val, str):
                        val_str_cleaned = original_input_val.replace(" ", "")

                        if val_str_cleaned == 'i':
                            comp_val = complex_matrix.Complex(0, 1)
                        elif val_str_cleaned == '-i':
                            comp_val = complex_matrix.Complex(0, -1)
                        else:
                            # For robust parsing by Python's complex(), replace 'i' with 'j'
                            # as complex("1+2i") fails, but complex("1+2j") works.
                            val_for_parser = val_str_cleaned.replace('i', 'j')
                            try:
                                # Attempt to parse using Python's built-in complex()
                                parsed_py_complex = complex(val_for_parser)
                            except ValueError as ve_inner_parse:
                                # If complex() fails, raise a ValueError with context
                                raise ValueError(f"String '{original_input_val}' is not a valid complex number. Parse error: {ve_inner_parse}")

                            # If complex() succeeded, then create our custom Complex object
                            # This line could potentially raise an error if complex_matrix.Complex has an issue,
                            # though its __init__ is simple (float conversions).
                            comp_val = complex_matrix.Complex(parsed_py_complex.real, parsed_py_complex.imag)
                    else:
                        # If the input type is neither number nor string
                        raise TypeError(f"Invalid data type '{type(original_input_val)}' for matrix element.")

                    # After all processing for a cell, comp_val must have been assigned if no exception was raised.
                    # If it's still None here, it indicates an unhandled case or logic error in the assignments above.
                    if comp_val is None:
                        # This safeguard helps identify if any new path doesn't assign comp_val.
                        raise RuntimeError(f"Internal error: Failed to determine complex value for input '{original_input_val}'. This path should not be reached.")

                    row_values.append(comp_val)

                except (ValueError, TypeError, RuntimeError) as e_cell_processing:
                    # Catch "expected" errors from parsing, type checks, or the safeguard RuntimeError.
                    # Provide a clear error message back to the user for the specific cell.
                    app.logger.error(f"Cell processing error for ({i},{j}) value '{original_input_val}': {e_cell_processing}", exc_info=True)
                    return jsonify({"error": f"Error processing element ({i},{j}) with value '{original_input_val}': {str(e_cell_processing)}"}), 400
                # Any other unexpected error (e.g., AttributeError if complex_matrix.Complex is somehow problematic)
                # that occurs *during the assignments to comp_val* and is not V/T/R will propagate.
                # If such an error happens *before* comp_val is assigned, and that error itself
                # is not an UnboundLocalError, then the append() line is not reached, and the outermost
                # `except Exception as e_route:` would report that original error.
                # The UnboundLocalError at append() specifically means comp_val was not set AND no V/T/R error was caught.

            matrix_values.append(row_values)

        # Create MatrixS object
        m = complex_matrix.MatrixS(rows, cols)
        m.v = matrix_values

        # Calculate determinant
        det_str = "Error"
        try:
            det_val = m.det()
            det_str = str(det_val)
        except Exception as e_det:
            app.logger.error(f"Determinant calculation error: {e_det}", exc_info=True)
            det_str = f"Error: {e_det}"

        # Calculate eigenvalues and eigenvectors
        eigenvalues_str = []
        eigenvectors_str_cols = []

        try:
            if rows > 0:
                eig_vals, eig_vecs_cols = m.eigs()
                eigenvalues_str = [str(ev) for ev in eig_vals]
                for vec_col in eig_vecs_cols:
                    eigenvectors_str_cols.append([str(comp) for comp in vec_col])
            else: # Should not happen due to earlier checks, but as a fallback
                eigenvalues_str = ["N/A (empty matrix)"]
        except Exception as e_eigs: # Catch errors from eigs (e.g., convergence, or other issues)
            app.logger.error(f"Eigenvalue calculation error: {e_eigs}", exc_info=True)
            error_msg = f"Error in eigenvalue calculation: {e_eigs}"
            eigenvalues_str = [error_msg]
            # Provide an appropriate number of error placeholders for eigenvectors
            eigenvectors_str_cols = [[error_msg] for _ in range(rows if rows > 0 else 1)]


        return jsonify({
            "determinant": det_str,
            "eigenvalues": eigenvalues_str,
            "eigenvectors": eigenvectors_str_cols
        })

    except Exception as e_route: # Catch-all for any other unexpected errors in the route
        app.logger.error(f"Unexpected error in /calculate route: {e_route}", exc_info=True)
        # The error message from the image indicates 'e_route' was an UnboundLocalError for 'comp_val'
        return jsonify({"error": f"An unexpected server error occurred: {str(e_route)}"}), 500

if __name__ == '__main__':
    app.run(debug=True)