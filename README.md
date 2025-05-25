# Matrix Visualizer & Eigen-Solver

This project is a web-based interactive tool for visualizing 2x2, 3x3, and 4x4 matrices and calculating their determinant, eigenvalues, and eigenvectors. It features a custom 3D rendering engine built with HTML5 Canvas and JavaScript to display the matrix transformation.

## Features

*   **Matrix Input:**
    *   Supports 2x2, 3x3, and 4x4 matrices.
    *   Dynamic input table adjusts to selected matrix size.
    *   Allows numerical inputs, simple mathematical expressions (e.g., `sqrt(2)`, `1/2`), and complex numbers (e.g., `1+2i`, `-3i`, `sqrt(-4)`).
*   **Calculations:**
    *   Determinant of the input matrix.
    *   Eigenvalues and corresponding Eigenvectors.
    *   Results displayed clearly in a dedicated panel.
*   **3D Visualization:**
    *   **Coordinate Systems:** Displays the original (identity) coordinate axes and the axes transformed by the input matrix.
    *   **Unit Cube Transformation:** Shows an original unit cube and how it's deformed/oriented by the matrix transformation.
    *   **Grid Transformation:** Visualizes a grid on the XY plane, both in its original state and after being transformed by the matrix.
    *   **Eigenvector Display:** Real components of up to three (or four for 4x4 matrices) eigenvectors are visualized as arrows in 3D space (if they are primarily real).
    *   Rendered on an HTML5 Canvas using a custom JavaScript 3D engine.
*   **Interactive Controls:**
    *   **Mouse Drag Rotation:** Click and drag on the canvas to rotate the 3D view.
    *   **Mouse Wheel Zoom:** Scroll the mouse wheel over the canvas to zoom in and out.
    *   **Control Buttons:** Dedicated buttons for finer rotation, tilt, zoom adjustments, and resetting the view to its default state.
*   **Usability:**
    *   **Load Example:** Quickly populate the matrix with predefined examples for 2x2, 3x3, or 4x4 sizes.
    *   **Reset Matrix:** Clears the input matrix to the identity matrix.
    *   **Error Handling:** Displays messages for calculation errors.

## How to Run

There are two main components: the frontend (HTML/CSS/JS) and an optional backend (Python/Flask) for calculations.

### 1. Frontend

The frontend can be run directly by opening the HTML file in a modern web browser.

1.  Save the HTML code provided (the one with all the CSS and JavaScript) as an `.html` file (e.g., `matrix_visualizer.html`).
2.  Open this `matrix_visualizer.html` file in your web browser (like Chrome, Firefox, Edge, Safari).

By default, the frontend uses **mock data** for calculations (`useMock = true` in the JavaScript). This allows you to test the UI and visualization without needing the backend.

### 2. Backend (Optional, for actual calculations)

To perform actual matrix calculations, you'll need to run the Python Flask backend.

**Prerequisites:**

*   Python 3.x
*   Flask (`pip install Flask`)
*   NumPy (`pip install numpy`)

**Files Needed (example names):**

*   `matrix_visualization.py`: Your main Flask application file.
*   `complex_matrix.py`: Your custom complex number and matrix library (if your backend still relies on it heavily; otherwise, NumPy might handle most of it).

**Steps to Run Backend:**

1.  **Ensure your Python files are set up correctly.** The `matrix_visualization.py` should define a Flask app and an endpoint (e.g., `/calculate_eigen`) that takes matrix data, performs calculations (likely using NumPy or your `complex_matrix.py`), and returns results as JSON.
    *   Make sure the backend can parse complex numbers sent from the frontend in the format `{real: <value>, imag: <value>}`.
2.  **Open your terminal or command prompt.**
3.  **Navigate to the directory** where your Python files (`matrix_visualization.py`) are saved.
4.  **Run the Flask application:**
    ```bash
    python matrix_visualization.py
    ```
5.  By default, Flask usually starts on `http://127.0.0.1:5000/`. Note the address and port.

**Connecting Frontend to Backend:**

1.  In your `matrix_visualizer.html` file, find the `calcDetAndEigen` JavaScript function.
2.  Change `const useMock = true;` to `const useMock = false;`.
3.  Update the `backendURL` variable if necessary (it's currently commented out but would be something like `const backendURL = 'http://127.0.0.1:5000/calculate_eigen';`). Ensure this URL matches your Flask endpoint.
4.  Refresh `matrix_visualizer.html` in your browser. Now, clicking "Calculate & Visualize" will send requests to your running Python backend.

## Project Structure (Example)
/matrix-visualizer-project/
|-- matrix_visualizer.html # Main frontend file (HTML, CSS, JavaScript)
|-- matrix_visualization.py # Python Flask backend application
|-- complex_matrix.py # (Optional) Custom Python library for complex numbers/matrices
|-- README.md # This file

## How It Works (High-Level)

1.  **User Interaction:** The user selects a matrix size and inputs values into the matrix table. Expressions like `sqrt(2)` or `1+2i` are allowed.
2.  **Frontend Processing (JavaScript):**
    *   When "Calculate & Visualize" is clicked, the `getMatrixFromInput()` function reads the values.
    *   The `evaluateExpression()` function parses each input cell, converting strings with math functions or complex notation into numbers or structured complex objects (e.g., `{real: 1, imag: 2}`).
    *   The `inputMatrix` global variable is updated with these parsed values (primarily real parts are used for the visualization matrix itself).
    *   The raw matrix data (preserving complex objects) is prepared for the backend.
3.  **Backend Communication (if `useMock` is `false`):**
    *   An asynchronous `fetch` request is made to the Python backend endpoint (e.g., `/calculate_eigen`).
    *   The matrix data (and its size) is sent as JSON in the request body.
4.  **Backend Processing (Python/Flask):**
    *   The Flask endpoint receives the JSON data.
    *   The matrix data is parsed. Complex numbers sent as `{real: ..., imag: ...}` are converted to Python's `complex` type.
    *   NumPy (or the custom `complex_matrix.py` library) is used to:
        *   Calculate the determinant.
        *   Calculate eigenvalues and eigenvectors.
    *   The results are formatted as JSON and sent back to the frontend.
5.  **Displaying Results (JavaScript):**
    *   The frontend receives the JSON response from the backend (or uses mock data).
    *   The "Determinant" and "Eigenvalues & Eigenvectors" sections in the output panel are updated via `updateEigenResultsUI()`.
    *   The `eigenData` global variable is populated.
6.  **3D Visualization Rendering (JavaScript Canvas API):**
    *   The `redraw()` function is called.
    *   **View Matrix:** A 4x4 view matrix is created based on current mouse/button-controlled rotation (`viewRotationX`, `viewRotationY`) and zoom (`zoomLevel`). This matrix defines the camera's perspective.
    *   **Model Matrix:** A 4x4 model matrix is created from the `inputMatrix` (using the real parts of the numbers for visualization). This matrix represents the transformation applied by the user's input.
    *   **Transformations:**
        *   `finalTransformMatrix = viewMatrix * modelMatrix`.
        *   Points for axes, cube vertices, and grid lines are defined.
        *   Original elements (axes, cube, grid) are transformed by `viewMatrix`.
        *   Transformed elements are transformed by `finalTransformMatrix`.
        *   Eigenvectors (real components) are scaled and transformed by `viewMatrix` (as they represent directions in world space).
    *   **Projection:** `project3D()` converts 3D points (after transformation) into 2D screen coordinates, applying perspective.
    *   **Drawing:** Functions like `drawLine3D()`, `drawAxes()`, `drawCube()`, `drawGrid()`, and `drawEigenvectors()` use the HTML5 Canvas 2D context (`ctx`) to draw lines and shapes based on the projected 2D coordinates.

## Technical Stack

*   **Frontend:** HTML, CSS, Vanilla JavaScript (no external libraries for core math or rendering).
    *   Custom JavaScript expression parser.
    *   Custom JavaScript 3D rendering engine using HTML5 Canvas API.
*   **Backend (Optional):** Python, Flask, NumPy.