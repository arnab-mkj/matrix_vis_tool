# Developer Guide: Matrix Visualizer & Eigen-Solver

## 1. Introduction

This guide provides an in-depth explanation of the Matrix Visualizer & Eigen-Solver project. It's intended for developers looking to understand, maintain, or extend the application. The project combines a rich HTML/JavaScript frontend for user interaction and 3D visualization with an optional Python/Flask backend for performing complex mathematical computations.

The core functionalities include:
*   User input for 2x2, 3x3, or 4x4 matrices, including complex numbers and simple expressions.
*   Calculation of determinant, eigenvalues, and eigenvectors.
*   Interactive 3D visualization of the matrix transformation, including axes, a unit cube, a grid, and eigenvectors.

## 2. Project Architecture

The project is primarily divided into two main parts:

*   **Frontend (Client-Side):**
    *   **File:** `matrix_visualizer.html` (or similar)
    *   **Technologies:** HTML, CSS, Vanilla JavaScript
    *   **Responsibilities:**
        *   User Interface (UI) rendering and management.
        *   Handling user input for matrix values and visualization controls.
        *   Parsing mathematical expressions and complex numbers from input fields.
        *   Implementing a custom 3D rendering engine using the HTML5 Canvas API.
        *   Managing view state (rotation, zoom).
        *   Communicating with the backend (if enabled) via `fetch` API.
        *   Displaying results.
*   **Backend (Server-Side - Optional but recommended for full functionality):**
    *   **File (Example):** `matrix_visualization.py`
    *   **Technologies:** Python, Flask, NumPy
    *   **Responsibilities:**
        *   Providing an API endpoint (e.g., `/calculate_eigen`).
        *   Receiving matrix data from the frontend.
        *   Parsing the input matrix, including complex numbers.
        *   Performing computationally intensive tasks:
            *   Calculating the determinant.
            *   Calculating eigenvalues and eigenvectors using NumPy.
        *   Returning results to the frontend in JSON format.

## 3. Frontend Deep Dive (JavaScript in `matrix_visualizer.html`)

The frontend is where most of the user interaction and visualization logic resides.

### 3.1. Global State Variables

Several global JavaScript variables manage the application's state:

*   `canvas`, `ctx`: References to the HTML5 canvas element and its 2D rendering context.
*   `viewRotationX`, `viewRotationY`: Store the current rotation angles for the 3D view.
*   `zoomLevel`: Stores the current zoom level for the 3D view.
*   `inputMatrix`: A 2D array storing the current matrix values *as evaluated by the frontend* (can be numbers or complex objects from `evaluateExpression`). This is primarily used for deriving the real-valued transformation matrix for visualization.
*   `eigenData`: An array storing the eigenvalues and eigenvectors received from the backend (or mock data). Each element is typically `[eigenvalue_string, [eigenvector_component_strings]]`.
*   `currentMatrixSize`: An integer (2, 3, or 4) indicating the current N x N matrix dimension.
*   `isDragging`, `lastMouseX`, `lastMouseY`: Used for mouse-drag rotation control.

### 3.2. Initialization (`window.onload` -> `init()`)

1.  **`init()` function:**
    *   Gets references to the canvas and its 2D context.
    *   Calls `updateMatrixInputSize(true)`:
        *   Reads the selected matrix size from the dropdown.
        *   Dynamically generates the HTML `<table>` for matrix input cells.
        *   Sets default values (identity matrix).
        *   Calls `resetMatrix()`, which in turn calls `clearResults()` and `redraw()`.
        *   Dynamically creates the HTML structure for displaying eigen results based on `currentMatrixSize`.
    *   Calls `setupCanvasEventListeners()`: Attaches event listeners for `mousedown`, `mousemove`, `mouseup`, `mouseleave` (for drag rotation), and `wheel` (for zoom) to the canvas.

### 3.3. User Input and Matrix Handling

1.  **Matrix Size Selection (`matrixSize` dropdown):**
    *   `onchange="updateMatrixInputSize()"`: Triggers regeneration of the input table and resets the view.
2.  **Matrix Cell Input:** Users type values into `<input type="text">` cells.
3.  **`getMatrixFromInput()`:**
    *   Called when "Calculate & Visualize" is clicked or when an example is loaded.
    *   Reads the value from each matrix input cell.
    *   For each cell value, it calls `evaluateExpression(inputValue)`.
    *   Populates two representations:
        *   `inputMatrix` (global): Stores the evaluated values (numbers or complex objects). This is used by `createModelTransformMatrix()` to extract real components for visualization.
        *   `rawMatrixForBackend`: An array formatted specifically for sending to the backend. Complex numbers are structured as `{real: <num>, imag: <num>}`. This array is returned by the function.
4.  **`evaluateExpression(expr)`:**
    *   A crucial custom parser for handling user input.
    *   **Capabilities:**
        *   Handles simple numbers (e.g., `1.5`, `-10`).
        *   Handles `i` and `-i`.
        *   Parses complex numbers in formats like `a+bi`, `a-bi`, `bi`, `a`, `sqrt(negative_number)`.
        *   Evaluates `sqrt(expression)`.
        *   Evaluates simple fractions `a/b`.
        *   Handles basic complex arithmetic for `sqrt` and division.
    *   **Output:** Returns a number if the expression is purely real, or an object `{real, imag, isComplex: true, toString: fn}` if complex. Returns the original string if unparseable.
5.  **Button Actions:**
    *   `resetMatrix()`: Sets input cells to the identity matrix, updates `inputMatrix`, clears `eigenData` and results, and redraws.
    *   `loadExampleMatrix()`: Populates input cells with predefined example values based on `currentMatrixSize`, then calls `getMatrixFromInput()` to update internal state and redraws.

### 3.4. 3D Math Library (Custom)

A set of functions for basic 3D vector and 4x4 matrix operations. Matrices are typically 16-element arrays in row-major order.

*   **Vector Operations:** `dot()`, `cross()`, `length()`, `add()`, `sub()`, `scale()`, `normalize()`.
*   **Matrix Operations:**
    *   `createMatrix4Identity()`: Returns a 4x4 identity matrix.
    *   `multiplyMatrix4(a, b)`: Multiplies two 4x4 matrices.
    *   `transformPoint(matrix, point)`: Transforms a 3D/4D point `[x,y,z,w]` by a 4x4 matrix.

### 3.5. Rendering Pipeline (`redraw()` and associated functions)

This is the core of the visualization. `redraw()` is called whenever the view or matrix changes.

1.  **`redraw()` Orchestration:**
    *   Clears the canvas: `ctx.clearRect(0, 0, canvas.width, canvas.height)`.
    *   Saves canvas state: `ctx.save()`.
    *   **View Matrix (`createViewMatrix()`):**
        *   Constructs a 4x4 rotation matrix based on `viewRotationX` (tilt) and `viewRotationY` (pan).
        *   This matrix transforms world coordinates to camera/view space.
    *   **Model Matrix (`createModelTransformMatrix()`):**
        *   Constructs a 4x4 transformation matrix from the current `inputMatrix`.
        *   It iterates through `inputMatrix`, taking the *real part* of complex numbers for visualization purposes.
        *   If a value isn't a valid number, it defaults (e.g., to 0 or 1 on the diagonal).
        *   This matrix transforms model/object coordinates to world space.
    *   **Final Transformation Matrix:**
        *   `finalTransformMatrix = multiplyMatrix4(viewMatrix, modelMatrix);`
        *   This combined matrix transforms model coordinates directly to view space.
    *   **Drawing Scene Elements:**
        *   **Original/Reference Elements (transformed only by `viewMatrix`):**
            *   `drawGrid(viewMatrix, ...)`: Draws a reference grid.
            *   `drawAxes(viewMatrix)`: Draws reference X, Y, Z axes.
            *   `drawCube(viewMatrix, ...)`: Draws a reference unit cube.
        *   **Transformed Elements (transformed by `finalTransformMatrix`):**
            *   `drawGrid(finalTransformMatrix, ...)`: Draws the grid transformed by the input matrix.
            *   `drawAxes(finalTransformMatrix)`: Draws the transformed axes.
            *   `drawCube(finalTransformMatrix, ...)`: Draws the transformed unit cube.
        *   **Eigenvectors (`drawEigenvectors(viewMatrix)`):**
            *   Iterates through `eigenData`.
            *   For each eigenvector, extracts real components (up to 3D or 4D).
            *   Normalizes and scales the vector.
            *   The eigenvector (a direction in world space) is transformed by the `viewMatrix` for display.
            *   `drawLine3D` is used to draw the vector.
    *   Restores canvas state: `ctx.restore()`.

2.  **Projection (`project3D(point3d, width, height, zoom)`)**
    *   Takes a 3D point (potentially a 4-component homogeneous coordinate `[x,y,z,w]`).
    *   Performs perspective division: `x/w`, `y/w`, `z/w`.
    *   Applies a simple perspective projection formula to convert 3D view-space coordinates to 2D screen coordinates.
    *   `zoomLevel` affects the `fovFactor`, scaling the projection.
    *   Handles points behind the camera by returning `null`.

3.  **Drawing Primitives:**
    *   `drawLine3D(p1_3d, p2_3d, color, lineWidth)`:
        *   Takes two 3D points (in world or model space, depending on the transform applied before calling).
        *   Projects both points to 2D screen space using `project3D()`.
        *   If both projections are valid, draws a line on the canvas using `ctx.moveTo()` and `ctx.lineTo()`.

4.  **Drawing Scene Objects:**
    *   `drawAxes(transformMatrix)`: Defines origin and endpoints for X, Y, Z axes, transforms them using `transformMatrix`, then calls `drawLine3D`.
    *   `drawCube(transformMatrix, ...)`: Defines vertices and edges for a unit cube, transforms vertices, then calls `drawLine3D` for each edge.
    *   `drawGrid(transformMatrix, ...)`: Defines lines for a grid on the Z=0 plane, transforms endpoints, then calls `drawLine3D`.

### 3.6. Interaction Logic

1.  **`setupCanvasEventListeners()`:**
    *   **Mouse Drag (`mousedown`, `mousemove`, `mouseup`, `mouseleave`):**
        *   Sets `isDragging` flag.
        *   Calculates mouse movement delta.
        *   Updates `viewRotationY` (pan) and `viewRotationX` (tilt).
        *   Calls `redraw()`.
    *   **Mouse Wheel (`wheel`):**
        *   Prevents default page scroll.
        *   Calculates a `zoomFactor`.
        *   Calls `zoomView(zoomFactor)`.
2.  **Button Controls:**
    *   `rotateViewManually(deltaY, deltaX)`: Directly adjusts `viewRotationY`, `viewRotationX` and redraws.
    *   `zoomView(factor)`: Multiplies `zoomLevel` by `factor`, clamps it, and redraws.
    *   `resetView()`: Resets `viewRotationX`, `viewRotationY`, `zoomLevel` to defaults and redraws.

### 3.7. Backend Communication & Results (`calcDetAndEigen()`)

1.  **`async function calcDetAndEigen()`:**
    *   Calls `clearResults()`.
    *   Calls `getMatrixFromInput()` to get `matrixForBackend` and update `inputMatrix` for visualization.
    *   Sets an error message to "Calculating...".
    *   **Mock Data Path (`useMock = true`):**
        *   Simulates a delay.
        *   Provides hardcoded mock results for determinant, eigenvalues, and eigenvectors based on `currentMatrixSize`.
        *   Populates `eigenData`.
        *   Calls `updateEigenResultsUI(eigenData)`.
        *   Clears the "Calculating..." message.
    *   **Actual Backend Path (`useMock = false`):**
        *   Uses `fetch` API to make a `POST` request to `backendURL`.
        *   **Request Body:** `JSON.stringify({ matrix: matrixForBackend, size: currentMatrixSize })`.
        *   **Response Handling:**
            *   If `response.ok` is false, throws an error.
            *   Parses the JSON response: `results = await response.json()`.
            *   Updates determinant display.
            *   Populates `eigenData` from `results.eigenvalues` and `results.eigenvectors`.
            *   Calls `updateEigenResultsUI(eigenData)`.
            *   Clears error/calculating message.
        *   **Error Handling:** Catches errors and displays them in the `errorMessage` div.
    *   Calls `redraw()` to update the visualization (especially eigenvectors).

2.  **`updateEigenResultsUI(data)`:**
    *   Iterates through the expected number of eigenvalues/vectors based on `currentMatrixSize`.
    *   Populates the corresponding `<span>` elements in the "Results" panel with data from the `data` (which is `eigenData`).
    *   Handles cases where data might be missing or incomplete.
    *   Hides/shows result fields based on `currentMatrixSize`.

## 4. Backend Deep Dive (Conceptual Python/Flask - `matrix_visualization.py`)

This section describes the expected behavior of the Python backend.

### 4.1. Flask Application Setup

*   A standard Flask app is initialized.
*   CORS (Cross-Origin Resource Sharing) might be needed if frontend and backend are served from different origins during development (e.g., `from flask_cors import CORS; CORS(app)`).

### 4.2. API Endpoint (e.g., `/calculate_eigen`)

*   **Method:** `POST`
*   **Request Format:** Expects JSON data:
    ```json
    {
        "matrix": [
            [val11, val12, ...],
            [val21, val22, ...],
            ...
        ],
        "size": N
    }
    ```
    Where `valXY` can be a number, a string (if the frontend couldn't parse it fully but expects backend to try), or a complex number object like `{ "real": <num>, "imag": <num> }`.
*   **Processing Steps:**
    1.  **Receive Request:** Get JSON data from `request.get_json()`.
    2.  **Parse Matrix Data (e.g., a helper function `parse_matrix_data`):**
        *   Iterate through the received `matrix` list.
        *   Convert each element into a Python `complex` number.
            *   If it's a dictionary `{ "real": r, "imag": i }`, use `complex(r, i)`.
            *   If it's a number, use `complex(number)`.
            *   If it's a string like "1+2i", use `complex("1+2j")` (replace 'i' with 'j').
            *   Handle potential `ValueError` during conversion.
        *   Store these complex numbers in a NumPy array of `dtype=np.complex128`.
    3.  **Perform Calculations (using NumPy):**
        *   `determinant = np.linalg.det(numpy_matrix)`
        *   `eigenvalues, eigenvectors_matrix = np.linalg.eig(numpy_matrix)`
            *   `eigenvalues` will be a 1D array.
            *   `eigenvectors_matrix` will be a 2D array where each *column* is an eigenvector corresponding to the eigenvalue at the same index.
    4.  **Format Results:**
        *   Convert determinant to string (potentially formatted).
        *   Convert eigenvalues (complex numbers) to strings (e.g., `"a+bj"` or `"a"` if imag is zero).
        *   Convert eigenvectors (columns of complex numbers) into lists of strings.
    5.  **Construct JSON Response:**
        ```json
        {
            "determinant": "string_value",
            "eigenvalues": ["eigval1_str", "eigval2_str", ...],
            "eigenvectors": [
                ["vec1_comp1_str", "vec1_comp2_str", ...],
                ["vec2_comp1_str", "vec2_comp2_str", ...],
                ...
            ]
        }
        ```
    6.  **Return Response:** `return jsonify(response_data)`

### 4.3. Error Handling

*   Use `try-except` blocks for parsing and calculations.
*   If an error occurs, return a JSON response with an error message and an appropriate HTTP status code (e.g., 400 for bad input, 500 for server error).
    ```json
    { "error": "Descriptive error message" }
    ```

## 5. Data Flow Summary (User Clicks "Calculate & Visualize")

1.  **Frontend:** User clicks button.
2.  **Frontend (JS):** `calcDetAndEigen()` is called.
3.  **Frontend (JS):** `getMatrixFromInput()` reads UI, calls `evaluateExpression()` for each cell, prepares `matrixForBackend`.
4.  **Frontend (JS):** `fetch` POST request sent to backend with `matrixForBackend` and `size`.
5.  **Backend (Python):** Flask endpoint receives request.
6.  **Backend (Python):** JSON data is parsed into a NumPy complex matrix.
7.  **Backend (Python):** NumPy calculates determinant, eigenvalues, eigenvectors.
8.  **Backend (Python):** Results are formatted into JSON.
9.  **Backend (Python):** JSON response sent to frontend.
10. **Frontend (JS):** `fetch` promise resolves, response JSON is parsed.
11. **Frontend (JS):** `eigenData` is populated. `updateEigenResultsUI()` updates the display.
12. **Frontend (JS):** `redraw()` is called, updating the 3D canvas visualization (including new eigenvectors if any).

## 6. Key Algorithms & Concepts

*   **Custom Expression Parsing (`evaluateExpression`):** A mini-parser to provide flexibility in user input without external libraries.
*   **3D Graphics Pipeline (Simplified):**
    *   **Model Transformation:** Moving objects from their local space to world space (done by `createModelTransformMatrix`).
    *   **View Transformation:** Positioning and orienting the camera in world space (done by `createViewMatrix`).
    *   **Projection Transformation:** Converting 3D view-space coordinates to 2D screen coordinates with perspective (done by `project3D`).
    *   The order is typically `ScreenCoord = Projection * View * Model * LocalCoord`.
*   **Homogeneous Coordinates:** Implicitly used by employing 4x4 matrices for 3D transformations, allowing translations to be part of the matrix multiplication. Points are `[x,y,z,1]`.
*   **Row-Major Matrix Order:** JavaScript arrays for matrices are 1D and interpreted as row-major.
*   **Eigen Decomposition:** The mathematical process of finding eigenvalues and eigenvectors, handled by `np.linalg.eig()` in the backend.

## 7. Potential Areas for Extension & Improvement

*   **Advanced Expression Parsing:** Integrate a more robust math parsing library (like Math.js, if desired, though the goal was vanilla JS) or expand the custom parser for more functions and operators.
*   **Visualization Enhancements:**
    *   Shading, lighting for the cube.
    *   Different projection modes (orthographic).
    *   Visualizing complex components of eigenvectors.
    *   Animating transformations.
*   **UI/UX Improvements:**
    *   Better error feedback and input validation.
    *   Saving/loading matrix configurations.
    *   More sophisticated UI controls.
*   **Backend Robustness:** More comprehensive error handling and input sanitization.
*   **Code Organization (Frontend):** For larger JS codebases, consider modules (ES6 modules) or a more structured approach (e.g., classes for Matrix, Vector, Renderer).
*   **Performance:** For very complex scenes or larger matrices, optimize drawing routines or consider WebGL for hardware acceleration (though this would be a major rewrite).
*   **Unit Tests:** Add unit tests for `evaluateExpression`, 3D math functions, and backend calculation logic.

This guide should serve as a solid foundation for understanding the project's internals. Happy developing!