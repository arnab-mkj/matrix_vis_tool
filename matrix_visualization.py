from flask import Flask, render_template, request, jsonify
import json
import math
import random
import uuid
from complex_matrix import Complex, MatrixS

app = Flask(__name__)

# Basic Linear Algebra
def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

def cross(u, v):
    return [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0]
    ]

def veclength(v):
    return math.sqrt(dot(v, v))

def vecadd(u, v):
    return [u[0] + v[0], u[1] + v[1], u[2] + v[2]]

def vecsub(u, v):
    return [u[0] - v[0], u[1] - v[1], u[2] - v[2]]

def vecmul(v, a):
    return [v[0] * a, v[1] * a, v[2] * a]

def normalize(v):
    return vecmul(v, 1.0 / veclength(v))

def matvecmul(m, v):
    return [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2]
    ]

def matmul(m, n):
    return [
        [
            m[0][0] * n[0][0] + m[0][1] * n[1][0] + m[0][2] * n[2][0],
            m[0][0] * n[0][1] + m[0][1] * n[1][1] + m[0][2] * n[2][1],
            m[0][0] * n[0][2] + m[0][1] * n[1][2] + m[0][2] * n[2][2]
        ],
        [
            m[1][0] * n[0][0] + m[1][1] * n[1][0] + m[1][2] * n[2][0],
            m[1][0] * n[0][1] + m[1][1] * n[1][1] + m[1][2] * n[2][1],
            m[1][0] * n[0][2] + m[1][1] * n[1][2] + m[1][2] * n[2][2]
        ],
        [
            m[2][0] * n[0][0] + m[2][1] * n[1][0] + m[2][2] * n[2][0],
            m[2][0] * n[0][1] + m[2][1] * n[1][1] + m[2][2] * n[2][1],
            m[2][0] * n[0][2] + m[2][1] * n[1][2] + m[2][2] * n[2][2]
        ]
    ]

def muladd(m, p, v):
    return [
        m[0][0] * p[0] + m[0][1] * p[1] + m[0][2] * p[2] + v[0],
        m[1][0] * p[0] + m[1][1] * p[1] + m[1][2] * p[2] + v[1],
        m[2][0] * p[0] + m[2][1] * p[1] + m[2][2] * p[2] + v[2]
    ]

def toAffine(m):
    return [
        [m[0][0], m[0][1], m[0][2], 0],
        [m[1][0], m[1][1], m[1][2], 0],
        [m[2][0], m[2][1], m[2][2], 0],
        [0, 0, 0, 1]
    ]

def affinemul(M, N):
    R = [[0, 0, 0, 0] for _ in range(4)]
    for m in range(4):
        for n in range(4):
            for i in range(4):
                R[m][n] += M[m][i] * N[i][n]
    return R

def affinevecmul(M, v):
    m = M[3][0] * v[0] + M[3][1] * v[1] + M[3][2] * v[2] + M[3][3]
    return [
        (M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2] + M[0][3]) / m,
        (M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2] + M[1][3]) / m,
        (M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2] + M[2][3]) / m
    ]

# Flask routes
@app.route('/')
def index():
    return render_template('index.html')

@app.route('/matrix', methods=['POST'])
def update_matrix():
    data = request.json
    matrix = data.get('matrix', [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    MS = MatrixS(4)
    MS.v = [[Complex(float(matrix[i][j])) for j in range(4)] for i in range(4)]
    det2 = MS.resize(2).determinant().re
    det3 = MS.resize(3).determinant().re
    det4 = MS.determinant().re
    try:
        eig3 = MS.resize(3).eigs()
        eig4 = MS.eigs()
    except Exception as e:
        return jsonify({
            'error': str(e),
            'det2': det2,
            'det3': det3,
            'det4': det4,
            'eig3': [],
            'eig4': []
        })
    eig3 = [[e[0].toFixed(6), [x.toFixed(3) for x in e[1]], abs(e[0].im) < 1e-6] for e in eig3]
    eig4 = [[e[0].toFixed(6), [x.toFixed(3) for x in e[1]], abs(e[0].im) < 1e-6 and e[1][3].abs() < 1e-6] for e in eig4]
    return jsonify({
        'det2': det2,
        'det3': det3,
        'det4': det4,
        'eig3': eig3,
        'eig4': eig4
    })

@app.route('/models')
def get_models():
    # Generate 4x4x4 grid model
    vertices = []
    indices = [[[0 for _ in range(5)] for _ in range(5)] for _ in range(5)]
    index = 1
    for i in range(-2, 3):
        for j in range(-2, 3):
            for k in range(-2, 3):
                vertices.append([i * 0.5, j * 0.5, k * 0.5])  # Scale by 0.5
                indices[i+2][j+2][k+2] = index
                index += 1

    edges = []
    for i in range(5):
        for j in range(5):
            for k in range(5):
                if i < 4:
                    edges.append([indices[i][j][k]-1, indices[i+1][j][k]-1])  # 0-based
                if j < 4:
                    edges.append([indices[i][j][k]-1, indices[i][j+1][k]-1])
                if k < 4:
                    edges.append([indices[i][j][k]-1, indices[i][j][k+1]-1])

    # Format vertices and edges as strings
    vs = ';'.join([','.join(map(str, vertex)) for vertex in vertices])
    es = ';'.join([','.join(map(str, edge)) for edge in edges])

    models = [
        # {
        #     "name": "cube",
        #     "vertices": "-1,-1,-1;-1,1,-1;1,1,-1;1,-1,-1;-1,-1,1;-1,1,1;1,1,1;1,-1,1",
        #     "edges": "0,1;1,2;0,3;2,3;0,4;1,5;2,6;3,7;4,5;5,6;4,7;6,7"
        # },
        {
            "name": "grid4x4x4",
            "vertices": vs,
            "edges": es
        }
    ]
    return jsonify(models)

if __name__ == '__main__':
    app.run(debug=True)