# Delhi University B.Sc. (Hons.) Computer Science
## Mathematics for Computing — Maxima Practical Record Write-Up

---

## Practical 1 (`P01.mac`)

- **Aim:** To create real and complex vectors and matrices in Maxima and find their transpose and conjugate transpose.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  load("eigen")$

  v: matrix([1], [2], [3])$
  A: matrix([1, 2, 3], [4, 5, 6])$

  cv: matrix([1 + %i], [2 - 3*%i], [4*%i])$
  cA: matrix([1 + %i, 2 - %i], [3, 4 + 2*%i])$

  display(v, transpose(v))$
  display(A, transpose(A))$
  display(cv, ctranspose(cv))$
  display(cA, ctranspose(cA))$
  ```
- **Input & Output:**
  - **Input:**
    - Real vector: $v = \begin{bmatrix} 1 \\ 2 \\ 3 \end{bmatrix}$, Real matrix: $A = \begin{bmatrix} 1 & 2 & 3 \\ 4 & 5 & 6 \end{bmatrix}$
    - Complex vector: $cv = \begin{bmatrix} 1+i \\ 2-3i \\ 4i \end{bmatrix}$, Complex matrix: $cA = \begin{bmatrix} 1+i & 2-i \\ 3 & 4+2i \end{bmatrix}$
  - **Output:**
    - `transpose(v)` $= \begin{bmatrix} 1 & 2 & 3 \end{bmatrix}$
    - `transpose(A)` $= \begin{bmatrix} 1 & 4 \\ 2 & 5 \\ 3 & 6 \end{bmatrix}$
    - `ctranspose(cv)` $= \begin{bmatrix} 1-i & 2+3i & -4i \end{bmatrix}$
    - `ctranspose(cA)` $= \begin{bmatrix} 1-i & 3 \\ 2+i & 4-2i \end{bmatrix}$
- **Result:** The transpose of the real vector/matrix and the conjugate transpose of the complex vector/matrix were computed successfully.

---

## Practical 2 (`P02.mac`)

- **Aim:** To reduce a given matrix into row echelon form and find its rank using Maxima.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  A: matrix([1, 2, -1, 3], [2, 4, 1, 9], [1, 2, 2, 6])$

  E: echelon(A)$
  r: rank(A)$

  display(A, E, r)$
  ```
- **Input & Output:**
  - **Input:**
    $$A = \begin{bmatrix} 1 & 2 & -1 & 3 \\ 2 & 4 & 1 & 9 \\ 1 & 2 & 2 & 6 \end{bmatrix}$$
  - **Output:**
    $$E = \begin{bmatrix} 1 & 2 & -1 & 3 \\ 0 & 0 & 1 & 1 \\ 0 & 0 & 0 & 0 \end{bmatrix}, \quad r = 2$$
- **Result:** The matrix was reduced to echelon form and its rank was found to be $2$.

---

## Practical 3 (`P03.mac`)

- **Aim:** To find the cofactor matrix, determinant, adjoint, and inverse of a square matrix in Maxima.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  A: matrix([1, 2, 3], [0, 4, 5], [1, 0, 6])$
  n: length(A)$

  C: genmatrix(lambda([i, j], (-1)^(i + j) * determinant(minor(A, i, j))), n, n)$
  detA: determinant(A)$
  adjA: adjoint(A)$
  invA: invert(A)$

  display(A, C, detA, adjA, invA)$
  ```
- **Input & Output:**
  - **Input:**
    $$A = \begin{bmatrix} 1 & 2 & 3 \\ 0 & 4 & 5 \\ 1 & 0 & 6 \end{bmatrix}$$
  - **Output:**
    - Cofactor matrix: $C = \begin{bmatrix} 24 & 5 & -4 \\ -12 & 3 & 2 \\ -2 & -5 & 4 \end{bmatrix}$
    - Determinant: $\det(A) = 22$
    - Adjoint: $\text{adj}(A) = \begin{bmatrix} 24 & -12 & -2 \\ 5 & 3 & -5 \\ -4 & 2 & 4 \end{bmatrix}$
    - Inverse: $A^{-1} = \begin{bmatrix} \frac{12}{11} & -\frac{6}{11} & -\frac{1}{11} \\ \frac{5}{22} & \frac{3}{22} & -\frac{5}{22} \\ -\frac{2}{11} & \frac{1}{11} & \frac{2}{11} \end{bmatrix}$
- **Result:** The cofactors, determinant ($22$), adjoint, and inverse of matrix $A$ were found accurately.

---

## Practical 4 (`P04.mac`)

- **Aim:** To solve a system of non-homogeneous and homogeneous linear equations using the Gauss elimination method.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  vars: [x, y, z]$

  /* 1. Non-Homogeneous System: A*X = B */
  A: matrix([1, 2, 1], [2, 5, 1], [1, 1, 3])$
  B: matrix([4], [7], [7])$
  aug1: addcol(A, B)$
  U1: echelon(aug1)$
  z_val: U1[3][4] / U1[3][3]$
  y_val: (U1[2][4] - U1[2][3]*z_val) / U1[2][2]$
  x_val: (U1[1][4] - U1[1][2]*y_val - U1[1][3]*z_val) / U1[1][1]$
  sol_nonhom: [x = x_val, y = y_val, z = z_val]$
  display(aug1, U1, sol_nonhom)$

  /* 2. Homogeneous System: H*X = 0 */
  H: matrix([1, 2, -1], [2, 5, 1], [1, 3, 2])$
  aug2: addcol(H, zeromatrix(3, 1))$
  U2: echelon(aug2)$
  eqs2: makelist(sum(U2[i][j]*vars[j], j, 1, 3) = U2[i][4], i, 1, 3)$
  sol_hom: linsolve(eqs2, vars)$
  display(aug2, U2, sol_hom)$
  ```
- **Input & Output:**
  - **Input (Non-Homogeneous):**
    $$x + 2y + z = 4,\quad 2x + 5y + z = 7,\quad x + y + 3z = 7$$
    $$\text{aug1} = \begin{bmatrix} 1 & 2 & 1 & 4 \\ 2 & 5 & 1 & 7 \\ 1 & 1 & 3 & 7 \end{bmatrix}$$
  - **Output (Non-Homogeneous):**
    $$U_1 = \begin{bmatrix} 1 & 2 & 1 & 4 \\ 0 & 1 & -1 & -1 \\ 0 & 0 & 1 & 2 \end{bmatrix}, \quad \text{sol\_nonhom} = [x = 0,\; y = 1,\; z = 2]$$
  - **Input (Homogeneous):**
    $$x + 2y - z = 0,\quad 2x + 5y + z = 0,\quad x + 3y + 2z = 0$$
    $$\text{aug2} = \begin{bmatrix} 1 & 2 & -1 & 0 \\ 2 & 5 & 1 & 0 \\ 1 & 3 & 2 & 0 \end{bmatrix}$$
  - **Output (Homogeneous):**
    $$U_2 = \begin{bmatrix} 1 & 2 & -1 & 0 \\ 0 & 1 & 3 & 0 \\ 0 & 0 & 0 & 0 \end{bmatrix}, \quad \text{sol\_hom} = [x = 7r_1,\; y = -3r_1,\; z = r_1]$$
- **Result:** Both the non-homogeneous system ($x=0, y=1, z=2$) and the homogeneous system ($x=7r_1, y=-3r_1, z=r_1$) were solved using Gauss elimination.

---

## Practical 5 (`P05.mac`)

- **Aim:** To solve a system of homogeneous linear equations using the Gauss-Jordan (reduced row echelon form) method.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  load("linearalgebra")$

  A: matrix([1, 2, -1], [2, 5, 1], [1, 3, 2])$
  aug: addcol(A, zeromatrix(3, 1))$

  R: echelon(aug)$
  for i: 1 thru length(R) do (
    p: 0,
    for j: 1 thru length(R[1]) while p = 0 do if R[i][j] # 0 then p: j,
    if p > 0 then
      for k: 1 thru i - 1 do R: rowop(R, k, i, R[k][p])
  )$

  vars: [x, y, z]$
  eqs: makelist(sum(R[i][j]*vars[j], j, 1, 3) = R[i][4], i, 1, 3)$
  sol: linsolve(eqs, vars)$

  display(aug, R, sol)$
  ```
- **Input & Output:**
  - **Input:**
    $$x + 2y - z = 0,\quad 2x + 5y + z = 0,\quad x + 3y + 2z = 0$$
    $$\text{aug} = \begin{bmatrix} 1 & 2 & -1 & 0 \\ 2 & 5 & 1 & 0 \\ 1 & 3 & 2 & 0 \end{bmatrix}$$
  - **Output:**
    $$R = \begin{bmatrix} 1 & 0 & -7 & 0 \\ 0 & 1 & 3 & 0 \\ 0 & 0 & 0 & 0 \end{bmatrix}, \quad \text{sol} = [x = 7r_1,\; y = -3r_1,\; z = r_1]$$
- **Result:** The homogeneous system was reduced to RREF via the Gauss-Jordan method, giving the solution $x = 7r_1,\; y = -3r_1,\; z = r_1$.

---

## Practical 6 (`P06.mac`)

- **Aim:** To find bases for the column space, null space, row space, and left null space of a matrix in Maxima.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  load("linearalgebra")$

  A: matrix([1, 2, 3, 1], [2, 4, 6, 2], [1, 1, 2, 3])$

  col_space: columnspace(A)$
  null_space: nullspace(A)$
  row_space: columnspace(transpose(A))$
  left_null_space: nullspace(transpose(A))$

  display(A, col_space, null_space, row_space, left_null_space)$
  ```
- **Input & Output:**
  - **Input:**
    $$A = \begin{bmatrix} 1 & 2 & 3 & 1 \\ 2 & 4 & 6 & 2 \\ 1 & 1 & 2 & 3 \end{bmatrix}$$
  - **Output:**
    - `col_space` $= \text{span}\left(\begin{bmatrix} 1 \\ 2 \\ 1 \end{bmatrix}, \begin{bmatrix} 2 \\ 4 \\ 1 \end{bmatrix}\right)$
    - `null_space` $= \text{span}\left(\begin{bmatrix} 0 \\ 7 \\ -5 \\ 1 \end{bmatrix}, \begin{bmatrix} 1 \\ 1 \\ -1 \\ 0 \end{bmatrix}\right)$
    - `row_space` $= \text{span}\left(\begin{bmatrix} 1 \\ 1 \\ 2 \\ 3 \end{bmatrix}, \begin{bmatrix} 1 \\ 2 \\ 3 \\ 1 \end{bmatrix}\right)$
    - `left_null_space` $= \text{span}\left(\begin{bmatrix} 2 \\ -1 \\ 0 \end{bmatrix}\right)$
- **Result:** The bases of all four fundamental subspaces of matrix $A$ were generated successfully.

---

## Practical 7 (`P07.mac`)

- **Aim:** To check linear dependence of vectors, express a target vector and matrix as linear combinations, and find the transition matrix between two bases.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  /* 1. Linear Dependence Check */
  S: transpose(matrix([1, 1, 0], [1, 0, 1], [2, 1, 1]))$
  is_dependent: is(rank(S) < length(S[1]))$
  display(S, rank(S), is_dependent)$

  /* 2. Target Vector & Matrix as Linear Combination */
  B1: transpose(matrix([1, 1, 0], [1, 0, 1], [0, 1, 1]))$
  target_vec: matrix([4], [3], [5])$
  coeffs_vec: invert(B1) . target_vec$
  display(B1, target_vec, coeffs_vec)$

  M1: matrix([1, 0], [0, 0])$
  M2: matrix([0, 1], [1, 0])$
  M3: matrix([0, 0], [0, 1])$
  T_mat: matrix([3, 4], [4, -2])$
  eqs_mat: flatten(args(c1*M1 + c2*M2 + c3*M3 - T_mat))$
  coeffs_mat: linsolve(eqs_mat, [c1, c2, c3])$
  display(T_mat, coeffs_mat)$

  /* 3. Transition Matrix Between Two Bases */
  B2: transpose(matrix([1, 0, 0], [1, 1, 0], [1, 1, 1]))$
  P_B1_to_B2: invert(B2) . B1$
  P_B2_to_B1: invert(B1) . B2$
  display(B1, B2, P_B1_to_B2, P_B2_to_B1)$
  ```
- **Input & Output:**
  - **Part 1 (Linear Dependence):**
    - Input: $S = \begin{bmatrix} 1 & 1 & 2 \\ 1 & 0 & 1 \\ 0 & 1 & 1 \end{bmatrix}$
    - Output: $\text{rank}(S) = 2 < 3 \implies \text{is\_dependent} = \text{true}$
  - **Part 2 (Linear Combinations):**
    - Vector input: $B_1 = \begin{bmatrix} 1 & 1 & 0 \\ 1 & 0 & 1 \\ 0 & 1 & 1 \end{bmatrix}$, $\text{target\_vec} = \begin{bmatrix} 4 \\ 3 \\ 5 \end{bmatrix}$
    - Vector output: $\text{coeffs\_vec} = \begin{bmatrix} 1 \\ 3 \\ 2 \end{bmatrix}$ (so $\text{target\_vec} = 1v_1 + 3v_2 + 2v_3$)
    - Matrix input: $T_{\text{mat}} = \begin{bmatrix} 3 & 4 \\ 4 & -2 \end{bmatrix}$ using $M_1, M_2, M_3$
    - Matrix output: $[c_1 = 3,\; c_2 = 4,\; c_3 = -2]$ (so $T_{\text{mat}} = 3M_1 + 4M_2 - 2M_3$)
  - **Part 3 (Transition Matrices):**
    - Input: $B_1 = \begin{bmatrix} 1 & 1 & 0 \\ 1 & 0 & 1 \\ 0 & 1 & 1 \end{bmatrix}$, $B_2 = \begin{bmatrix} 1 & 1 & 1 \\ 0 & 1 & 1 \\ 0 & 0 & 1 \end{bmatrix}$
    - Output:
      $$P_{B_1 \to B_2} = \begin{bmatrix} 0 & 1 & -1 \\ 1 & -1 & 0 \\ 0 & 1 & 1 \end{bmatrix}, \quad P_{B_2 \to B_1} = \begin{bmatrix} \frac{1}{2} & 1 & \frac{1}{2} \\ \frac{1}{2} & 0 & \frac{1}{2} \\ -\frac{1}{2} & 0 & \frac{1}{2} \end{bmatrix}$$
- **Result:** Linear dependence was verified, the target vector and matrix were written as linear combinations, and both transition matrices were computed.

---

## Practical 8 (`P08.mac`)

- **Aim:** To find an orthonormal basis from a given set of linearly independent vectors using the Gram-Schmidt process.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  load("eigen")$

  V: [[1, 1, 0], [1, 0, 1], [0, 1, 1]]$

  orth_basis: gramschmidt(V)$
  orthonormal_basis: radcan(map(lambda([u], u / sqrt(u . u)), orth_basis))$

  display(V, orth_basis, orthonormal_basis)$
  ```
- **Input & Output:**
  - **Input:**
    $$V = [[1, 1, 0],\; [1, 0, 1],\; [0, 1, 1]]$$
  - **Output:**
    - Orthogonal basis: `orth_basis` $= \left[[1, 1, 0],\; \left[\frac{1}{2}, -\frac{1}{2}, 1\right],\; \left[-\frac{2}{3}, \frac{2}{3}, \frac{2}{3}\right]\right]$
    - Orthonormal basis:
      $$\left[\left[\frac{1}{\sqrt{2}}, \frac{1}{\sqrt{2}}, 0\right],\; \left[\frac{1}{\sqrt{6}}, -\frac{1}{\sqrt{6}}, \frac{\sqrt{2}}{\sqrt{3}}\right],\; \left[-\frac{1}{\sqrt{3}}, \frac{1}{\sqrt{3}}, \frac{1}{\sqrt{3}}\right]\right]$$
- **Result:** An orthonormal basis for the given vector space was obtained using Gram-Schmidt orthogonalization and normalization.

---

## Practical 9 (`P09.mac`)

- **Aim:** To find eigenvalues and eigenvectors of a matrix, check its diagonalizability, and verify the Cayley-Hamilton theorem.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  load("eigen")$

  A: matrix([1, 2, 0], [2, 1, 0], [0, 0, 3])$
  n: length(A)$

  evals: eigenvalues(A)$
  evecs: eigenvectors(A)$

  P: apply(addcol, map(lambda([v], transpose(matrix(v))), apply(append, evecs[2])))$
  is_diagonalizable: is(rank(P) = n)$
  D: invert(P) . A . P$
  display(A, evals, evecs, P, is_diagonalizable, D)$

  p: expand(charpoly(A, lam))$
  CH: sum(coeff(p, lam, k) * (A^^k), k, 1, n) + coeff(p, lam, 0) * ident(n)$
  display(p, CH)$
  ```
- **Input & Output:**
  - **Input:**
    $$A = \begin{bmatrix} 1 & 2 & 0 \\ 2 & 1 & 0 \\ 0 & 0 & 3 \end{bmatrix}$$
  - **Output:**
    - Eigenvalues (with multiplicities): `[[3, -1], [2, 1]]` ($\lambda = 3$ with multiplicity $2$, $\lambda = -1$ with multiplicity $1$)
    - Eigenvectors: $[1, 1, 0],\; [0, 0, 1]$ for $\lambda = 3$, and $[1, -1, 0]$ for $\lambda = -1$
    - Modal matrix: $P = \begin{bmatrix} 1 & 0 & 1 \\ 1 & 0 & -1 \\ 0 & 1 & 0 \end{bmatrix}$, `is_diagonalizable = true`
    - Diagonal form: $D = P^{-1}AP = \begin{bmatrix} 3 & 0 & 0 \\ 0 & 3 & 0 \\ 0 & 0 & -1 \end{bmatrix}$
    - Characteristic polynomial: $p(\lambda) = -\lambda^3 + 5\lambda^2 - 3\lambda - 9$
    - Cayley-Hamilton check: $CH = p(A) = \begin{bmatrix} 0 & 0 & 0 \\ 0 & 0 & 0 \\ 0 & 0 & 0 \end{bmatrix}$
- **Result:** The matrix $A$ was confirmed diagonalizable with eigenvalues $3, 3, -1$, and the Cayley-Hamilton theorem was verified ($p(A) = O$).

---

## Practical 10 (`P10.mac`)

- **Aim:** To encode the message `"Linear Algebra is fun"` into numerical blocks using a nonsingular key matrix and decode it back using the inverse matrix.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  load("stringproc")$

  msg: "Linear Algebra is fun"$
  nums: map(cint, charlist(msg))$

  E: matrix([1, 2, 1], [0, 1, 2], [1, 3, 4])$
  detE: determinant(E)$

  blocks: makelist([nums[3*i - 2], nums[3*i - 1], nums[3*i]], i, 1, length(nums)/3)$
  P_mat: transpose(apply(matrix, blocks))$

  C_mat: E . P_mat$
  E_inv: invert(E)$
  D_mat: E_inv . C_mat$

  decoded_nums: flatten(args(transpose(D_mat)))$
  decoded_msg: apply(sconcat, map(ascii, decoded_nums))$

  display(msg, E, detE, P_mat, C_mat, E_inv, D_mat, decoded_msg)$
  ```
- **Input & Output:**
  - **Input:**
    - Message: `"Linear Algebra is fun"` (21 characters $\to$ 7 blocks of 3 ASCII codes)
    - Encoding matrix: $E = \begin{bmatrix} 1 & 2 & 1 \\ 0 & 1 & 2 \\ 1 & 3 & 4 \end{bmatrix}$ ($\det(E) = 1$)
  - **Output:**
    - Plaintext matrix:
      $$P_{\text{mat}} = \begin{bmatrix} 76 & 101 & 32 & 103 & 114 & 105 & 102 \\ 105 & 97 & 65 & 101 & 97 & 115 & 117 \\ 110 & 114 & 108 & 98 & 32 & 32 & 110 \end{bmatrix}$$
    - Encoded matrix:
      $$C_{\text{mat}} = \begin{bmatrix} 396 & 409 & 270 & 403 & 340 & 367 & 446 \\ 325 & 325 & 281 & 297 & 161 & 179 & 337 \\ 831 & 848 & 659 & 798 & 533 & 578 & 893 \end{bmatrix}$$
    - Inverse key matrix: $E^{-1} = \begin{bmatrix} -2 & -5 & 3 \\ 2 & 3 & -2 \\ -1 & -1 & 1 \end{bmatrix}$
    - Decoded matrix $D_{\text{mat}} = E^{-1}C_{\text{mat}} = P_{\text{mat}}$
    - Decoded message: `"Linear Algebra is fun"`
- **Result:** The message `"Linear Algebra is fun"` was successfully encoded using $E$ and decoded back identically using $E^{-1}$.

---

## Practical 11 (`P11.mac`)

- **Aim:** To compute the gradient of a scalar field $f(x, y, z)$ in Maxima.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  load("vect")$
  scalefactors([x, y, z])$

  f: x^2*y + y*z^3 + 3*x*z$
  grad_f: ev(express(grad(f)), diff)$

  display(f, grad_f)$
  ```
- **Input & Output:**
  - **Input:**
    $$f(x, y, z) = x^2y + yz^3 + 3xz$$
  - **Output:**
    $$\nabla f = [2xy + 3z,\; x^2 + z^3,\; 3yz^2 + 3x]$$
- **Result:** The gradient vector $\nabla f$ of the given scalar field was computed accurately.

---

## Practical 12 (`P12.mac`)

- **Aim:** To compute the divergence of a vector field $\mathbf{F}(x, y, z)$ in Maxima.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  load("vect")$
  scalefactors([x, y, z])$

  F: [x^2*y, 2*y*z^2, x*z^3]$
  div_F: ev(express(div(F)), diff)$

  display(F, div_F)$
  ```
- **Input & Output:**
  - **Input:**
    $$\mathbf{F}(x, y, z) = [x^2y,\; 2yz^2,\; xz^3]$$
  - **Output:**
    $$\nabla \cdot \mathbf{F} = 3xz^2 + 2z^2 + 2xy$$
- **Result:** The scalar divergence $\nabla \cdot \mathbf{F}$ of the given vector field was computed successfully.

---

## Practical 13 (`P13.mac`)

- **Aim:** To compute the curl of a vector field $\mathbf{F}(x, y, z)$ in Maxima.
- **Software Used:** Maxima
- **Maxima Commands / Code:**
  ```maxima
  load("vect")$
  scalefactors([x, y, z])$

  F: [x*y^2, 2*x^2*y*z, -3*y*z^2]$
  curl_F: ev(express(curl(F)), diff)$

  display(F, curl_F)$
  ```
- **Input & Output:**
  - **Input:**
    $$\mathbf{F}(x, y, z) = [xy^2,\; 2x^2yz,\; -3yz^2]$$
  - **Output:**
    $$\nabla \times \mathbf{F} = [-3z^2 - 2x^2y,\; 0,\; 4xyz - 2xy]$$
- **Result:** The curl vector $\nabla \times \mathbf{F}$ of the given vector field was computed successfully.
