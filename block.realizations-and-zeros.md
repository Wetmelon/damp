# Realizations and zeros

Changes a `StateSpace`'s state coordinates: similarity transforms, balancing, and canonical and staircase forms. Finds the invariant zeros of a state-space model with any number of inputs and outputs, `transmission_zeros` (MATLAB®'s tzero).

Header <damp/systems/realization.hpp>, Header <damp/systems/zeros.hpp>, Category LTI models

## Overview

Every function here keeps the input-output behaviour and changes only the state basis, z = T·x (T is MATLAB®'s transform): a general similarity, diagonal balancing, the real modal form, the SISO controllable / observable canonical and companion forms, and the controllability / observability staircase forms of any model. `TransferFunction` realizes the same canonical forms directly from coefficients (`to_controllable_canonical_form`, `to_observable_canonical_form`).

Companion-type forms (canonical, companion) carry the characteristic polynomial's coefficients, so their sensitivity to rounding grows quickly with the order: use them for small models and analysis; deploy a physical, modal, or balanced realization.

The zeros are the finite λ at which the system matrix

$$
P(\lambda) = \begin{bmatrix} A - \lambda I & B \\ C & D \end{bmatrix}
$$

loses rank below its normal rank. The pencil is reduced by orthogonal transformations to a square regular pencil with the same finite zeros (Emami-Naeini & Van Dooren), whose generalized eigenvalues the QZ algorithm then computes (`mat::generalized_eigenvalues`). No transfer-function coefficients are formed and D is never inverted.

```cpp
// G(s) = [1/(s+1) 2/(s+2); 1/(s+3) 1/(s+4)]: det G(s)·∏(s+k) = −(s² + 5s + 2)
constexpr StateSpace sys{
    .A = {{-1.0, 0.0, 0.0, 0.0}, {0.0, -2.0, 0.0, 0.0}, {0.0, 0.0, -3.0, 0.0}, {0.0, 0.0, 0.0, -4.0}},
    .B = {{1.0, 0.0}, {0.0, 1.0}, {1.0, 0.0}, {0.0, 1.0}},
    .C = {{1.0, 2.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}},
}; // StateSpace<4, 2, 2>
constexpr auto z = transmission_zeros(sys);
static_assert(z.success && z.n_zeros == 2); // z.zeros[0 .. 2) = (−5 ± √17)/2
```

## StateScaling

A model in balanced state coordinates, and the diagonal scaling that took it there.

The scaling is x = diag(2^exponent)·x̃: powers of two, so it is exact in floating point.

| Field | Type | Meaning |
| --- | --- | --- |
| `sys` | `StateSpace<NX, NU, NY, T, NW, NV>` | The model in the scaled state x̃. |
| `exponent` | `damp::array<int, NX>` | x_i = 2^exponent_i · x̃_i (0: state unscaled). |

- `scale();`: The scale factors 2^exponent: x = diag(scale)·x̃, so MATLAB®'s T (x̃ = T x) is diag(1 / scale).

```cpp
constexpr ColVec<NX, T> scale() const;
```

## StateTransformResult

A model in new state coordinates z = transform·x, and the transform that took it there.

| Field | Type | Meaning |
| --- | --- | --- |
| `sys` | `StateSpace<NX, NU, NY, T, NW, NV>` | The model in the new coordinates. |
| `transform` | `Matrix<NX, NX, T>` | z = transform·x (MATLAB®'s T). |
| `success` | `bool` | status == `DesignStatus::ok`. |
| `status` | `design::DesignStatus` | ok, or why there is no such form. |

## StaircaseFormResult

A model in staircase coordinates, the orthogonal transform that took it there, and its rank.

| Field | Type | Meaning |
| --- | --- | --- |
| `sys` | `StateSpace<NX, NU, NY, T, NW, NV>` | The model in staircase coordinates. |
| `transform` | `Matrix<NX, NX, T>` | z = transform·x, orthogonal. |
| `rank` | `size_t` | Controllable (observable) states: the last rank states of z. |
| `success` | `bool` | status == `DesignStatus::ok`. |
| `status` | `design::DesignStatus` | ok, or why the staircase failed. |

## TransmissionZerosResult

The finite invariant zeros of a state-space model and their count.

`zeros`[0..`n_zeros`) hold them; a complex pair occupies two consecutive entries. At most NX zeros are finite.

| Field | Type | Meaning |
| --- | --- | --- |
| `zeros` | `damp::array<damp::complex<T>, NX>` | Finite zeros, the first `n_zeros` entries. |
| `n_zeros` | `size_t` | Number of finite zeros. |
| `success` | `bool` | status == `DesignStatus::ok`. |
| `status` | `design::DesignStatus` | ok, `non_finite_model` (a non-finite entry), or `not_converged` (QZ). |

- `as<U>();`: The same zeros in the scalar `U`.

```cpp
template<typename U>
constexpr TransmissionZerosResult<NX, U> as() const;
```

## Functions

- `balance_states(sys);`: Balances a model by a diagonal state scaling, so A, B, and C have comparable magnitudes.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StateScaling<NX, NU, NY, T, NW, NV> balance_states(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Applies the Parlett–Reinsch iteration (LAPACK's xGEBAL) to $\left[\begin{smallmatrix} A & B \\ C & 0 \end{smallmatrix}\right] $ with the inputs and outputs held fixed: only the states are scaled, x = D·x̃ with D = diag(2^e), giving $(D^{-1} A D,\; D^{-1} B,\; C D,\; D)$ and $D^{-1} G$ for the noise input. Each state's row (its A row and B row) and column (its A column and C column), off the diagonal, then have 2-norms within a factor of two of each other. The scaling is kept only where it pays, so a state whose own dynamics dominate its couplings is left alone. A state in counts beside one in metres stops costing digits in eigenvalue, Riccati, and frequency-response computations. The scaling is a similarity by powers of two, so it is exact and the transfer function does not change.

A model with a non-finite entry is returned unscaled.

| Argument | Meaning |
| --- | --- |
| `sys` | Model, continuous or discrete. |

Returns: The balanced model and its scaling exponents.

Note

Compare with MATLAB®'s ssbal(sys), and with prescale(sys), which also scales the states but chooses the factors over a frequency band; `matlab::prescale` is this function.

#### References

- "Balancing a Matrix for Calculation of Eigenvalues and Eigenvectors" (Parlett & Reinsch, 1969)
- LAPACK xGEBAL (JOB = 'S')

- `modal_form(sys);`: Transforms a model to its real modal form: A block diagonal, one block per mode.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StateTransformResult<NX, NU, NY, T, NW, NV> modal_form(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

A real eigenvalue λ is a 1 × 1 block; a complex pair σ ± jω is the 2 × 2 block $\left[\begin{smallmatrix} \sigma & \omega \\ -\omega & \sigma \end{smallmatrix}\right] $, ω > 0. The modes come from the real Schur form of the balanced A (Francis QR, the same path as `mat::compute_eigenvalues`), which a unit block upper-triangular similarity then splits into its diagonal blocks by solving one small Sylvester equation per block pair (Bavely–Stewart), and a diagonal scaling brings each 2 × 2 block to the form above. With x = X·z, the result is $(X^{-1} A X,\; X^{-1} B,\; C X,\; D)$ and $X^{-1} G$, the inverses applied by LU solves; `transform` is $X^{-1}$ (z = transform·x), MATLAB®'s T.

The block structure is exact by construction, and the transform is certified by the residual of A·X = X·A_modal. Close eigenvalues make X ill-conditioned, as in any modal decomposition.

Statuses: `DesignStatus::not_converged` when the QR iteration does not deflate or the certificate fails; `DesignStatus::singular` for a defective A (a repeated eigenvalue with fewer eigenvectors than its multiplicity, such as a double integrator), which has no modal form, or a transform that cannot be solved against.

| Argument | Meaning |
| --- | --- |
| `sys` | Model, continuous or discrete. |

Returns: The modal model, the transform z = transform·x, and status.

Note

Compare with MATLAB®'s [csys, T] = canon(sys, 'modal'); `matlab::canon` is the alias.

#### References

- "An Algorithm for Computing Reducing Subspaces by Block Diagonalization" (Bavely & Stewart, 1979), SIAM J. Numer. Anal. 16(2)
- "Matrix Computations" (Golub & Van Loan, 2013), §7.6 (invariant subspace computations)

- `similarity_transform(sys, transform);`: Changes a model's state basis to z = T·x: (T·A·T⁻¹, T·B, C·T⁻¹, D), and T·G for the noise input.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StateTransformResult<NX, NU, NY, T, NW, NV> similarity_transform(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const Matrix<NX, NX, T>& transform);
```

T⁻¹ is never formed: one LU factorization of Tᵀ gives A·T⁻¹ and C·T⁻¹ as solves of $T^\top Y^\top = (\cdot)^\top$. The transfer function does not change. A singular T (one LU cannot pivot through) is refused with `DesignStatus::singular`.

| Argument | Meaning |
| --- | --- |
| `sys` | Model, continuous or discrete. |
| `transform` | The transform T, z = T·x. |

Returns: The model in z, the transform, and status.

Note

Compare with MATLAB®'s ss2ss(sys, T); `matlab::ss2ss` is the alias.

- `controllable_canonical_form(sys);`: Transforms a SISO model to controllable canonical form: ones on A's superdiagonal, −α in its last row, B = eₙ.

```cpp
template<size_t NX, typename T, size_t NW, size_t NV>
constexpr StateTransformResult<NX, 1, 1, T, NW, NV> controllable_canonical_form(
    const StateSpace<NX, 1, 1, T, NW, NV>& sys);
```

The same matrices as `TransferFunction::to_controllable_canonical_form` of the model's transfer function, reached from the state-space model by z = T·x with $T = W_{cc} W_c^{-1}$, where $W_c = [b, Ab, \ldots, A^{n-1}b] $ is the controllability matrix and $W_{cc}$ that of the canonical pair. The characteristic coefficients come from the same matrix (Cayley–Hamilton: $W_c \alpha = -A^n b$), so A and B are exact by construction; C and G are transformed by solves. The result is certified by its first 2n Markov parameters C·Aᵏ·B, which the fastest mode dominates, and, when A is invertible to working precision, its first n inverse moments C·A⁻ᵏ·B, which the slowest mode dominates, each to √ε of its size: a companion form loses digits with the order and the spread of the modes, and one that has lost too many is refused.

Statuses: `DesignStatus::singular` when (A, b) is not controllable (W_c singular); `DesignStatus::not_converged` when the Markov certificate fails.

| Argument | Meaning |
| --- | --- |
| `sys` | SISO model, continuous or discrete. |

Returns: The canonical model, the transform z = transform·x, and status.

Note

Compare with MATLAB®'s ss(tf(sys)) for a SISO model.

#### References

- "Linear System Theory and Design" (Chen, 1999), §4.3.1

- `observable_canonical_form(sys);`: Transforms a SISO model to observable canonical form: ones on A's subdiagonal, −α in its last column, C = eₙᵀ.

```cpp
template<size_t NX, typename T, size_t NW, size_t NV>
constexpr StateTransformResult<NX, 1, 1, T, NW, NV> observable_canonical_form(
    const StateSpace<NX, 1, 1, T, NW, NV>& sys);
```

The dual of `controllable_canonical_form` and the same matrices as `TransferFunction::to_observable_canonical_form`: z = T·x with $T = W_{oo}^{-1} W_o$, $W_o = [c; cA; \ldots; cA^{n-1}] $ the observability matrix, and the coefficients from $W_o^\top \alpha = -(cA^n)^\top$. A and C are exact by construction, B and G are transformed, and the result is certified by its Markov parameters as the controllable form.

Statuses: `DesignStatus::singular` when (A, c) is not observable; `DesignStatus::not_converged` when the Markov certificate fails.

| Argument | Meaning |
| --- | --- |
| `sys` | SISO model, continuous or discrete. |

Returns: The canonical model, the transform z = transform·x, and status.

#### References

- "Linear System Theory and Design" (Chen, 1999), §5.3

- `companion_form(sys);`: Transforms a SISO model to companion form, MATLAB®'s canon(sys, 'companion'): B = e₁, −α in A's last column.

```cpp
template<size_t NX, typename T, size_t NW, size_t NV>
constexpr StateTransformResult<NX, 1, 1, T, NW, NV> companion_form(
    const StateSpace<NX, 1, 1, T, NW, NV>& sys);
```

z = W_c⁻¹·x, with W_c the controllability matrix: A becomes $W_c^{-1} A W_c$, whose first n − 1 columns are e₂ … eₙ and whose last is −α (the characteristic polynomial sⁿ + Σ αⱼ·sʲ), B becomes e₁, and C becomes C·W_c, the Markov parameters. A and B are exact by construction; the result is certified by its Markov parameters and inverse moments, as `controllable_canonical_form`.

Statuses: `DesignStatus::singular` when (A, b) is not controllable; `DesignStatus::not_converged` when the Markov certificate fails.

| Argument | Meaning |
| --- | --- |
| `sys` | SISO model, continuous or discrete. |

Returns: The companion model, the transform z = transform·x, and status.

Note

Compare with MATLAB®'s [csys, T] = canon(sys, 'companion'); `matlab::canon` is the alias.

- `controllability_staircase(sys);`: Transforms a model to controllability staircase form, its controllable part split off by an orthogonal transform.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StaircaseFormResult<NX, NU, NY, T, NW, NV> controllability_staircase(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

z = T·x with T orthogonal, in MATLAB®'s layout $\bar A = \left[\begin{smallmatrix} A_{nc} & 0 \\ A_{21} & A_c \end{smallmatrix}\right] $, $\bar B = \left[\begin{smallmatrix} 0 \\ B_c \end{smallmatrix}\right] $, $\bar C = [C_{nc}\; C_c] $, with the last `rank` states controllable and the uncontrollable modes in $A_{nc}$; A_c is itself in staircase (block Hessenberg) form. Any number of inputs and outputs. Built by column-pivoted Householder reflections, so it is backward stable: the input step's rank is decided against n·ε·‖B‖_F and each coupling step's against n·ε·‖A‖_F, each relative to the matrix it reads, so the rank does not depend on the units of the input; the entries below that are set to zero. The transform is certified by A and B reconstructing to those tolerances.

Statuses: `DesignStatus::non_finite_model` for a model with a non-finite entry; `DesignStatus::not_converged` when the certificate fails.

| Argument | Meaning |
| --- | --- |
| `sys` | Model, continuous or discrete. |

Returns: The staircase model, the orthogonal transform z = transform·x, the controllable rank, and status.

Note

Compare with MATLAB®'s [Abar, Bbar, Cbar, T, k] = ctrbf(A, B, C), rank = sum(k); `matlab::ctrbf` is the alias.

#### References

- "The Generalized Eigenstructure Problem in Linear System Theory" (Van Dooren, 1981), IEEE TAC 26(1)

- `observability_staircase(sys);`: Transforms a model to observability staircase form, its observable part split off by an orthogonal transform.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StaircaseFormResult<NX, NU, NY, T, NW, NV> observability_staircase(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

The dual of `controllability_staircase`, in MATLAB®'s layout $\bar A = \left[\begin{smallmatrix} A_{no} & A_{12} \\ 0 & A_o \end{smallmatrix}\right] $, $\bar B = \left[\begin{smallmatrix} B_{no} \\ B_o \end{smallmatrix}\right] $, $\bar C = [0\; C_o] $, with the last `rank` states observable: the controllability staircase of (Aᵀ, Cᵀ), transposed back.

Statuses: as `controllability_staircase`.

| Argument | Meaning |
| --- | --- |
| `sys` | Model, continuous or discrete. |

Returns: The staircase model, the orthogonal transform z = transform·x, the observable rank, and status.

Note

Compare with MATLAB®'s [Abar, Bbar, Cbar, T, k] = obsvf(A, B, C), rank = sum(k); `matlab::obsvf` is the alias.

- `transmission_zeros(sys);`: Finds the finite invariant zeros of a state-space model with any number of inputs and outputs.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr TransmissionZerosResult<NX, T> transmission_zeros(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

The zeros of the system matrix P(λ) = [A − λI, B; C, D]: the finite λ at which it loses rank below its normal rank. For a minimal realization these are the transmission zeros. A non-minimal one adds its decoupling zeros: an unobservable mode of a square or tall model, an uncontrollable mode of a square or wide one. Continuous or discrete alike (the zeros are in s or z).

The model is first scaled by powers of two (exact): states balanced as A is, time by the size of A, inputs and outputs to unit size. Then the reduction of Emami-Naeini and Van Dooren: the procedure reduce leaves a model with the same finite zeros whose D has full row rank, the same on the dual model leaves a square D of full rank, and an orthogonal compression of the columns of [C D] onto D leaves the square regular pencil A_f − λE_f, n_f ≤ NX, whose generalized eigenvalues (QZ) are the zeros. Each rank decision takes as zero what is at most (NX + NY)(NX + NU)·ε·‖S‖_F, S the scaled system matrix, so a D at roundoff level is treated as zero and its zeros as infinite, and a small D above it gives the large finite zeros it implies. Only orthogonal transformations are used: the zeros are those of a system within that tolerance of the scaled model.

A zero of a non-square model exists only for special data (a zero common to every output, a decoupling zero); a generic non-square model has none.

Statuses: `DesignStatus::non_finite_model` for a non-finite entry; `DesignStatus::not_converged` when the QZ iteration does not converge.

| Argument | Meaning |
| --- | --- |
| `sys` | Model, continuous or discrete, any NU and NY. |

Returns: `TransmissionZerosResult`: zeros[0 .. `n_zeros`), success, and status.

Note

Compare with MATLAB®'s tzero(sys); `matlab::tzero` is the alias.

#### References

- "Computation of zeros of linear multivariable systems" (Emami-Naeini & Van Dooren, 1982), Automatica 18(4)
- "The computation of Kronecker's canonical form of a singular pencil" (Van Dooren, 1979), Linear Algebra Appl. 27
- "An Algorithm for Generalized Matrix Eigenvalue Problems" (Moler & Stewart, 1973), SIAM J. Numer. Anal. 10(2)
