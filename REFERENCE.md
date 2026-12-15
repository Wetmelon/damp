# API Reference

Auto-generated from `@brief` doc comments in `inc/damp/`. Regenerate with `python tools/gen_reference.py`. Flat A→Z view: [REFERENCE_INDEX.md](REFERENCE_INDEX.md).

Compile-time (or init-time) control design in the firmware tree (variant gains as `constexpr`); same runtime objects in SIL. Scope: [docs/known_limitations.md](docs/known_limitations.md).

`damp::design::` is the design-time shelf (not for PWM-rate): heavy solvers and Result structs. Domain packs (motor / power / full motion kits) are not assumed present in the public core tree.


- [API Reference](#api-reference)
  - [Core, configuration \& backend vocabulary](#core-configuration--backend-vocabulary)
  - [Scalar math, complex \& frames](#scalar-math-complex--frames)
  - [Linear algebra](#linear-algebra)
  - [LTI systems (SS / TF / ZPK / discretize)](#lti-systems-ss--tf--zpk--discretize)
  - [Design-time synthesis (not PWM-rate)](#design-time-synthesis-not-pwm-rate)
  - [Runtime controllers](#runtime-controllers)
  - [Observers \& estimators](#observers--estimators)
  - [Filters \& signal conditioning](#filters--signal-conditioning)
  - [Trajectory value types](#trajectory-value-types)
  - [Kinematics / pose](#kinematics--pose)
  - [Motor control pack (if present)](#motor-control-pack-if-present)
  - [Embedded helpers (controls-adjacent utilities)](#embedded-helpers-controls-adjacent-utilities)
  - [Frequency-domain analysis (host)](#frequency-domain-analysis-host)
  - [Simulation / SIL harness (host)](#simulation--sil-harness-host)
  - [MATLAB®-style aliases (host)](#matlab-style-aliases-host)
  - [Math backends](#math-backends)
  - [Examples](#examples)


> **Substrate — types every path uses**

## Core, configuration & backend vocabulary

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`AnalyticDynamics`](inc/damp/concepts.hpp#L348) | Dynamics that provide their own Jacobians: f.jacobian(x, u) → DynamicsJacobian |
| [`AnalyticMeasurement`](inc/damp/concepts.hpp#L374) | A Measurement that provides its own Jacobians: h.jacobian(x, u) → MeasurementJacobian |
| [`Clamped`](inc/damp/backend.hpp#L405) | A value clamped to an interval and the end it was clamped to (damp::clamp_with_side) |
| [`ClampSide`](inc/damp/backend.hpp#L385) | The end of an interval a clamp took a value to (damp::clamp_with_side): none, the lower end (the value came up to lo) or the upper end (it came down to hi). Its value is the side's sign: lower −1, upper +1 |
| [`Dynamics`](inc/damp/concepts.hpp#L310) | Continuous-time nonlinear dynamics ẋ = f(x, u): a callable returning ẋ as a ColVec<NX, T> |
| [`DynamicsJacobian`](inc/damp/concepts.hpp#L329) | Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u) |
| [`FeedbackLaw`](inc/damp/concepts.hpp#L227) | An LQ or MPC law that holds outputs at r: control(r), step(r, m), and track(u, r, m) in place of step while another source drives the plant (u the input applied) |
| [`FeedbackRuntime`](inc/damp/concepts.hpp#L211) | Shared lifecycle of an LQ or MPC runtime: measurement, time update, applied input |
| [`HoldsLimits`](inc/damp/concepts.hpp#L119) | A law whose run-time limits are read with limits() and set with set_limits(lim) |
| [`Measurement`](inc/damp/concepts.hpp#L323) | Nonlinear measurement y = h(x, u): a callable returning y as a ColVec<NY, T> |
| [`MeasurementJacobian`](inc/damp/concepts.hpp#L336) | Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u) |
| [`optional`](inc/damp/backend.hpp#L186) | The optional of a toolchain with no C++ standard headers (ETL_NO_STL) |
| [`ParameterEstimator`](inc/damp/concepts.hpp#L274) | Online grey-box parameter estimator: physical parameters + gating |
| [`PatternMeasurement`](inc/damp/concepts.hpp#L368) | A Measurement whose jacobian(x, u) returns C = ∂h/∂x as an NY × NX PatternMatrix: zeros and ones known at compile time, the other entries computed at (x, u) |
| [`ReadsLimits`](inc/damp/concepts.hpp#L108) | A law whose limits are read with limits(): every law's, a `constexpr` design's Law<kRes, T>'s too, whose limits are constants of the type |
| [`RecursiveEstimator`](inc/damp/concepts.hpp#L192) | The recursive filter contract: KalmanFilter's surface |
| [`ReportsCommand`](inc/damp/concepts.hpp#L135) | A law that reports the command its last tick returned: last_command() |
| [`ReportsUpdateStatus`](inc/damp/concepts.hpp#L167) | An estimator that reports what its last measurement update did: last_status() |
| [`ReportsValidity`](inc/damp/concepts.hpp#L141) | A law that says whether it runs: valid() is false when it was built from a design it refuses |
| [`ResetsEstimate`](inc/damp/concepts.hpp#L174) | An estimator restarted from an estimate and its covariance: reset(x0, P0), the covariance checked as at construction (valid() false until one that is a covariance) |
| [`SignalSource`](inc/damp/concepts.hpp#L259) | Self-clocked signal source: u = step(), finished when done() |
| [`SisoController`](inc/damp/concepts.hpp#L97) | Scalar output-feedback controller: u = step(r, y), fixed rate |
| [`SisoLaw`](inc/damp/concepts.hpp#L157) | The whole SISO runtime contract: a SisoController that reads its limits, tracks, reports its command and says whether it runs |
| [`SisoTracking`](inc/damp/concepts.hpp#L131) | A SISO law that hands over without a bump: track(u, r, y) in place of step(r, y) while another source drives the plant, u the input it applies |
| [`StateEstimator`](inc/damp/concepts.hpp#L246) | State estimator: x̂ = step(y, u) — the fused per-tick form |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`array_as`](inc/damp/backend.hpp#L476) | Element-wise static_cast of a damp::array to scalar type U (precision rebind) |
| [`bit_cast`](inc/damp/backend.hpp#L163) | Reinterpret the bits of from as To, usable in constant evaluation (etl::bit_cast is not, without the STL) |
| [`bit_width`](inc/damp/backend.hpp#L169) | Bits needed to represent value, as int like std::bit_width (etl::bit_width returns T) |
| [`clamp`](inc/damp/backend.hpp#L376) | x clamped to [lo, hi], by value: min(max(lo, x), hi) |
| [`clamp_side`](inc/damp/backend.hpp#L399) | The side clamps took x to, read off what they made of it, `v`: upper where v is below x (it came down to an upper end), lower where above, none where they are equal (v is x itself where nothing bound). One comparison of the operands, the rule damp::clamp_with_side reads one clamp's side by and a law a chain of clamps' (detail::SisoCommand::emit_with_side). A NaN gives one of the three, whichever the comparison gave |
| [`clamp_with_side`](inc/damp/backend.hpp#L432) | x clamped to [lo, hi] as damp::clamp clamps it, and the end it was clamped to |
| [`is_constant_evaluated`](inc/damp/backend.hpp#L156) | True during constant evaluation; the builtin needs no header |
| [`max`](inc/damp/backend.hpp#L339) | The larger of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`min`](inc/damp/backend.hpp#L333) | The smaller of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`minmax`](inc/damp/backend.hpp#L445) | Ordered {min, max} pair returned by value (+1 more overload) |

## Scalar math, complex & frames

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`AlphaBeta`](inc/damp/math/transforms.hpp#L164) | Alpha-beta (stationary-frame) component pair |
| [`complex`](inc/damp/math/complex.hpp#L38) | Constexpr complex number class for compile-time computations |
| [`Convention`](inc/damp/math/transforms.hpp#L68) | Scaling convention for the Clarke/Park family |
| [`DCM`](inc/damp/math/geometry.hpp#L83) | Rotation matrix, active body→parent (SO(3) wrapper over Mat3) |
| [`DirectQuadrature`](inc/damp/math/transforms.hpp#L83) | Direct-quadrature (rotor-frame) component pair |
| [`Euler`](inc/damp/math/geometry.hpp#L224) | Intrinsic Euler angles for sequence Order (default ZYX aerospace YPR) |
| [`EulerOrder`](inc/damp/math/geometry.hpp#L52) | Intrinsic Euler angle sequence (axis order of successive principal rotations) |
| [`InstantaneousPower`](inc/damp/math/transforms.hpp#L458) | Instantaneous active and reactive power |
| [`Quaternion`](inc/damp/math/geometry.hpp#L360) | Unit quaternion rotation (w, x, y, z) (Hamilton product) |
| [`SequenceComponents`](inc/damp/math/transforms.hpp#L515) | Symmetrical (sequence) components of a three-phase phasor set |
| [`SplitReal`](inc/damp/math/split_real.hpp#L47) | A real number split into an exact integer part and a floating-point remainder |
| [`Transform4`](inc/damp/math/geometry.hpp#L777) | 4×4 homogeneous transform (SE(3) interop / DH export) |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`abs`](inc/damp/math/complex.hpp#L363) | Compute magnitude (absolute value) of a complex number (+1 more overload) |
| [`acos`](inc/damp/math/math.hpp#L149) | Arccosine ∈ [0, π]. Input is clamped to [−1, 1] in both paths |
| [`arg`](inc/damp/math/complex.hpp#L374) | Compute argument (phase angle) of a complex number |
| [`asin`](inc/damp/math/math.hpp#L130) | Arcsine ∈ [−π/2, π/2]. Input is clamped to [−1, 1] in both paths so behavior matches at compile and run time (std::asin would return NaN for \|x\| > 1) |
| [`atan`](inc/damp/math/math.hpp#L116) | Single-argument arctangent ∈ (−π/2, π/2) |
| [`atan2`](inc/damp/math/math.hpp#L104) | Two-argument arctangent, atan2(y, x) ∈ [−π, π] |
| [`cbrt`](inc/damp/math/math.hpp#L91) | Cube root (preserves sign for negative x) |
| [`ceil`](inc/damp/math/math.hpp#L380) | Ceiling — smallest integer ≥ x |
| [`clarke_park_transform`](inc/damp/math/transforms.hpp#L405) | Fused Clarke-Park transform (abc → dq) |
| [`clarke_transform`](inc/damp/math/transforms.hpp#L278) | Clarke transform (abc → αβ) |
| [`copysign`](inc/damp/math/math.hpp#L507) | Copy sign — magnitude of mag with the sign of sgn_src |
| [`cos`](inc/damp/math/math.hpp#L168) | Cosine |
| [`db2mag`](inc/damp/math/math.hpp#L575) | Decibels to magnitude, 10^(db/20) |
| [`deg2rad`](inc/damp/math/math.hpp#L597) | Degrees to radians, deg·π/180 |
| [`exp`](inc/damp/math/math.hpp#L231) | Exponential function |
| [`finite_non_negative`](inc/damp/math/math.hpp#L549) | True if x is finite and non-negative (x ≥ 0) |
| [`finite_positive`](inc/damp/math/math.hpp#L539) | True if x is finite and strictly greater than zero |
| [`floor`](inc/damp/math/math.hpp#L368) | Floor — largest integer ≤ x |
| [`fmod`](inc/damp/math/math.hpp#L412) | Floating-point remainder, x − y·trunc(x/y) (sign of x), matching std::fmod's truncated-quotient convention |
| [`hypot`](inc/damp/math/math.hpp#L75) | Euclidean distance hypot(x, y) = √(x² + y²), without overflow |
| [`instantaneous_power`](inc/damp/math/transforms.hpp#L497) | Instantaneous active and reactive power from dq quantities (+1 more overload) |
| [`inverse_clarke_transform`](inc/damp/math/transforms.hpp#L309) | Inverse Clarke transform (αβ → abc) |
| [`inverse_park_clarke_transform`](inc/damp/math/transforms.hpp#L424) | Fused inverse Park-Clarke transform (dq → abc) |
| [`inverse_park_transform`](inc/damp/math/transforms.hpp#L383) | Inverse Park transform (dq → αβ) |
| [`inverse_symmetrical_components`](inc/damp/math/transforms.hpp#L572) | Inverse symmetrical-component transform (012 → abc) |
| [`isfinite`](inc/damp/math/math.hpp#L526) | Finiteness test — false for NaN and ±∞ |
| [`log`](inc/damp/math/math.hpp#L249) | Natural logarithm |
| [`log10`](inc/damp/math/math.hpp#L431) | Base-10 logarithm, log10(x) = ln(x) / ln(10) |
| [`mag2db`](inc/damp/math/math.hpp#L561) | Magnitude to decibels, 20·log10(mag) |
| [`nearbyint`](inc/damp/math/math.hpp#L396) | Round to nearest integer; ties to even (IEEE default / `FE_TONEAREST`) |
| [`park_transform`](inc/damp/math/transforms.hpp#L356) | Park transform (αβ → dq) |
| [`pow`](inc/damp/math/math.hpp#L279) | Power function with a real exponent, base^exponent (+1 more overload) |
| [`rad2deg`](inc/damp/math/math.hpp#L586) | Radians to degrees, rad·180/π |
| [`sgn`](inc/damp/math/math.hpp#L448) | Sign function — −1 if val < 0, 1 if val > 0, 0 if val == 0 |
| [`sin`](inc/damp/math/math.hpp#L181) | Sine |
| [`sincos`](inc/damp/math/math.hpp#L199) | Combined sine and cosine, {sin(x), cos(x)} |
| [`smooth_sign`](inc/damp/math/math.hpp#L495) | Smoothed sign: an odd quintic through ±width, exactly ±1 outside it |
| [`sqrt`](inc/damp/math/complex.hpp#L338) | Compute complex square root (constexpr) (+1 more overload) |
| [`symmetrical_components`](inc/damp/math/transforms.hpp#L543) | Forward symmetrical-component (Fortescue) transform (abc → 012) |
| [`tan`](inc/damp/math/math.hpp#L214) | Tangent |
| [`wrap`](inc/damp/math/math.hpp#L619) | Wrap x into the half-open interval [min, max) (period max − min) |
| [`wrap_pi`](inc/damp/math/math.hpp#L662) | Wrap an angle to [−π, π) |
| [`wrap_two_pi`](inc/damp/math/math.hpp#L680) | Wrap an angle to [0, 2π) |
| [`zero_sequence`](inc/damp/math/transforms.hpp#L251) | Zero-sequence (common-mode) scalar of a three-phase set |

## Linear algebra

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`Block`](inc/damp/matrix/block.hpp#L37) | Block view (non-owning) into a parent matrix |
| [`ColVec`](inc/damp/matrix/colvec.hpp#L28) | Concrete Column vector specialization of Matrix<N, 1, T> |
| [`ColView`](inc/damp/matrix/views.hpp#L331) | Non-owning column view of a matrix |
| [`ConstMatrix`](inc/damp/matrix/const_matrix.hpp#L93) | A matrix that is a constant of its type: no storage, and a product with a vector that has no term for an entry that is exactly 0 |
| [`ConvertsExactly`](inc/damp/matrix/matrix_traits.hpp#L77) | Matrix elements of type From convert to To without rounding: the same type, or a real into the complex of its own precision |
| [`Diagonal`](inc/damp/matrix/views.hpp#L30) | Diagonal view of a square matrix |
| [`EigenResult`](inc/damp/matrix/eigen.hpp#L40) | Eigenvalue computation result |
| [`FullQR`](inc/damp/matrix/decomposition.hpp#L920) | Result of a full (complete) QR factorization |
| [`GeneralizedEigenResult`](inc/damp/matrix/generalized_eigen.hpp#L62) | Generalized eigenvalues of A − λB: the finite ones, and how many there are |
| [`is_matrix_element`](inc/damp/matrix/matrix_traits.hpp#L39) | True if T may be a Matrix element type |
| [`LDLT`](inc/damp/matrix/decomposition.hpp#L292) | LDLᴴ factors with symmetric pivoting: P·A·Pᵀ = L·D·Lᴴ, D block diagonal with 1×1 and 2×2 blocks |
| [`LowerTriangle`](inc/damp/matrix/views.hpp#L164) | Lower triangular view of a square matrix |
| [`Matrix`](inc/damp/matrix/core.hpp#L441) | Fixed-size, stack-allocated matrix for linear algebra operations (+1 more overload) |
| [`MatrixLike`](inc/damp/matrix/matrix_traits.hpp#L95) | Concept for any type that provides 2D matrix-like element access |
| [`MatrixLikeOf`](inc/damp/matrix/matrix_traits.hpp#L105) | Concept for a MatrixLike type with specific dimensions |
| [`NullSpace`](inc/damp/matrix/svd.hpp#L468) | Orthonormal basis for the null space (kernel) of a matrix |
| [`PatternEntry`](inc/damp/matrix/pattern_matrix.hpp#L29) | What an entry of a sparsity pattern is known to be at compile time |
| [`PatternMatrix`](inc/damp/matrix/pattern_matrix.hpp#L509) | A matrix on a sparsity pattern: an entry the pattern knows has no storage, and in a product it has no term (a 0) or no multiply (a 1); the other entries are its values |
| [`QRDecomposition`](inc/damp/matrix/decomposition.hpp#L809) | Thin QR factorization A = QR (Householder) |
| [`RowVec`](inc/damp/matrix/rowvec.hpp#L27) | Row vector specialization of Matrix<1, N, T> |
| [`RowView`](inc/damp/matrix/views.hpp#L202) | Non-owning row view of a matrix |
| [`SamePrecision`](inc/damp/matrix/matrix_traits.hpp#L84) | Two matrix element types mix in one operator without rounding: equal, or a real and the complex of its own precision |
| [`SparsityPattern`](inc/damp/matrix/pattern_matrix.hpp#L60) | Which entries of an R × C matrix are exactly 0, exactly 1, or known only at run time |
| [`SVDResult`](inc/damp/matrix/svd.hpp#L47) | Result of a full singular value decomposition A = U·Σ·Vᴴ |
| [`TransposeView`](inc/damp/matrix/views.hpp#L455) | Non-owning transpose view of a matrix (zero-copy) |
| [`UpperTriangle`](inc/damp/matrix/views.hpp#L123) | Upper triangular view of a square matrix |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`all_of`](inc/damp/matrix/core.hpp#L1664) | Whether p holds for every entry of `A`: the matrix counterpart of std::all_of |
| [`any_of`](inc/damp/matrix/core.hpp#L1688) | Whether p holds for some entry of `A`: the matrix counterpart of std::any_of |
| [`backward_substitute_transpose`](inc/damp/matrix/solve.hpp#L80) | Backward substitution for Lᴴx = b (Lᵀx = b for real T) |
| [`blkdiag`](inc/damp/matrix/concat.hpp#L133) | Block-diagonal assembly of MatrixLike arguments |
| [`cholesky`](inc/damp/matrix/decomposition.hpp#L133) | Cholesky decomposition for positive-definite matrices |
| [`cholesky_solve`](inc/damp/matrix/solve.hpp#L315) | Solve AX = B via Cholesky (A = LLᴴ) |
| [`compute_eigenvalues`](inc/damp/matrix/eigen.hpp#L1155) | Compute the eigenvalues (and Schur vectors) of a real square matrix |
| [`cos`](inc/damp/matrix/functions.hpp#L1351) | Matrix cosine via scaling and double-angle reconstruction |
| [`cosh`](inc/damp/matrix/functions.hpp#L1385) | Matrix hyperbolic cosine cosh(A) = (exp(A) + exp(−A))/2 |
| [`default_tol`](inc/damp/matrix/matrix_traits.hpp#L122) | Type-appropriate default tolerance for floating-point comparisons. float  ~7 decimal digits  → 1e-6 double ~15 decimal digits → 1e-12 |
| [`det`](inc/damp/matrix/functions.hpp#L173) | Matrix determinant det(A) |
| [`diag`](inc/damp/matrix/concat.hpp#L53) | Square diagonal matrix from scalars: diag(10.0, 0.1, 100.0, 10.0) (+4 more overloads) |
| [`eps`](inc/damp/matrix/matrix_traits.hpp#L112) | Machine epsilon of T's real scalar (MATLAB® eps). Scale it by problem size and magnitude to build a relative tolerance |
| [`expm`](inc/damp/matrix/functions.hpp#L696) | Matrix exponential by scaling and squaring (Al-Mohy & Higham 2009) |
| [`forward_substitute`](inc/damp/matrix/solve.hpp#L52) | Forward substitution for Lx = b |
| [`full_qr`](inc/damp/matrix/decomposition.hpp#L938) | Full QR factorization via Householder reflections (real or complex T) |
| [`generalized_eigenvalues`](inc/damp/matrix/generalized_eigen.hpp#L616) | Generalized eigenvalues of the real pencil A − λB: the λ with det(A − λB) = 0 |
| [`hcat`](inc/damp/matrix/concat.hpp#L157) | Horizontal concatenation (same row count) |
| [`infinity_norm`](inc/damp/matrix/functions.hpp#L39) | Infinity norm ‖A‖∞: maximum absolute row sum |
| [`inverse`](inc/damp/matrix/solve.hpp#L500) | Inverse A⁻¹ of a square matrix, by mat::solve(A, I) |
| [`is_symmetric_or_hermitian`](inc/damp/matrix/decomposition.hpp#L89) | True if A equals its transpose (real) or conjugate transpose (complex) |
| [`ldlt`](inc/damp/matrix/decomposition.hpp#L599) | Symmetric indefinite LDLᴴ with rook pivoting: P·A·Pᵀ = L·D·Lᴴ, D block diagonal (1×1 and 2×2) |
| [`ldlt_solve`](inc/damp/matrix/solve.hpp#L336) | Solve AX = B via pivoted LDLᴴ (P·A·Pᵀ = L·D·Lᴴ, symmetric indefinite) |
| [`log`](inc/damp/matrix/functions.hpp#L1028) | Principal matrix logarithm via inverse scaling and squaring |
| [`lu_decomposition`](inc/damp/matrix/decomposition.hpp#L654) | LU decomposition with partial pivoting |
| [`lu_solve`](inc/damp/matrix/solve.hpp#L442) | Solve AX = B via LU with partial pivoting |
| [`null_space`](inc/damp/matrix/svd.hpp#L509) | Orthonormal basis for the null space {x : A·x = 0} via SVD |
| [`null_space_from_svd`](inc/damp/matrix/svd.hpp#L481) | Orthonormal basis for the null space of a matrix from a precomputed SVD result of it: as null_space(A), for a caller that reads the same SVD for more (the pseudoinverse) |
| [`one_norm`](inc/damp/matrix/functions.hpp#L68) | One-norm ‖A‖₁: maximum absolute column sum |
| [`pow`](inc/damp/matrix/functions.hpp#L1131) | Integer matrix power via binary exponentiation (+1 more overload) |
| [`pseudo_inverse`](inc/damp/matrix/svd.hpp#L459) | Moore–Penrose pseudoinverse A⁺ via SVD |
| [`pseudo_inverse_from_svd`](inc/damp/matrix/svd.hpp#L414) | Moore–Penrose pseudoinverse A⁺ from a precomputed SVD result of A: as pseudo_inverse(A), for a caller that reads the same SVD for more (the rank, the null space) |
| [`qr_decompose`](inc/damp/matrix/decomposition.hpp#L849) | Thin QR via Householder reflections |
| [`quadratic_form`](inc/damp/matrix/core.hpp#L1510) | Symmetric congruence (quadratic) form  S = M X Mᵀ (+1 more overload) |
| [`quadratic_form_in_place`](inc/damp/matrix/pattern_matrix.hpp#L708) | S ← F S Fᵀ in place, for a symmetric S: every multiply the pattern can skip, skipped |
| [`rank`](inc/damp/matrix/functions.hpp#L235) | Numerical rank: the number of singular values above rel_tol·σₘₐₓ |
| [`rank_from_svd`](inc/damp/matrix/svd.hpp#L387) | Numerical rank from a precomputed SVD result |
| [`sin`](inc/damp/matrix/functions.hpp#L1334) | Matrix sine via scaling and double-angle reconstruction |
| [`sincos`](inc/damp/matrix/functions.hpp#L1318) | Compute sin(A) and cos(A) together via scaling and double-angle reconstruction |
| [`sinh`](inc/damp/matrix/functions.hpp#L1369) | Matrix hyperbolic sine sinh(A) = (exp(A) − exp(−A))/2 |
| [`solve`](inc/damp/matrix/solve.hpp#L470) | Solve AX = B — Cholesky when Hermitian, else LU (+2 more overloads) |
| [`sqrt`](inc/damp/matrix/functions.hpp#L982) | Principal matrix square root by the real Schur method |
| [`svd`](inc/damp/matrix/svd.hpp#L357) | Full singular value decomposition A = U·Σ·Vᴴ (one-sided Jacobi) |
| [`times_transpose`](inc/damp/matrix/pattern_matrix.hpp#L684) | A dense matrix times Hᵀ for a sparse H: A Hᵀ |
| [`transform`](inc/damp/matrix/core.hpp#L1640) | Apply f to every entry, B(i, j) = f(A(i, j)): the matrix counterpart of std::transform |
| [`two_norm`](inc/damp/matrix/functions.hpp#L105) | Spectral norm ‖A‖₂ = σₘₐₓ(A) |
| [`vcat`](inc/damp/matrix/concat.hpp#L180) | Vertical concatenation (same column count) |

## LTI systems (SS / TF / ZPK / discretize)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`DelaySplit`](inc/damp/systems/detail/delay_split.hpp#L24) | A delay written as d·Ts + τ |
| [`DiscretizationMethod`](inc/damp/systems/discretization.hpp#L33) | Discretization methods for continuous-time state-space systems |
| [`DiscretizationResult`](inc/damp/systems/discretization.hpp#L56) | A discretized or resampled model with its success / status, read like an optional |
| [`InputDelay`](inc/damp/systems/discretization.hpp#L582) | Models a delay of θ seconds between a command and the plant receiving it, in up to N delay states (0 ≤ θ ≤ N·Ts) (+1 more overload) |
| [`OperatingPoint`](inc/damp/systems/operating_point.hpp#L83) | Gives the state x, input u and output y a model is linearized or trimmed about, or that a design's deviation model is about (+14 more overloads) |
| [`OutputDelay`](inc/damp/systems/discretization.hpp#L620) | Models a measurement delay of θ seconds in up to N delay states (0 ≤ θ ≤ N·Ts), so the reading at sample k is y(t_k − θ) (+1 more overload) |
| [`PolyRootsResult`](inc/damp/systems/zpk.hpp#L92) | Roots of a real polynomial given highest power first |
| [`SsFeed`](inc/damp/systems/state_space.hpp#L741) | One term of a linear output mix: k · y_iy |
| [`StaircaseFormResult`](inc/damp/systems/realization.hpp#L659) | A model in staircase coordinates, the orthogonal transform that took it there, and its rank |
| [`StateScaling`](inc/damp/systems/realization.hpp#L43) | A model in balanced state coordinates, and the diagonal scaling that took it there |
| [`StateSpace`](inc/damp/systems/state_space.hpp#L158) | State-space representation for linear time-invariant systems (discrete or continuous) (+16 more overloads) |
| [`StateSpaceZPKResult`](inc/damp/systems/zpk.hpp#L646) | SISO state-space → ZPK conversion result with runtime zero count |
| [`StateTransformResult`](inc/damp/systems/realization.hpp#L129) | A model in new state coordinates z = transform·x, and the transform that took it there |
| [`TransferFunction`](inc/damp/systems/transfer_function.hpp#L132) | SISO polynomial transfer function G(s) = num(s)/den(s) |
| [`TransmissionZerosResult`](inc/damp/systems/zeros.hpp#L57) | The finite invariant zeros of a state-space model and their count |
| [`ZPK`](inc/damp/systems/zpk.hpp#L183) | Zero-pole-gain (ZPK) representation of a SISO LTI system |
| [`ZPKResult`](inc/damp/systems/zpk.hpp#L410) | Result of converting a transfer function to zero-pole-gain form |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`balance_states`](inc/damp/systems/realization.hpp#L87) | Balance a model by a diagonal state scaling, so A, B and C have comparable magnitudes |
| [`companion_form`](inc/damp/systems/realization.hpp#L626) | Companion form of a SISO model, MATLAB®'s canon(sys, 'companion'): B = e₁, −α in A's last column |
| [`controllability_staircase`](inc/damp/systems/realization.hpp#L805) | Controllability staircase form: the controllable part split off by an orthogonal transform |
| [`controllable_canonical_form`](inc/damp/systems/realization.hpp#L528) | Controllable canonical form of a SISO model: ones on A's superdiagonal, −α in its last row, B = eₙ |
| [`discretize`](inc/damp/systems/discretization.hpp#L340) | Discretize a continuous-time state-space system (+3 more overloads) |
| [`eval_frf`](inc/damp/systems/state_space.hpp#L286) | Evaluate frequency response of a state-space system |
| [`feedback`](inc/damp/systems/state_space.hpp#L444) | Negative feedback: y = sys1(u − sys2(y)) (+1 more overload) |
| [`feedback_read`](inc/damp/systems/state_space.hpp#L924) | Unity (or weighted) negative feedback around G_loop, read G_out |
| [`fractional_delay`](inc/damp/systems/discretization.hpp#L522) | Fractional-delay all-pass filter of order N (Thiran): z⁻ᴰ for a real D = delay / Ts |
| [`lft`](inc/damp/systems/state_space.hpp#L558) | Lower linear fractional transformation: K closes the loop from P's last outputs to its last inputs |
| [`minreal_zpk`](inc/damp/systems/zpk.hpp#L809) | Cancel matching pole-zero pairs on a ZPK model |
| [`mix`](inc/damp/systems/state_space.hpp#L806) | Fold plant outputs into one input: v = g u + Σ kᵢ yᵢ (+1 more overload) |
| [`mix_outputs`](inc/damp/systems/state_space.hpp#L883) | Linear combination of outputs: y = Σ αⱼ yⱼ |
| [`modal_form`](inc/damp/systems/realization.hpp#L291) | Real modal canonical form: A block diagonal, one block per mode |
| [`nearest_samples`](inc/damp/systems/detail/delay_split.hpp#L66) | A time of seconds as the nearest whole number of periods of sampling_time, a half period rounded up |
| [`observability_staircase`](inc/damp/systems/realization.hpp#L864) | Observability staircase form: the observable part split off by an orthogonal transform |
| [`observable_canonical_form`](inc/damp/systems/realization.hpp#L578) | Observable canonical form of a SISO model: ones on A's subdiagonal, −α in its last column, C = eₙᵀ |
| [`parallel`](inc/damp/systems/state_space.hpp#L377) | Parallel connection (shared input, summed outputs) |
| [`poly_roots`](inc/damp/systems/zpk.hpp#L113) | Compute roots of a real polynomial given highest power first |
| [`resample`](inc/damp/systems/discretization.hpp#L411) | Resample a ZOH-discrete model to a new sample time |
| [`select`](inc/damp/systems/state_space.hpp#L765) | SISO channel slice y_iy / u_iu |
| [`series`](inc/damp/systems/state_space.hpp#L321) | Series connection: sys2 follows sys1 (u → sys1 → sys2 → y) |
| [`similarity_transform`](inc/damp/systems/realization.hpp#L380) | Change the state basis to z = T·x: (T·A·T⁻¹, T·B, C·T⁻¹, D), and T·G for the noise input |
| [`split_delay`](inc/damp/systems/detail/delay_split.hpp#L36) | A delay of seconds as whole periods and a remainder, the remainder snapped to 0 or Ts within 16·eps·max(θ, Ts) |
| [`ss2tf`](inc/damp/systems/zpk.hpp#L788) | MATLAB®-style alias for SISO to_transfer_function |
| [`ss_gain`](inc/damp/systems/state_space.hpp#L752) | Static gain y = k u (no states) |
| [`subtract`](inc/damp/systems/state_space.hpp#L639) | Differencing connection: outputs y = y₁ − y₂ |
| [`to_transfer_function`](inc/damp/systems/zpk.hpp#L758) | SISO state-space → transfer function, size NX+1 / NX+1 |
| [`to_zpk`](inc/damp/systems/zpk.hpp#L446) | Convert a SISO transfer function to zero-pole-gain form (+1 more overload) |
| [`transmission_zeros`](inc/damp/systems/zeros.hpp#L400) | The finite invariant zeros of a state-space model with any number of inputs and outputs |
| [`upsample`](inc/damp/systems/discretization.hpp#L471) | Upsample a discrete model by an integer factor: sys(z) → sys(zᴸ) at Ts / L |

> **Design-time — not for the PWM interrupt**

## Design-time synthesis (not PWM-rate)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`ActiveSetResult`](inc/damp/design/qp.hpp#L148) | Result of an active-set QP solve that hands back its active set, not a multiplier per row |
| [`ActiveSetSolver`](inc/damp/design/qp.hpp#L1291) | Default QP solver policy: the Goldfarb–Idnani active-set solve_qp() |
| [`ActuatorLimits`](inc/damp/design/actuator_limits.hpp#L58) | Bounds the command u, per input |
| [`ActuatorRateLimits`](inc/damp/design/actuator_limits.hpp#L103) | Bounds how fast the command moves, per input, in the input's units per second |
| [`AdmmSettings`](inc/damp/design/qp.hpp#L1455) | Tuning parameters for the ADMM QP solver |
| [`AdmmSolver`](inc/damp/design/qp.hpp#L1536) | ADMM (OSQP-style) QP solver policy — warm-started, fixed-cost iterations |
| [`ADRCResult`](inc/damp/controllers/adrc.hpp#L100) | Active Disturbance Rejection Control design result |
| [`AllPoleTF`](inc/damp/design/detail/pid_rules.hpp#L816) | A SISO plant as the all-pole transfer function b₀/den(s), or why it is not one |
| [`AMIGO`](inc/damp/design/pid_design.hpp#L170) | Åström and Hägglund's AMIGO PI: the robust PI (M_s ≈ 1.4) on an FOPDT, or on a relay test's ultimate point and static gain |
| [`AntiWindup`](inc/damp/design/anti_windup.hpp#L55) | Sets how fast a PID's or PR's internal states unwind after the command is clamped, and limits those states |
| [`BalancedRealizationResult`](inc/damp/design/model_reduction.hpp#L79) | Balanced realization result (Moore square-root method) |
| [`BalancedReductionResult`](inc/damp/design/model_reduction.hpp#L105) | Reduced-order model from balanced truncation or residualization |
| [`CommandProjectionResult`](inc/damp/controllers/action_governor.hpp#L90) | Result of an affine command projection |
| [`CustomDisturbance`](inc/damp/design/disturbance.hpp#L294) | Models an unmeasured input or offset the way you give it, a random-walk state entering the state through B_d and the readings through C_d (+10 more overloads) |
| [`DareMethod`](inc/damp/design/riccati.hpp#L1206) | DARE solver selection for dare() |
| [`DerivativeFilter`](inc/damp/design/pid_design.hpp#L237) | Filters a PID's derivative term with a first-order lag, K_d s/(1 + T_f s) |
| [`DesignStatus`](inc/damp/design/status.hpp#L34) | Why a design failed, one value per cause class (not per code branch) |
| [`DisturbanceLimits`](inc/damp/design/actuator_limits.hpp#L134) | Bounds the disturbance estimate d̂, per disturbance state, in d's units |
| [`DisturbanceModel`](inc/damp/design/disturbance.hpp#L532) | A disturbance model with states: InputDisturbance, OutputDisturbance, PlantDisturbance or CustomDisturbance (every one but Absent) |
| [`DisturbanceModelFor`](inc/damp/design/disturbance.hpp#L548) | A disturbance model on a plant of NX states and NY outputs in T: a CustomDisturbance of those sizes and scalar, or one that takes the plant's own |
| [`ESCResult`](inc/damp/controllers/esc.hpp#L174) | Extremum-seeking design result: the gains, the direction and demodulation phase, the initial operating point, the limits and T_s the runtime starts from |
| [`FixedInputs`](inc/damp/design/trim.hpp#L82) | Holds the listed inputs at the point's values during a trim, as in `FixedInputs{0}` (+3 more overloads) |
| [`FixedStates`](inc/damp/design/trim.hpp#L50) | Holds the listed states at the point's values during a trim, as in `FixedStates{0, 2}` (+3 more overloads) |
| [`FOPDT`](inc/damp/design/pid_design.hpp#L79) | A first-order-plus-dead-time model K·e^{−Ls}/(τs + 1): what a step test fits, and what SIMC and AMIGO tune |
| [`InitialEstimate`](inc/damp/design/options.hpp#L114) | Starts a recursive estimator from the estimate given, one entry per state or parameter (+2 more overloads) |
| [`InputDisturbance`](inc/damp/design/disturbance.hpp#L116) | Models an unmeasured load or actuator bias on each input, a random-walk state that adds to u (B_d = B, C_d = D) (+5 more overloads) |
| [`InteriorPointSolver`](inc/damp/design/qp.hpp#L2114) | Interior-point QP solver policy for damp::MPC |
| [`InvariantSetResult`](inc/damp/design/invariant_set.hpp#L40) | Maximal positively invariant polytope G e ≤ h of x⁺ = A x |
| [`JacobianStep`](inc/damp/design/linearization.hpp#L66) | Sets the relative step of the central-difference Jacobians of a linearization or a trim, hᵢ = ε·max(\|pᵢ\|, 1) |
| [`Law`](inc/damp/design/model_inverse.hpp#L1684) | Law<kRes, T> of a `constexpr` model inverse: the runtime on the nonzeros of the design's maps, as constants of the type (+1 more overload) |
| [`LeadLagResult`](inc/damp/controllers/lead_lag.hpp#L165) | A lead-lag design deployed at a sample period: its sections in series, the limits the law starts with, and T_s |
| [`LinearizationResult`](inc/damp/design/linearization.hpp#L384) | Result of nonlinear operating-point linearization |
| [`LinearizedModel`](inc/damp/design/plant_model.hpp#L51) | A model linearized about a point: its StateSpace from to_state_space(), the point as operating_point (an OperatingPoint{.x, .u, .y}), whether the model rests there as at_rest(), and success and status, as design::linearize's LinearizationResult has them |
| [`LoopShape`](inc/damp/design/pid_design.hpp#L192) | A crossover ωc and a phase margin: the loop C·P crosses the unit circle at ωc with that margin |
| [`LoopSpec`](inc/damp/design/detail/pid_rules.hpp#L184) | What a LoopShape asks of the loop, with the options it reads: the derivative filter and the setpoint weights |
| [`LQRCost`](inc/damp/design/lqr_cost.hpp#L46) | Weighs what an LQ design penalizes and by how much, ∫ xᵀQx + uᵀRu + 2xᵀNu (+14 more overloads) |
| [`LQRResult`](inc/damp/design/riccati.hpp#L1519) | The bare LQR gain [K, S, e]: what matlab::lqr, dlqr and lqry return |
| [`MeasuredDisturbance`](inc/damp/design/disturbance.hpp#L388) | Feeds forward an input you measure but don't command, such as a load torque, a feed rate or the ambient temperature, read each tick (+2 more overloads) |
| [`MinimalRealizationResult`](inc/damp/design/minreal.hpp#L89) | Minimal realization result |
| [`ModelReductionMethod`](inc/damp/design/model_reduction.hpp#L63) | How balanced_reduction and eliminate_states eliminate states |
| [`MPCResult`](inc/damp/controllers/mpc_types.hpp#L638) | An MPC design: the condensed QP, the estimator when there is one, the steady-state target the runtime poses the QP about, and the limits the law starts with; consumed by damp::MPC |
| [`OptionOf`](inc/damp/design/options.hpp#L130) | An option of the kind `Kind`: a type that names it, `using option_kind = Kind;` |
| [`OutputDisturbance`](inc/damp/design/disturbance.hpp#L170) | Models an unmeasured offset on each reading, a random-walk state that adds to y (B_d = 0, C_d = I) (+5 more overloads) |
| [`OutputInverse`](inc/damp/design/model_inverse.hpp#L1458) | The stable inverse at run time: the reference point (x , u ) from the output reference over the preview, seven matrix–vector products and the zero dynamics' state (+1 more overload) |
| [`OutputInverseResult`](inc/damp/design/model_inverse.hpp#L361) | The stable inverse of a discrete model over a preview of NP output samples |
| [`Parallel`](inc/damp/design/pid_design.hpp#L115) | Gains you already have, in the parallel form Kp + Kᵢ/s + K_d s: design::pid's model and rule in one |
| [`PIDResult`](inc/damp/controllers/pid.hpp#L491) | A PID design deployed at a sample period: the continuous gains, the limits the law starts with, and T_s |
| [`PIDTuning`](inc/damp/design/detail/pid_rules.hpp#L38) | A rule's continuous gains, or why it has none (zero gains) |
| [`PlaceResult`](inc/damp/design/pole_placement.hpp#L1078) | Pole-placement design result: the gain K, the achieved closed-loop poles e, and Ts |
| [`PlantDisturbance`](inc/damp/design/disturbance.hpp#L226) | Models an unmeasured force through the plant's own disturbance channel, a random-walk state entering through B_d = G and C_d = H (+5 more overloads) |
| [`PlantModel`](inc/damp/design/plant_model.hpp#L64) | The plant of a design on a linear model: a StateSpace, whose point is given as an OperatingPoint option (zero without one), or a LinearizedModel, which carries its own |
| [`PolePlacement`](inc/damp/design/pid_design.hpp#L213) | The closed-loop poles of a first- or second-order plant in closed form: the pair s² + 2ζω s + ω², and the integrator's at −ωᵢ |
| [`Poles`](inc/damp/design/poles.hpp#L61) | Places the closed loop's poles, in place of an LQ cost or a tuning rule (+1 more overload) |
| [`PRResult`](inc/damp/controllers/pr.hpp#L252) | A proportional-resonant design deployed at a sample period: the gains, the harmonics it resonates at, the limits the law starts with, and T_s |
| [`QPIterations`](inc/damp/design/qp.hpp#L186) | Caps the QP's iterations per tick |
| [`QPResult`](inc/damp/design/qp.hpp#L120) | Result of a dense QP solve |
| [`QPStatus`](inc/damp/design/qp.hpp#L86) | Termination status of a QP solve, or Refused for a tick a runtime could not solve on |
| [`RepetitiveResult`](inc/damp/controllers/repetitive.hpp#L157) | Design result for the repetitive controller |
| [`RestTolerance`](inc/damp/design/linearization.hpp#L113) | Accepts a drift ẋ within the tolerance given as rest, per state, and an output within its tolerance of 0 or of a trim's target, per output (+6 more overloads) |
| [`scalar_of`](inc/damp/design/detail/config.hpp#L64) | The scalar of a weight's value; double left out (+2 more overloads) |
| [`SetpointWeights`](inc/damp/design/pid_design.hpp#L255) | Weighs the setpoint in a 2-DOF PID's proportional and derivative terms, u = Kp(b·r − y) + I + K_d d/dt(c·r − y) |
| [`SIMC`](inc/damp/design/pid_design.hpp#L157) | Skogestad's SIMC rule on an FOPDT: Kp = τ/(K(τc + L)), Tᵢ = min(τ, 4(τc + L)) |
| [`SMCResult`](inc/damp/controllers/smc.hpp#L92) | A sliding-mode design deployed at a sample period: the gains, the limits the law starts with, and T_s |
| [`SmithPredictorResult`](inc/damp/controllers/smith_predictor.hpp#L107) | Smith predictor design result: the primary PID at Ts, the first-order model and the input delay it is sampled with |
| [`SquareWeight`](inc/damp/design/detail/config.hpp#L86) | A weight's value that is an N × N matrix: a square Matrix of that size, or a floating-point scalar for N = 1 |
| [`Standard`](inc/damp/design/pid_design.hpp#L134) | Gains you already have, in the standard (ISA) form Kp(1 + 1/(Tᵢ s) + T_d s): Kᵢ = Kp/Tᵢ, K_d = Kp·T_d |
| [`StateDerivative`](inc/damp/design/trim.hpp#L118) | Gives the ẋ a trim solves for, such as a steady climb or a constant drift, in place of rest (+2 more overloads) |
| [`StateFeedbackLimits`](inc/damp/design/actuator_limits.hpp#L159) | The limits an LQ law takes at run time: u, its move, the integrators ξ, what the outer terms ask of a state and the disturbance estimate d̂, in physical units. A field left out is unbounded (the demand limit off), and one the law does not have is empty |
| [`StateFeedbackResult`](inc/damp/controllers/state_feedback_types.hpp#L529) | A state-feedback design: the gain, and the parts the law's options add |
| [`StateFeedforward`](inc/damp/design/model_inverse.hpp#L1280) | The plant-inversion feedforward at run time: u = B⁺·(x ₖ₊₁ − x ₖ) − B⁺(A − I)·x ₖ, two matrix–vector products (+1 more overload) |
| [`StateFeedforwardResult`](inc/damp/design/model_inverse.hpp#L136) | The plant-inversion feedforward of a discrete model: the maps B⁺ and B⁺(A − I) that give the input u from a state reference |
| [`StateLimits`](inc/damp/design/state_limits.hpp#L47) | Bounds the listed states, soft by default |
| [`StateSpaceResult`](inc/damp/design/model_result.hpp#L59) | A designed state-space model with its success / status |
| [`SteadyStateTarget`](inc/damp/design/steady_state_target.hpp#L795) | The steady-state target at run time: (x_t, u_t) from the reference and the estimated disturbance, two matrix–vector products, and the re-anchoring of a FixedGainObserver on it (+1 more overload) |
| [`SteadyStateTargetResult`](inc/damp/design/steady_state_target.hpp#L118) | The steady-state target's maps: the steady state and input [x_t; u_t], per unit disturbance and per unit reference |
| [`STSMCResult`](inc/damp/controllers/stsmc.hpp#L112) | A super-twisting design deployed at a sample period: the gains, the limits the law starts with, and T_s |
| [`TargetPoint`](inc/damp/design/steady_state_target.hpp#L760) | A state and the input at it: a steady state (SteadyStateTarget), or a point of a reference trajectory (OutputInverse) |
| [`TrackedOutputs`](inc/damp/design/steady_state_target.hpp#L77) | Lists the outputs a law holds at r through its steady-state target, when it has no integrators or disturbance model (+3 more overloads) |
| [`TransferFunctionResult`](inc/damp/design/model_result.hpp#L35) | A designed transfer function with its success / status |
| [`TrimResult`](inc/damp/design/trim.hpp#L136) | A trim's result: the point it found, how many steps it took, and whether it is one |
| [`Ultimate`](inc/damp/design/pid_design.hpp#L98) | A relay test's ultimate point: the gain K_u and period T_u at which the loop oscillates, and the static gain K |
| [`Unset`](inc/damp/design/detail/config.hpp#L31) | A config field left out: that feature is off, or the weight takes its default |
| [`WarmStartActiveSetSolver`](inc/damp/design/qp.hpp#L1334) | Warm-started active-set solver policy — the damp::MPC default |
| [`ZeroPoleGain`](inc/damp/design/detail/lead_lag_rules.hpp#L21) | A section K(s + z)/(s + p), or none (ok false) when the spec is out of its domain |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`adrc`](inc/damp/controllers/adrc.hpp#L282) | Designs a linear ADRC law from its controller and observer bandwidths and the plant's gain, deployed at Ts |
| [`adrc_inverse_gain`](inc/damp/controllers/detail/adrc_gains.hpp#L28) | 1/b₀, the factor the tick scales the control law by, formed where b₀ is set; nullopt for a b₀ the law cannot divide by: zero, not finite, or subnormal (invertible()) |
| [`ADRCController`](inc/damp/controllers/adrc.hpp#L615) | Deduce the runtime from its design, keeping the result's scalar |
| [`alias`](inc/damp/controllers/adrc.hpp#L354) | Active Disturbance Rejection Control (ADRC) |
| [`all_pole_tf`](inc/damp/design/detail/pid_rules.hpp#L831) | The all-pole transfer function b₀/den(s) of a SISO state-space plant |
| [`amigo_from_ultimate`](inc/damp/design/detail/pid_rules.hpp#L164) | The AMIGO PI from a relay test's ultimate point (K_u, T_u) and the static gain K |
| [`amigo_pi`](inc/damp/design/detail/pid_rules.hpp#L131) | The AMIGO PI on the FOPDT model K·e^{−Ls}/(τs + 1) |
| [`balanced_norm`](inc/damp/design/stability.hpp#L37) | ‖D⁻¹·A_cl·D‖_F, D the scaling of mat::detail::balance_exponents: the scale of the roundoff of A_cl's poles, in no unit of the states' |
| [`balanced_realization`](inc/damp/design/model_reduction.hpp#L474) | Balanced realization via the square-root (Moore / Laub) method |
| [`balanced_reduction`](inc/damp/design/model_reduction.hpp#L551) | Balanced reduction to NR states, by truncation or DC-matched residualization |
| [`binomial`](inc/damp/design/detail/repetitive_rules.hpp#L37) | Binomial coefficient C(n, k) (small n; double is exact in range) |
| [`binomial_tap`](inc/damp/design/detail/repetitive_rules.hpp#L46) | Tap i of the unity-DC-gain binomial filter of half-width `M`: C(2M, M + i)/4^M (i = 0 the center) |
| [`boundary_layer_of`](inc/damp/controllers/detail/sliding_mode.hpp#L35) | The boundary layer of thickness phi (finite, ≥ 0) with its 1/φ, or nullopt for a φ > 0 too small to invert (subnormal: invertible()): the layer both sliding-mode laws' gain sets hold |
| [`care`](inc/damp/design/riccati.hpp#L1424) | Solve the Continuous-time Algebraic Riccati Equation (CARE): a math tool, X and no gain |
| [`cbf_relative_degree_1`](inc/damp/controllers/action_governor.hpp#L202) | Build a relative-degree-1 CBF inequality row |
| [`check_siso_options`](inc/damp/design/detail/siso_actuator_limits.hpp#L38) | The compile-time check of a one-input law's options against the ones its design takes, `Options`: of its kinds, one of each, and an ActuatorLimits or an ActuatorRateLimits with one entry at each end |
| [`checked_status`](inc/damp/design/status.hpp#L91) | The status of a design whose checks are its sample time and its parameters: invalid_sample_time when the sample time fails, else invalid_parameter when a parameter does, else ok |
| [`closed_loop_poles`](inc/damp/design/stability.hpp#L599) | Compute closed-loop poles (eigenvalues) with state feedback |
| [`closed_loop_stable`](inc/damp/design/detail/pid_rules.hpp#L427) | Closed-loop certificate: den_P·den_C + num_P·num_C is Hurwitz for C_fb = Kp + Kᵢ/s + Kd s/(1 + Tf s) |
| [`controllability_gramian`](inc/damp/design/stability.hpp#L410) | Continuous/discrete controllability Gramian W_c |
| [`controllability_matrix`](inc/damp/design/stability.hpp#L82) | Compute the controllability matrix [B, AB, A²B, ..., A^(N-1)B] |
| [`damping_ratio_from_overshoot_percent`](inc/damp/design/pid_design.hpp#L903) | Map percent overshoot target to equivalent damping ratio |
| [`dare`](inc/damp/design/riccati.hpp#L1340) | Solve the Discrete Algebraic Riccati Equation (DARE): a math tool, X and no gain |
| [`discrete_lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L518) | Cholesky factor of the discrete Lyapunov solution: A X Aᵀ − X + B Bᵀ = 0, X = RᵀR |
| [`discretize_lqr_cost`](inc/damp/design/riccati.hpp#L1613) | Discretize a continuous LQR cost integral over one sample (Van Loan) |
| [`dlyap`](inc/damp/design/lyapunov.hpp#L478) | Solve the discrete-time Lyapunov (Stein) equation A X Aᵀ − X + Q = 0 |
| [`eliminate_states`](inc/damp/design/model_reduction.hpp#L623) | Eliminate the listed states, by DC-matched residualization or truncation |
| [`esc`](inc/damp/controllers/esc.hpp#L293) | Designs an extremum-seeking law from its dither, gain and filter corners, deployed at Ts |
| [`esc_gain_set`](inc/damp/controllers/detail/esc_gains.hpp#L108) | The gain set of the gains g (dither_amplitude, dither_omega, gain, hp_omega, lp_omega) with the direction, demodulation phase and initial point of a design, at the period Ts |
| [`esc_lpf_alpha`](inc/damp/controllers/detail/esc_gains.hpp#L25) | First-order discrete low-pass coefficient ω_cT_s/(1 + ω_cT_s) for the corner wc [rad/s] at Ts; 1 (pass-through) for ω_c = 0 |
| [`esc_mppt`](inc/damp/controllers/esc.hpp#L345) | Designs an extremum-seeking law that maximizes a measured power by perturbing the operating point (a converter's duty or reference voltage), deployed at Ts |
| [`esc_structure`](inc/damp/controllers/detail/esc_gains.hpp#L49) | The structure of the `constexpr` extremum-seeking design `r`: the limits it bounds, its low-pass where its corner is not 0, checked |
| [`ExtremumSeekingController`](inc/damp/controllers/esc.hpp#L781) | Deduce the runtime from its design, keeping the result's scalar |
| [`fit_at_crossover`](inc/damp/design/detail/pid_rules.hpp#L347) | fit_to_response at spec.wc with every gain of sign σ = ±1 |
| [`fit_to_response`](inc/damp/design/detail/pid_rules.hpp#L293) | The law of spec with C(jω) = e^{j(−π + PM)}/P(jω), from the plant's response P at ω = spec.wc |
| [`Gain`](inc/damp/controllers/state_feedback_types.hpp#L304) | Gain{.K = K}: the size and the scalar from K (+1 more overload) |
| [`hankel_singular_values`](inc/damp/design/model_reduction.hpp#L504) | Hankel singular values of a stable state-space system |
| [`Harmonics`](inc/damp/controllers/pr.hpp#L205) | Harmonics{1, 5, 7}: N from the orders, as Poles{…} takes its count (+1 more overload) |
| [`hurwitz`](inc/damp/design/detail/pid_rules.hpp#L371) | Routh–Hurwitz: every root of c[0] sⁿ + … + c[n] in the open left half plane |
| [`is_controllable`](inc/damp/design/stability.hpp#L475) | Check if a system is controllable |
| [`is_observable`](inc/damp/design/stability.hpp#L489) | Check if a system is observable |
| [`is_stabilizable`](inc/damp/design/stability.hpp#L512) | Check if (A, B) of sys is a stabilizable pair, in the domain of sys |
| [`is_stable`](inc/damp/design/stability.hpp#L533) | Stability of a state-space model, in the domain of sys |
| [`lag`](inc/damp/controllers/lead_lag.hpp#L330) | Designs a lag section that raises the DC gain below a crossover, deployed at Ts |
| [`lag_section`](inc/damp/design/detail/lead_lag_rules.hpp#L65) | The lag section that raises the DC gain by dc_gain_boost, a factor margin_factor below wc |
| [`lead`](inc/damp/controllers/lead_lag.hpp#L294) | Designs a lead section that adds phase at a crossover, deployed at Ts |
| [`lead_lag`](inc/damp/controllers/lead_lag.hpp#L388) | Designs a lead and a lag in series at one crossover, deployed at Ts |
| [`lead_lag_coefficients`](inc/damp/controllers/detail/lead_lag_stage.hpp#L43) | Tustin coefficients of C(s) = K(s + z)/(s + p) at the period Ts |
| [`lead_lag_direct`](inc/damp/controllers/lead_lag.hpp#L418) | Builds a section from the zero, pole and gain you already have, deployed at Ts |
| [`lead_lag_gain_set`](inc/damp/controllers/detail/lead_lag_stage.hpp#L139) | The gain set of the sections g (each with a K, z and p) at the period Ts, or nullopt when Ts is not finite and positive, a K is not finite, a z or p is not finite and positive, or a coefficient overflows |
| [`lead_lag_section_ok`](inc/damp/controllers/detail/lead_lag_stage.hpp#L54) | Whether a section K(s + z)/(s + p) is in its domain: K finite, z and p finite and positive |
| [`lead_section`](inc/damp/design/detail/lead_lag_rules.hpp#L43) | The lead section with its maximum phase advance phi_max [rad] at wc [rad/s] and unit gain there |
| [`LeadLagController`](inc/damp/controllers/lead_lag.hpp#L686) | Deduce the runtime from its design, keeping the result's scalar and sections |
| [`linearize`](inc/damp/design/linearization.hpp#L660) | Linearizes a Dynamics and Measurement model about an operating point (+1 more overload) |
| [`loop_shape`](inc/damp/design/detail/pid_rules.hpp#L525) | The loop-shaping law on a continuous SISO plant: the crossover and phase margin of spec, certified |
| [`loop_shape_ultimate`](inc/damp/design/detail/pid_rules.hpp#L582) | The loop-shaping law at a relay test's ultimate point: P(jω_u) = −1/K_u at ω_u = 2π/T_u |
| [`lyap`](inc/damp/design/lyapunov.hpp#L452) | Solve the continuous-time Lyapunov equation A X + X Aᵀ + Q = 0 |
| [`lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L500) | Cholesky factor of the continuous Lyapunov solution: A X + X Aᵀ + B Bᵀ = 0, X = RᵀR |
| [`maximal_invariant_set`](inc/damp/design/invariant_set.hpp#L253) | Maximal positively invariant set of x⁺ = A x under G₀ x ≤ h₀ |
| [`minreal`](inc/damp/design/minreal.hpp#L305) | Minimal realization — cancel uncontrollable and unobservable modes |
| [`mpc`](inc/damp/controllers/mpc.hpp#L486) | Designs a constrained linear MPC on a discrete plant, its QP the condensed Δu QP and its weights per prediction step (+1 more overload) |
| [`MPC`](inc/damp/controllers/mpc.hpp#L902) | MPC law{res}: every size of design::mpc's result, its scalar and its filter: on the measured state, or through its filter's FixedGainObserver (on [x; d] with a disturbance model); with a MeasuredDisturbance the QP and the target have NDQ = ND̂ + ND disturbance channels (+1 more overload) |
| [`observability_gramian`](inc/damp/design/stability.hpp#L438) | Continuous/discrete observability Gramian W_o |
| [`observability_matrix`](inc/damp/design/stability.hpp#L112) | Compute the observability matrix [C; CA; CA²; ...; CA^(N-1)] |
| [`on_boundary_band`](inc/damp/design/stability.hpp#L47) | The distance inside the stability boundary (1 − \|λ\|, or −Re λ) within which a pole of a loop of NX states whose balanced norm is bal_norm is on the boundary to within the roundoff of computing it: n·ε·max(1, ‖D⁻¹·A_cl·D‖_F) discrete, n·ε·‖D⁻¹·A_cl·D‖_F continuous |
| [`one_minus_z`](inc/damp/design/detail/pid_rules.hpp#L705) | 1 − z for z = e^{s·Ts}, without the cancellation of 1 − e^{σ} near z = 1: (1 − e^{σ}) + 2e^{σ}sin²(ω/2) − j·e^{σ}sin ω, σ + jω = s·Ts |
| [`output_inverse`](inc/damp/design/model_inverse.hpp#L1069) | Designs the stable inverse of a discrete model, the state and input that follow a reference y on the controlled outputs over a preview of NP samples (+1 more overload) |
| [`phase_margin_from_damping_ratio`](inc/damp/design/pid_design.hpp#L933) | Approximate phase margin from damping ratio |
| [`pid`](inc/damp/design/pid_design.hpp#L678) | Tunes a PID by SIMC or AMIGO on a first-order-plus-dead-time model, deployed at Ts (+5 more overloads) |
| [`pid_invalid`](inc/damp/design/detail/pid_rules.hpp#L52) | Refused because a model or rule number is outside its domain (K = 0, L < 0, τ ≤ 0, …) |
| [`PIDController`](inc/damp/controllers/pid.hpp#L1248) | Deduce the runtime from its design, keeping its scalar: PIDController pid{res} is a PID; through an alias the mode comes from the alias: PIController pi{res}; |
| [`pole_pair_pi`](inc/damp/design/detail/pid_rules.hpp#L618) | The PI that places the closed-loop pair s² + 2ζω s + ω² of a first-order plant b₀/(a₁ s + a₀) |
| [`pole_placement_pid`](inc/damp/design/detail/pid_rules.hpp#L661) | The PD or PID that places the closed-loop poles of a second-order plant b₀/(a₂ s² + a₁ s + a₀) |
| [`pr`](inc/damp/controllers/pr.hpp#L430) | Designs a proportional-resonant law from its gains and resonance, deployed at Ts |
| [`pr_bank_coefficients`](inc/damp/controllers/detail/pr_resonator.hpp#L228) | The coefficients of every resonator of a PR bank: the h-th harmonic's resonant term, Kᵢ/h at h·ω₀, for each order h of orders, at the period Ts |
| [`pr_coefficients`](inc/damp/controllers/detail/pr_resonator.hpp#L86) | The coefficients of the resonant term R(s) of gain Ki at w0 with bandwidth wc, sampled at Ts, each a ratio of positive terms |
| [`pr_gain_set`](inc/damp/controllers/detail/pr_resonator.hpp#L297) | The gain set of Kp, Kᵢ, ω₀, ω_c and the tracking time at the period Ts for the harmonics orders, or nullopt as pr_bank_coefficients refuses them, or for a tracking time other than 0 where Tracking leaves it out |
| [`pr_prewarped_w0`](inc/damp/controllers/detail/pr_resonator.hpp#L31) | Pre-warped resonant frequency (2/Ts)·tan(ω₀Ts/2) that PRController discretizes at |
| [`pr_resonance_ok`](inc/damp/controllers/detail/pr_resonator.hpp#L102) | Whether a resonance at w [rad/s] can be placed at `Ts`: finite, positive and below Nyquist π/Ts (the bilinear map folds one at or above it onto another frequency) |
| [`pr_tan_half_angle`](inc/damp/controllers/detail/pr_resonator.hpp#L47) | β = tan(ω₀Ts/2): the pre-warped resonant frequency of pr_prewarped_w0 over the Tustin factor 2/Ts |
| [`PRController`](inc/damp/controllers/pr.hpp#L862) | Deduce the runtime from its design, keeping the result's scalar and resonators |
| [`project_affine`](inc/damp/controllers/action_governor.hpp#L132) | Project u_des onto the polyhedron A u ≤ b (Euclidean) |
| [`project_box`](inc/damp/controllers/action_governor.hpp#L75) | Euclidean projection of u onto a Bounds box |
| [`raise_loop_for_tracking`](inc/damp/design/detail/pid_rules.hpp#L456) | Raise the loop crossover so T −3 dB matches the 1-DOF target |
| [`rank`](inc/damp/design/stability.hpp#L453) | Numerical rank of a matrix (forwards to mat::rank) (+1 more overload) |
| [`repetitive`](inc/damp/controllers/repetitive.hpp#L270) | Designs a plug-in repetitive controller with a scalar robustness filter Q = q, deployed at Ts |
| [`repetitive_binomial`](inc/damp/controllers/repetitive.hpp#L316) | Designs a plug-in repetitive controller with a binomial zero-phase FIR robustness filter, deployed at Ts |
| [`repetitive_period`](inc/damp/design/detail/repetitive_rules.hpp#L24) | N = round(2π/(ω₀·Ts)), the samples per period of a fundamental w0 [rad/s] at Ts [s], or 0 (an invalid period) when either is not finite and positive or the ratio overflows |
| [`sampled_placement`](inc/damp/design/detail/pid_rules.hpp#L742) | The PI (two poles) or PID (three) that places s-plane poles on a first-order plant sampled at Ts |
| [`simc_gains`](inc/damp/design/detail/pid_rules.hpp#L86) | SIMC gains on the FOPDT model K·e^{−Ls}/(τs + 1) |
| [`siso_actuator_limits_of`](inc/damp/design/detail/siso_actuator_limits.hpp#L70) | The ActuatorLimits among opts on the law's one command, in its scalar T (none: unbounded) |
| [`siso_actuator_rate_limits_of`](inc/damp/design/detail/siso_actuator_limits.hpp#L76) | The ActuatorRateLimits among opts on the law's one command's move per period, in its scalar T (none: unbounded) |
| [`siso_box_of`](inc/damp/design/detail/siso_actuator_limits.hpp#L57) | The box of the option of the kind Kind among opts on the law's one command, in its scalar T (none, or one on more inputs, which check_siso_options refuses: unbounded, with no second message) |
| [`smc`](inc/damp/controllers/smc.hpp#L180) | Designs a first-order sliding-mode law from the gains you pick, deployed at Ts |
| [`smc_gain_set`](inc/damp/controllers/detail/sliding_mode.hpp#L76) | The gain set of λ, k, b₀, φ at the period Ts, or nullopt when a gain is outside its domain (λ, k finite and positive, b₀ finite and non-zero, < 0 for a reverse-acting plant, φ finite and ≥ 0), φ ≠ 0 where Layer leaves the boundary layer out, Ts is not finite and positive, a coefficient (k/b₀, 1/T_s) overflows, or a φ > 0 is too small to invert |
| [`SMCController`](inc/damp/controllers/smc.hpp#L477) | Deduce the runtime from its design, keeping the result's scalar |
| [`smith_model`](inc/damp/controllers/detail/smith_model.hpp#L128) | The model of a plant of gain K and time constant tau sampled at Ts, its input |
| [`smith_predictor`](inc/damp/controllers/smith_predictor.hpp#L288) | Designs a Smith predictor for a first-order plant whose input arrives late, its primary a PID on the delay-free model from a rule or from gains you have (+1 more overload) |
| [`SmithPredictor`](inc/damp/controllers/smith_predictor.hpp#L648) | Deduce the runtime from its design: its delay states and scalar, a PIController primary (+1 more overload) |
| [`solve_miqp`](inc/damp/design/qp.hpp#L2167) | Mixed-integer QP by branch and bound over the active-set relaxation |
| [`solve_qp`](inc/damp/design/qp.hpp#L1199) | Solve a strictly convex inequality-constrained QP (dual active-set) (+1 more overload) |
| [`solve_qp_admm`](inc/damp/design/qp.hpp#L1835) | One-shot ADMM QP solve (cold start) |
| [`solve_qp_interior_point`](inc/damp/design/qp.hpp#L1879) | Interior-point QP solver (primal-dual path following) |
| [`square_matrix`](inc/damp/design/detail/config.hpp#L90) | A weight's value as an N × N Matrix in T (its size checked by the caller), or fallback when it was left out |
| [`stability_margin`](inc/damp/design/stability.hpp#L561) | Distance from the poles of sys to its domain's stability boundary |
| [`state_feedback`](inc/damp/controllers/state_feedback.hpp#L486) | Designs the state-feedback law in the plant's own time domain, its gain from a cost (the DARE gain on a discrete plant, the CARE gain on a continuous one, for analysis), placed at poles, or given (+1 more overload) |
| [`state_feedforward`](inc/damp/design/model_inverse.hpp#L300) | Designs the plant-inversion feedforward of a discrete model, the input that moves x⁺ = A·x + B·u along a state reference (+1 more overload) |
| [`StateFeedback`](inc/damp/controllers/state_feedback_runtime.hpp#L243) | StateFeedback law{res}: the sizes, scalar, filter and target of design::state_feedback's result (+5 more overloads) |
| [`stsmc`](inc/damp/controllers/stsmc.hpp#L211) | Designs a super-twisting law from a bound on the matched disturbance's rate, deployed at Ts (+1 more overload) |
| [`stsmc_gain_set`](inc/damp/controllers/detail/sliding_mode.hpp#L155) | The gain set of k₁, k₂, λ, k_lin, φ at the period Ts, or nullopt when a gain is outside its domain (k₁, k₂ finite and positive; λ, k_lin, φ finite and ≥ 0), a k_lin or a φ ≠ 0 where Linear or Smoothed leaves it out, Ts is not finite and positive, 1/T_s overflows, or a φ > 0 is too small to invert (boundary_layer_of) |
| [`STSMCController`](inc/damp/controllers/stsmc.hpp#L590) | Deduce the runtime from its design, keeping the result's scalar |
| [`suggest_mpc_horizon`](inc/damp/controllers/mpc.hpp#L585) | Suggest MPC horizons from an explicit settling-time target (+1 more overload) |
| [`TerminalCost`](inc/damp/controllers/mpc_types.hpp#L243) | TerminalCost{.Qy = q}: the weight's type is its value's |
| [`tracking_bandwidth`](inc/damp/design/detail/pid_rules.hpp#L240) | The −3 dB bandwidth of T_yr, by bisection on a log grid about w_hint, or nullopt if it has none there |
| [`tracking_mag`](inc/damp/design/detail/pid_rules.hpp#L219) | \|T_yr(jω)\|, T_yr = C_ff P/(1 + C_fb P), or nullopt where P is missing or a closed-loop pole sits on jω |
| [`trim`](inc/damp/design/trim.hpp#L696) | Finds an operating point of a nonlinear model, the x and u where ẋ = f(x, u) is 0, holding the given states and inputs and the given outputs at their targets (+1 more overload) |
| [`tuned`](inc/damp/design/detail/pid_rules.hpp#L46) | A rule's gains, accepted |
| [`unbounded_bound`](inc/damp/design/qp.hpp#L105) | Sentinel bound treated as "no constraint" on that row |
| [`valid_loop_spec`](inc/damp/design/detail/pid_rules.hpp#L195) | The spec's scalar domain: 0 < PM < 180°, Tf ≥ 0, b and c finite (ωc is the caller's to check) |
| [`valid_static_gain`](inc/damp/design/detail/pid_rules.hpp#L58) | A static gain K that is finite and nonzero (either sign) |
| [`weight_size`](inc/damp/design/detail/config.hpp#L52) | The size a weight's value gives: its rows for a Matrix, 1 for a scalar, 0 left out |
| [`weights_move_tracking`](inc/damp/design/detail/pid_rules.hpp#L202) | Whether the setpoint weights change the tracking map T_yr, so the crossover is raised for it |

> **Runtime — tick objects and signal processing**

## Runtime controllers

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`ActionGovernor`](inc/damp/controllers/action_governor.hpp#L236) | Runtime action governor — QP projection of u_des onto A u ≤ b |
| [`ADRCGains`](inc/damp/controllers/adrc.hpp#L54) | The tuning of a linear ADRC law: the controller bandwidth ωc, the observer bandwidth ωo and the plant's gain b₀ |
| [`ADRCGainSet`](inc/damp/controllers/detail/adrc_gains.hpp#L41) | An ADRCController's gains, its fixed sample period and its PD gains: the members an ADRCController holds, its ESO's maps members too (HeldEso), or the constants of a `constexpr` design's Law<kRes, T> (ConstantADRCGains) |
| [`ADRCLimits`](inc/damp/controllers/adrc.hpp#L75) | The limits of an ADRC law: on its command and on the command's move |
| [`Cascade`](inc/damp/controllers/composition.hpp#L88) | Series cascade of two SISO controllers: outer → inner reference |
| [`CBFConstraint`](inc/damp/controllers/action_governor.hpp#L186) | One affine row from a relative-degree-1 CBF condition |
| [`ConstantADRCGains`](inc/damp/controllers/detail/adrc_gains.hpp#L68) | A `constexpr` design::adrc's gains as constants of the type: what an ADRCController reads in place of its gain members, in the runtime's scalar, beside its ESO's maps on the same design (ConstantEso) |
| [`ConstantESCGains`](inc/damp/controllers/detail/esc_gains.hpp#L154) | A `constexpr` extremum-seeking design's gains as constants of the type: what an ExtremumSeekingController reads in place of its gain members, in the runtime's scalar |
| [`ConstantLeadLagGains`](inc/damp/controllers/detail/lead_lag_stage.hpp#L168) | A `constexpr` lead-lag design's sections as constants of the type: what a LeadLagController reads in place of its gain members, in the runtime's scalar |
| [`ConstantPRGains`](inc/damp/controllers/detail/pr_resonator.hpp#L321) | A `constexpr` PR design's gains as constants of the type: what a PRController reads in place of its gain members, in the runtime's scalar |
| [`ConstantRepetitiveGains`](inc/damp/controllers/detail/repetitive_gains.hpp#L41) | A `constexpr` repetitive design's tuning as constants of the type: what a RepetitiveController reads in place of its configuration member, in the runtime's scalar |
| [`ConstantSMCGains`](inc/damp/controllers/detail/sliding_mode.hpp#L102) | A `constexpr` SMC design's gains as constants of the type: what an SMCController reads in place of its gain members, in the runtime's scalar |
| [`ConstantSTSMCGains`](inc/damp/controllers/detail/sliding_mode.hpp#L181) | A `constexpr` super-twisting design's gains as constants of the type: what an STSMCController reads in place of its gain members, in the runtime's scalar, k_lin and φ held as the design gives them (none at 0) |
| [`DareCost`](inc/damp/controllers/mpc_types.hpp#L203) | Ends the MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default) |
| [`ESCGains`](inc/damp/controllers/esc.hpp#L150) | The gains of an extremum-seeking law: its dither, its adaptation gain and its filter corners, what the result holds and the runtime retunes (ExtremumSeekingController::gains, ExtremumSeekingController::set_gains) |
| [`ESCGainSet`](inc/damp/controllers/detail/esc_gains.hpp#L66) | An ExtremumSeekingController's gains, its fixed sample period and what it ticks on at it: the members an ExtremumSeekingController holds, or the constants of a `constexpr` design's Law<kRes, T> (ConstantESCGains) |
| [`ESCLimits`](inc/damp/controllers/esc.hpp#L101) | The limits of an extremum-seeking law: on the input it applies, û + dither, and on its operating point û |
| [`ESCSpec`](inc/damp/controllers/esc.hpp#L77) | Sets an extremum-seeking law's dither, gain and filter corners; Ts is passed beside it |
| [`ESCStructure`](inc/damp/controllers/detail/esc_gains.hpp#L41) | What an extremum-seeking law holds: the limits it clamps into and the gradient's low-pass |
| [`ExtremumSeekingController`](inc/damp/controllers/esc.hpp#L407) | Extremum-seeking controller runtime (model-free online optimizer) |
| [`ExtremumType`](inc/damp/controllers/esc.hpp#L55) | Whether ESC climbs to a maximum or descends to a minimum of the objective |
| [`FilterSpec`](inc/damp/controllers/state_feedback_types.hpp#L328) | The spec of a law's filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, an ObserverGain for one given |
| [`Gain`](inc/damp/controllers/state_feedback_types.hpp#L293) | Gives the law's gain K directly, in place of an LQ cost or poles |
| [`GainSpec`](inc/damp/controllers/state_feedback_types.hpp#L324) | The spec of a law's gain: LQRCost for the LQ gain, Poles for a placed one, a Gain for one given. The spec is an argument, never an option |
| [`Handover`](inc/damp/controllers/state_feedback_types.hpp#L472) | Makes the return from track() bumpless, starting the command at the input tracked and fading it to the law's own with the time constant fade_time |
| [`Harmonics`](inc/damp/controllers/pr.hpp#L195) | Adds a resonator at each listed harmonic of ω₀, as in `Harmonics{1, 5, 7}` |
| [`IntegralAction`](inc/damp/controllers/state_feedback_types.hpp#L425) | Adds integrators on r − y, with their own cost and limits (+1 more overload) |
| [`IntegralDesign`](inc/damp/controllers/state_feedback_types.hpp#L479) | The integral action of a design: the integrated outputs, their maps of the state and the input, the per-sample step, and the maps the anti-windup moves the integrators through |
| [`InvariantSet`](inc/damp/controllers/mpc_types.hpp#L281) | Ends the MPC's horizon with the DARE terminal cost and its terminal law's maximal invariant set as hard rows, in room for NT_max of them |
| [`LagSpec`](inc/damp/controllers/lead_lag.hpp#L118) | Sets a lag by the DC gain it adds and how far below the crossover it sits |
| [`Law`](inc/damp/controllers/law.hpp#L130) | The runtime a design result deploys as, named by the result: `Law<kRes, float> law;` (+23 more overloads) |
| [`LeadLagCoefficients`](inc/damp/controllers/detail/lead_lag_stage.hpp#L24) | The coefficients of a first-order section u[n] = b₀e[n] + b₁e[n−1] − a₁u[n−1] |
| [`LeadLagController`](inc/damp/controllers/lead_lag.hpp#L467) | Discrete lead-lag compensator: NS first-order sections in series, each K(s + z)/(s + p) by Tustin at the design's T_s, the gains and limits settable at run time |
| [`LeadLagGains`](inc/damp/controllers/lead_lag.hpp#L79) | One section of a lead-lag law, C(s) = K(s + z)/(s + p): what design::lead_lag_direct takes, a result holds per section and the runtime retunes (LeadLagController::gains, set_gains) |
| [`LeadLagGainSet`](inc/damp/controllers/detail/lead_lag_stage.hpp#L125) | A LeadLagController's sections, its fixed sample period and the coefficients at it: the members a LeadLagController holds, or the constants of a `constexpr` design's Law<kRes, T> (ConstantLeadLagGains) |
| [`LeadLagLimits`](inc/damp/controllers/lead_lag.hpp#L142) | The limits of a lead-lag law: on its output and on the output's move |
| [`LeadLagSection`](inc/damp/controllers/detail/lead_lag_stage.hpp#L112) | One section of a lead-lag law, K(s + z)/(s + p), and its Tustin coefficients at the law's T_s |
| [`LeadLagSpec`](inc/damp/controllers/lead_lag.hpp#L126) | Sets a lead and a lag at the same crossover |
| [`LeadLagStage`](inc/damp/controllers/detail/lead_lag_stage.hpp#L68) | The memory of a first-order section of LeadLagController, run on its coefficients: u[n] = b₀e[n] + b₁e[n−1] − a₁u[n−1] |
| [`LeadSpec`](inc/damp/controllers/lead_lag.hpp#L111) | Sets a lead by the phase it adds and where it adds it |
| [`MPC`](inc/damp/controllers/mpc.hpp#L784) | Constrained linear MPC (design::mpc): on the measured state, or on the outputs through a filter (a Kalman gain, placed or given), offset-free when it estimates a disturbance |
| [`MPCArtifacts`](inc/damp/controllers/mpc_types.hpp#L372) | Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC |
| [`MPCCost`](inc/damp/controllers/mpc_types.hpp#L117) | Weighs an MPC's output error, each move and the input's distance from its target, and prices the soft limits' slack |
| [`MPCHorizonSuggestion`](inc/damp/controllers/mpc.hpp#L561) | Advisory NP/NC horizon values from suggest_mpc_horizon() |
| [`MPCLimits`](inc/damp/controllers/mpc_types.hpp#L310) | The limits an MPC takes at run time (MATLAB®'s online constraints): u, Δu, the outputs its design's OutputLimits lists, the states its StateLimits lists and the disturbance estimate d̂, in physical units. A field left out is unbounded, and one the law does not have is empty |
| [`NoEstimator`](inc/damp/controllers/state_feedback_types.hpp#L46) | The estimator of a law that measures its state: none, an empty type, so a `[[no_unique_address]]` member of it takes no storage |
| [`OperatingPointLimits`](inc/damp/controllers/esc.hpp#L130) | Bounds an extremum-seeking law's operating point û |
| [`OutputLimits`](inc/damp/controllers/mpc_types.hpp#L169) | Bounds the listed outputs over the whole prediction horizon, soft by default |
| [`PIDController`](inc/damp/controllers/pid.hpp#L699) | 2-DOF PID runtime: fixed-rate step(r, y), measured-period step(r, y, dt), gains and limits settable at run time |
| [`PIDGains`](inc/damp/controllers/pid.hpp#L344) | 2-DOF continuous-time PID gains, setpoint weights, derivative filter and tracking time |
| [`PIDLimits`](inc/damp/controllers/pid.hpp#L308) | The limits of a PID law: on its command, on the command's move and on its integral term |
| [`PIDMode`](inc/damp/controllers/pid.hpp#L40) | Compile-time selection of the PID control-law structure |
| [`PRCoefficients`](inc/damp/controllers/detail/pr_resonator.hpp#L54) | The coefficients of a PRResonator: b̄₀, c₂ = 1 − ā₂ and κ = 1 + ā₁ + ā₂ |
| [`PRController`](inc/damp/controllers/pr.hpp#L520) | Proportional-resonant runtime: Kp·e plus NH resonant terms, its gains, frequency and limits settable at run time |
| [`PRGains`](inc/damp/controllers/pr.hpp#L119) | The gains, frequency and tracking time of a proportional-resonant law: what the result holds and the runtime retunes (PRController::gains, PRController::set_gains) |
| [`PRGainSet`](inc/damp/controllers/detail/pr_resonator.hpp#L275) | A PRController's gains, harmonics, fixed sample period and the coefficients at it: the members a PRController holds, or the constants of a `constexpr` design's Law<kRes, T> (ConstantPRGains) |
| [`PRLimits`](inc/damp/controllers/pr.hpp#L225) | The limits of a PR law: on its command, on the command's move and on its resonant terms |
| [`PRResonator`](inc/damp/controllers/detail/pr_resonator.hpp#L154) | Resonant section of PRController, run on its output y and the output's increment d |
| [`PRSpec`](inc/damp/controllers/pr.hpp#L100) | Sets a proportional-resonant law's proportional gain, resonant gain, resonance and bandwidth |
| [`PRTracking`](inc/damp/controllers/detail/pr_resonator.hpp#L257) | A PR law's back-calculation: its tracking time and the share of a clamp's excess it unwinds a tick |
| [`RepetitiveConfig`](inc/damp/controllers/repetitive.hpp#L97) | Repetitive-controller tuning + period (with optional zero-phase FIR Q) |
| [`RepetitiveController`](inc/damp/controllers/repetitive.hpp#L363) | Plug-in repetitive controller runtime (fixed-size internal model) |
| [`RepetitiveGainSet`](inc/damp/controllers/detail/repetitive_gains.hpp#L23) | A RepetitiveController's tuning as a member: the configuration it was built from |
| [`RepetitiveSpec`](inc/damp/controllers/repetitive.hpp#L79) | Sets a repetitive controller's fundamental, learning gain, robustness filter DC gain and phase lead; Ts is passed beside it |
| [`SMCBoundaryLayer`](inc/damp/controllers/detail/sliding_mode.hpp#L25) | A sliding-mode law's boundary layer: its thickness φ and 1/φ, formed where φ is set (SMC's sat(s/φ), STSMC's smoothed sign) |
| [`SMCController`](inc/damp/controllers/smc.hpp#L286) | First-order sliding-mode controller (SMC) for a SISO plant |
| [`SMCGains`](inc/damp/controllers/smc.hpp#L48) | The gains of a first-order sliding-mode law: the surface slope λ, the switching gain k, the plant's input gain b₀ and the boundary layer φ |
| [`SMCGainSet`](inc/damp/controllers/detail/sliding_mode.hpp#L55) | An SMCController's gains, its fixed sample period and the coefficients at it: the members an SMCController holds, or the constants of a `constexpr` design's Law<kRes, T> |
| [`SMCLimits`](inc/damp/controllers/smc.hpp#L70) | The limits of an SMC law: on its command and on the command's move |
| [`SmithModel`](inc/damp/controllers/detail/smith_model.hpp#L111) | The first-order model K/(τs + 1) under ZOH at T_s, with an input delay θ = d·T_s + τ_f (0 ≤ τ_f < T_s): the delay-free model x⁺ = a x + b u, and the delayed one x⁺ = a x + b_fresh u_{k−d} + b_stale u_{k−d−1} |
| [`SmithPredictor`](inc/damp/controllers/smith_predictor.hpp#L386) | Smith predictor runtime: a SISO primary law + a first-order model run delay-free and delayed |
| [`StateFeedback`](inc/damp/controllers/state_feedback_runtime.hpp#L158) | The runtime of every LQ design, u = u − K·(x̂ − x ) on the measured state or a filter's estimate: LQR, LQI, LQG and LQGI name its kinds |
| [`STSMCController`](inc/damp/controllers/stsmc.hpp#L307) | Super-twisting controller (second-order sliding mode) |
| [`STSMCGains`](inc/damp/controllers/stsmc.hpp#L50) | The gains of a super-twisting law: k₁, k₂, the (r, y) form's surface slope λ, the generalized algorithm's linear gain and the smoothed sign's half-width |
| [`STSMCGainSet`](inc/damp/controllers/detail/sliding_mode.hpp#L133) | An STSMCController's gains, its fixed sample period and the coefficients at it: the members an STSMCController holds, or the constants of a `constexpr` design's Law<kRes, T> |
| [`STSMCLimits`](inc/damp/controllers/stsmc.hpp#L92) | The limits of a super-twisting law: on its command and on the command's move |
| [`STSMCSpec`](inc/damp/controllers/stsmc.hpp#L75) | Designs a super-twisting law from the bound L on the matched disturbance's rate, \|ḋ\| ≤ L |
| [`SwitchedController`](inc/damp/controllers/composition.hpp#L310) | Switch between normal, experiment, and backup SISO laws |
| [`SwitchedLimits`](inc/damp/controllers/composition.hpp#L262) | The limits of a SwitchedController: on the command, which every law it holds drives, and on its move |
| [`SwitchMode`](inc/damp/controllers/composition.hpp#L249) | Which path owns the plant command |
| [`TerminalCost`](inc/damp/controllers/mpc_types.hpp#L231) | Ends the MPC's horizon with the plain finite-horizon cost, the last step's output weighed by Qy and nothing past it |

## Observers & estimators

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`AdaptationGate`](inc/damp/estimation/parameter_estimation.hpp#L699) | Gated-adaptation policy: decide whether a parameter update is safe to apply |
| [`AttitudeNoise`](inc/damp/estimation/eskf.hpp#L104) | The sensor noise and the initial uncertainty of an attitude ESKF (design::eskf_imu, design::eskf_marg), each field named with its units |
| [`Chirp`](inc/damp/estimation/excitation/chirp.hpp#L140) | Linear or logarithmic chirp runtime generator (+1 more overload) |
| [`ChirpConfig`](inc/damp/estimation/excitation/chirp.hpp#L40) | Configuration for a sine chirp excitation |
| [`ChirpMode`](inc/damp/estimation/excitation/chirp.hpp#L26) | Chirp sweep law |
| [`ChirpResult`](inc/damp/estimation/excitation/chirp.hpp#L89) | Chirp design payload |
| [`ClassicalDOB`](inc/damp/estimation/dob.hpp#L849) | Classical Pn^-1·Q disturbance observer runtime (bolt-on compensator), from design::classical_dob (+1 more overload) |
| [`ClassicalDobResult`](inc/damp/estimation/dob.hpp#L347) | Design result for the classical Pn^-1·Q disturbance observer |
| [`ClassicalDobSpec`](inc/damp/estimation/dob.hpp#L271) | Sets the Q filter of a classical disturbance observer, as in `ClassicalDobSpec{.q_bandwidth = 200.0}` (+1 more overload) |
| [`ColumnsFrom`](inc/damp/estimation/sqrt_covariance.hpp#L353) | Column i of a lower-trapezoidal E, its rows i…, from Γ: what triangularize<true>() reads first at its step i, loaded there, so E is never copied whole |
| [`ColumnsInPlace`](inc/damp/estimation/sqrt_covariance.hpp#L339) | E as it is: triangularize() on an E whose every column is in place |
| [`ComplementaryResult`](inc/damp/estimation/sensor_fusion.hpp#L87) | A complementary filter's design: its crossover τ, and whether and why it failed |
| [`ComplementarySpec`](inc/damp/estimation/sensor_fusion.hpp#L74) | A complementary filter's crossover: the time constant τ where the rate hands over to the reading |
| [`DOB`](inc/damp/estimation/dob.hpp#L695) | Lightweight SISO disturbance observer runtime, from design::dob (+1 more overload) |
| [`DOBLimits`](inc/damp/estimation/dob.hpp#L93) | The limits a disturbance observer takes at run time: the box it clamps d̂ into |
| [`DOBResult`](inc/damp/estimation/dob.hpp#L108) | A first-order disturbance observer's design: its tuning, the per-sample innovation weight and leak it runs at Ts, its deadband and limits, and whether and why it failed |
| [`DOBSpec`](inc/damp/estimation/dob.hpp#L60) | Tunes a first-order disturbance observer in physical units; design::dob takes it, and DOB::gains and set_gains read and write it |
| [`DOBState`](inc/damp/estimation/dob.hpp#L669) | What a DOB holds between ticks: the estimate, the last innovation, and whether it has run |
| [`ErrorStateJacobian`](inc/damp/estimation/eskf.hpp#L286) | ESKF prediction Jacobians F and G (nominal state updated outside) |
| [`ErrorStateKalmanFilter`](inc/damp/estimation/eskf.hpp#L366) | Runtime error-state KF: tracks δx and P, not the full nominal state (+1 more overload) |
| [`ErrorStateKalmanFilterConfig`](inc/damp/estimation/eskf.hpp#L314) | Configuration of an ErrorStateKalmanFilter: the process-noise density and the initial covariance |
| [`ESKFOrientationFilter`](inc/damp/estimation/sensor_fusion.hpp#L902) | Turnkey 6-state attitude ESKF: owns q, b_g, and the error filter |
| [`ESKFPredictFn`](inc/damp/estimation/eskf.hpp#L298) | Callable that returns ErrorStateJacobian for one predict step |
| [`ESKFResult`](inc/damp/estimation/eskf.hpp#L127) | Design payload for an ESKF: the process-noise density Q_c, R, P₀, success and status |
| [`ESO`](inc/damp/estimation/eso.hpp#L387) | Extended-state observer (ESO) (+1 more overload) |
| [`ESOGains`](inc/damp/estimation/eso.hpp#L58) | The tuning of an extended-state observer: its bandwidth ω_o and the plant's gain b₀ |
| [`ESOResult`](inc/damp/estimation/eso.hpp#L73) | Extended-state observer design: continuous β and the discrete ESO at T_s |
| [`EstimateFence`](inc/damp/estimation/detail/estimate.hpp#L144) | The fence of a filter's measurement update, as a guard: built before the update forms its innovation from x̂, it hands the update one stored value of x̂ (estimate()), which the innovation and the correction both read |
| [`ExtendedKalmanFilter`](inc/damp/estimation/ekf.hpp#L141) | Extended Kalman filter: continuous nonlinear dynamics, sampled measurements (+3 more overloads) |
| [`FactorRowReach`](inc/damp/estimation/sqrt_covariance.hpp#L664) | reading_row_reach() of a C and a factor S, row by row: what a perfect row's test reads, as a function object |
| [`FilteredSignal`](inc/damp/estimation/state_variable_filter.hpp#L132) | One signal after the state-variable filter: its filtered value and first two derivatives |
| [`FirstOrderPlantEstimator`](inc/damp/estimation/parameter_estimation.hpp#L225) | Online estimator for a first-order plant's gain and time constant, from design::first_order_plant_estimator (+1 more overload) |
| [`FirstOrderPlantEstimatorConfig`](inc/damp/estimation/parameter_estimation.hpp#L93) | What design::first_order_plant_estimator takes: the RLS's memory and prior, and the covariance trace its confidence() reads against; Ts is passed beside it |
| [`FirstOrderPlantEstimatorResult`](inc/damp/estimation/parameter_estimation.hpp#L104) | A first-order plant estimator's design: the RLS it runs on the regression y_k = a·y_{k−1} + b·u_{k−1}, its confidence scale, and whether and why it failed |
| [`FixedGainObserver`](inc/damp/estimation/fixed_gain_observer.hpp#L203) | The fixed-gain state observer: the innovation gain M held, the current form, and the optional disturbance anchor (+3 more overloads) |
| [`FrequencyResponseEstimator`](inc/damp/estimation/frequency_response.hpp#L161) | Lock-in FRF estimator over a fixed table of NFreq bins |
| [`FrfFeatureKind`](inc/damp/estimation/frequency_response.hpp#L430) | Peak (resonance) or valley (anti-resonance) on an FRF magnitude curve |
| [`FrfFeatureResult`](inc/damp/estimation/frequency_response.hpp#L500) | Combined peak + valley reduction of an FRF table |
| [`FrfMargins`](inc/damp/estimation/frequency_response.hpp#L525) | Open-loop margins read from a discrete FRF table (on-target) |
| [`FrfPoint`](inc/damp/estimation/frequency_response.hpp#L56) | One measured frequency-response point (on-target FRF table entry) |
| [`GivenRowReach`](inc/damp/estimation/sqrt_covariance.hpp#L673) | Row sizes given as a vector, reach[m]: the UnscentedKalmanFilter's, from its sigma points |
| [`Impulse`](inc/damp/estimation/excitation/impulse.hpp#L112) | Rectangular impulse (finite-width Dirac stand-in) |
| [`ImpulseConfig`](inc/damp/estimation/excitation/impulse.hpp#L33) | Configuration for a one-shot rectangular impulse (Dirac stand-in) |
| [`ImpulseResult`](inc/damp/estimation/excitation/impulse.hpp#L53) | Impulse design payload: the configuration, the samples the pulse lasts at Ts, and whether and why the design failed |
| [`ImuSample`](inc/damp/estimation/ins_mechanization.hpp#L124) | IMU sample in the body frame |
| [`InnovationDeadband`](inc/damp/estimation/dob.hpp#L81) | Makes a disturbance observer ignore an innovation smaller than the threshold |
| [`InsNavigator`](inc/damp/estimation/ins_eskf.hpp#L631) | Runtime strapdown navigator: nominal InsState + 15-state ESKF (+2 more overloads) |
| [`InsNoise`](inc/damp/estimation/ins_eskf.hpp#L194) | The IMU noise, the aiding position's noise and the initial uncertainty of a 15-state INS ESKF (design::ins_eskf), each field named with its units |
| [`InsState`](inc/damp/estimation/ins_mechanization.hpp#L138) | Nominal strapdown navigation state (external to the ESKF error state) |
| [`KalmanFilter`](inc/damp/estimation/kalman.hpp#L1575) | The recursive Kalman filter: the covariance propagates each tick as its triangular factor, and the gain is formed from it (+4 more overloads) |
| [`KalmanNoise`](inc/damp/estimation/kalman.hpp#L251) | Gives the estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise variance R, never a density and never scaled by Ts (+4 more overloads) |
| [`Law`](inc/damp/estimation/eso.hpp#L620) | Law<kRes, T> of a design::eso made at start-up: refused where it is constructed, with a message that names `Law<kRes, T>::Dense`, the runtime it runs as (+4 more overloads) |
| [`LimitCycle`](inc/damp/estimation/relay_autotune.hpp#L146) | Sets the half-periods a relay test discards and averages, and the spread at which it calls the cycle settled |
| [`MadgwickFilter`](inc/damp/estimation/sensor_fusion.hpp#L564) | Madgwick gradient-descent AHRS filter (+1 more overload) |
| [`MadgwickGains`](inc/damp/estimation/sensor_fusion.hpp#L143) | A Madgwick filter's gain β you have: `design::madgwick({.beta = 0.1})` |
| [`MadgwickResult`](inc/damp/estimation/sensor_fusion.hpp#L161) | A Madgwick filter's design: its β, and whether and why it failed |
| [`MadgwickSpec`](inc/damp/estimation/sensor_fusion.hpp#L132) | A Madgwick filter from its gyroscope's error: β = √(3/4)·ω̃_β |
| [`MahonyFilter`](inc/damp/estimation/sensor_fusion.hpp#L652) | Mahony nonlinear complementary filter with PI correction (+1 more overload) |
| [`MahonyGains`](inc/damp/estimation/sensor_fusion.hpp#L219) | A Mahony filter's PI gains on the orientation error: `design::mahony({.Kp = 1.0, .Ki = 0.1})` |
| [`MahonyResult`](inc/damp/estimation/sensor_fusion.hpp#L238) | A Mahony filter's design: its Kp and Ki, and whether and why it failed |
| [`MHE`](inc/damp/estimation/mhe.hpp#L1203) | Runtime moving-horizon estimator (fixed per-tick iteration budget) (+1 more overload) |
| [`MHELimits`](inc/damp/estimation/mhe.hpp#L198) | The limits an MHE takes at run time: the bounds on the states its design's StateLimits lists, in physical units and in the order of StateLimits::states, and with a disturbance model the bounds on the disturbance estimate d̂, in d's units. One left out is unbounded, and a field the estimator does not have is empty |
| [`MHEResult`](inc/damp/estimation/mhe.hpp#L249) | Window QP data produced by mhe(), consumed by damp::MHE |
| [`ModeExtractorConfig`](inc/damp/estimation/frequency_response.hpp#L461) | Configuration for FRF peak / valley extraction |
| [`ModeExtractorResult`](inc/damp/estimation/frequency_response.hpp#L478) | Result of reducing an FRF table to at most MaxModes peaks (resonances) |
| [`MultiSine`](inc/damp/estimation/excitation/multi_sine.hpp#L213) | Sum-of-tones multi-sine runtime generator (+1 more overload) |
| [`MultiSineConfig`](inc/damp/estimation/excitation/multi_sine.hpp#L58) | Configuration for fixed-component multi-sine excitation |
| [`MultiSineResult`](inc/damp/estimation/excitation/multi_sine.hpp#L106) | Multi-sine design payload |
| [`NavFrame`](inc/damp/estimation/ins_mechanization.hpp#L76) | Local-level navigation frame for strapdown mechanization |
| [`ObserverGain`](inc/damp/estimation/observer.hpp#L144) | Gives a filter's innovation gain M directly, in place of a noise or poles (+2 more overloads) |
| [`ObserverPoles`](inc/damp/estimation/observer.hpp#L83) | Places a filter's error poles, in place of a KalmanNoise's Kalman gain (+1 more overload) |
| [`ObserverResult`](inc/damp/estimation/kalman.hpp#L367) | A filter design: its model, the innovation gain M and the predictor gain L = A M, the error poles, and for a Kalman gain the noise and the steady-state covariance |
| [`ParameterDriftMonitor`](inc/damp/estimation/parameter_estimation.hpp#L572) | Residual-based drift detector, from design::parameter_drift_monitor: has the plant moved away from the model? (+1 more overload) |
| [`ParameterDriftMonitorResult`](inc/damp/estimation/parameter_estimation.hpp#L415) | A residual drift monitor's design: its tuning, the per-sample weights of its two averages at Ts, the samples before it may fire, and whether and why it failed |
| [`ParameterDriftMonitorSpec`](inc/damp/estimation/parameter_estimation.hpp#L398) | Tunes a residual drift monitor by the time constants of its two averages and the score at which it flags drift |
| [`ParameterLimits`](inc/damp/estimation/rls.hpp#L90) | Projects a recursive least-squares estimate θ into a box after each update, per parameter |
| [`PRBS`](inc/damp/estimation/excitation/prbs.hpp#L191) | Maximal-length PRBS runtime generator (+1 more overload) |
| [`PRBSConfig`](inc/damp/estimation/excitation/prbs.hpp#L89) | Configuration for maximal-length pseudo-random binary excitation |
| [`PRBSResult`](inc/damp/estimation/excitation/prbs.hpp#L139) | PRBS design payload |
| [`Ramp`](inc/damp/estimation/excitation/ramp.hpp#L117) | Rate-limited ramp runtime generator (+1 more overload) |
| [`RampConfig`](inc/damp/estimation/excitation/ramp.hpp#L33) | Configuration for a slew-rate-limited ramp excitation |
| [`RampResult`](inc/damp/estimation/excitation/ramp.hpp#L71) | Ramp design payload |
| [`ReadingNoiseFactor`](inc/damp/estimation/sqrt_covariance.hpp#L622) | A reading's noise covariance R factored for sqrt_measurement_update(): R = L Lᵀ, the reciprocals of L's pivots, and whether R is a covariance at all |
| [`ReadingNoiseScale`](inc/damp/estimation/sqrt_covariance.hpp#L583) | What whiten_reading() reads of a reading's noise factor L besides L: the reciprocal of each pivot and where the perfect rows end, taken once where L is set and not on every update |
| [`RecursiveArrival`](inc/damp/estimation/mhe.hpp#L175) | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹ |
| [`RelayAutotuneOutput`](inc/damp/estimation/relay_autotune.hpp#L376) | Per-tick output of RelayAutotuner::step |
| [`RelayAutotuner`](inc/damp/estimation/relay_autotune.hpp#L395) | Runtime relay-feedback autotuner (+1 more overload) |
| [`RelayAutotuneStatus`](inc/damp/estimation/relay_autotune.hpp#L360) | Lifecycle state of a RelayAutotuner |
| [`RelayLimits`](inc/damp/estimation/relay_autotune.hpp#L179) | The limits a relay test takes at run time: the box its command is clamped into |
| [`RelayTestResult`](inc/damp/estimation/relay_autotune.hpp#L193) | A relay test's design: the relay, the experiment around it, and whether and why it failed |
| [`RelayTestSpec`](inc/damp/estimation/relay_autotune.hpp#L115) | Sets the relay of a relay-feedback test |
| [`ResonantMode`](inc/damp/estimation/frequency_response.hpp#L441) | One extracted FRF extremum (peak or valley) |
| [`RLS`](inc/damp/estimation/rls.hpp#L407) | Recursive least-squares runtime (NP parameters), from design::rls (+1 more overload) |
| [`RlsGains`](inc/damp/estimation/rls.hpp#L64) | The tuning of a recursive least-squares estimator: its memory τ and its prior covariance p₀ |
| [`RlsLimits`](inc/damp/estimation/rls.hpp#L105) | The limits an RLS takes at run time: the box it projects its estimate into |
| [`RlsResult`](inc/damp/estimation/rls.hpp#L178) | Recursive least-squares design for NP parameters: its tuning, the forgetting factor at its period, the estimate it starts from, its box, and whether and why it failed |
| [`RlsState`](inc/damp/estimation/rls.hpp#L376) | An RLS runtime's state: the estimate, its covariance, and the last update's prediction, residual and gain |
| [`StateVariableFilter`](inc/damp/estimation/state_variable_filter.hpp#L154) | State-variable filter over NS signals: filtered values and derivatives, no differentiation, from design::state_variable_filter |
| [`StateVariableFilterResult`](inc/damp/estimation/state_variable_filter.hpp#L73) | Discretized state-variable filter (shared by every channel) |
| [`Step`](inc/damp/estimation/excitation/step.hpp#L115) | Single step with optional \|dy/dt\| settle detection (+1 more overload) |
| [`StepConfig`](inc/damp/estimation/excitation/step.hpp#L36) | Configuration for a single step with optional settle detection |
| [`SteppedSine`](inc/damp/estimation/excitation/stepped_sine.hpp#L137) | Stepped-sine excitation — one pure tone at a time across a frequency table (+1 more overload) |
| [`SteppedSineConfig`](inc/damp/estimation/excitation/stepped_sine.hpp#L34) | Configuration for single-tone stepped-sine excitation |
| [`SteppedSineResult`](inc/damp/estimation/excitation/stepped_sine.hpp#L80) | Stepped-sine design payload |
| [`StepResult`](inc/damp/estimation/excitation/step.hpp#L74) | Single-step design payload |
| [`StepTrain`](inc/damp/estimation/excitation/step_train.hpp#L116) | Alternating +/- step train runtime generator (+1 more overload) |
| [`StepTrainConfig`](inc/damp/estimation/excitation/step_train.hpp#L32) | Configuration for alternating +/- step excitation |
| [`StepTrainResult`](inc/damp/estimation/excitation/step_train.hpp#L70) | Step-train design payload |
| [`Timeout`](inc/damp/estimation/relay_autotune.hpp#L167) | Sets how long an experiment may run before it fails |
| [`Tone`](inc/damp/estimation/excitation/multi_sine.hpp#L29) | One sinusoidal component in a multi-sine excitation |
| [`UnscentedKalmanFilter`](inc/damp/estimation/ukf.hpp#L185) | Unscented (sigma-point) Kalman Filter: continuous nonlinear dynamics, sampled measurements (+4 more overloads) |
| [`UnscentedParams`](inc/damp/estimation/ukf.hpp#L67) | Tuning parameters for the scaled unscented transform |
| [`UpdateStatus`](inc/damp/estimation/sqrt_covariance.hpp#L54) | What an estimator's last update did, its last_status(): taken, or refused with the estimate (and a filter's covariance) unchanged |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`carlson_update`](inc/damp/estimation/sqrt_covariance.hpp#L818) | Carlson's triangular update for row m of a whitened reading: S ← S T with T Tᵀ = I − f fᵀ/α, f = Sᵀc̃ᵀ the row of CS and α = 1 + fᵀf |
| [`chirp`](inc/damp/estimation/excitation/chirp.hpp#L119) | Build a chirp design payload from a configuration |
| [`cholesky_downdate`](inc/damp/estimation/sqrt_covariance.hpp#L1007) | Rank-one downdate of a factor: S ← the lower-triangular factor of S Sᵀ − v vᵀ, refused when that is not positive definite along every column v moves |
| [`classical_dob`](inc/damp/estimation/dob.hpp#L571) | Designs the classical disturbance observer of a continuous nominal plant sampled at Ts, with a Q filter of NQ first-order sections (+1 more overload) |
| [`complementary`](inc/damp/estimation/sensor_fusion.hpp#L116) | Design a complementary filter from its crossover: `design::complementary({.tau = 0.5})` |
| [`ComplementaryFilter`](inc/damp/estimation/sensor_fusion.hpp#L497) | Deduce the orientation filter from its design, keeping the result's scalar: ComplementaryFilter<T, T> is named (+2 more overloads) |
| [`continuous_filter_usable`](inc/damp/estimation/detail/continuous_noise.hpp#L34) | Whether a filter on a continuous model runs: a Ts finite and positive and a process-noise density that factors. Otherwise it does not compile when constant-evaluated, the error naming invalid_sample_time or bad_weights |
| [`correct_estimate`](inc/damp/estimation/detail/estimate.hpp#L218) | Run a filter's measurement update written as a callable, correct(x̂), on the one stored value of xhat that EstimateFence hands it, and return what it returns |
| [`covariance_factor_or_identity`](inc/damp/estimation/sqrt_covariance.hpp#L185) | The factor a filter starts from: of P when it is a covariance; otherwise refused under constant evaluation, and the identity at run time |
| [`covariance_of_factor`](inc/damp/estimation/sqrt_covariance.hpp#L72) | The covariance P = S Sᵀ of a lower-triangular factor S, exactly symmetric |
| [`discretize_process_noise`](inc/damp/estimation/kalman.hpp#L537) | Discretize continuous process noise over one sample (Van Loan) |
| [`dob`](inc/damp/estimation/dob.hpp#L237) | Designs a first-order disturbance observer updated every Ts, tuned in physical units by a bandwidth and a leak time |
| [`entries_finite`](inc/damp/estimation/detail/estimate.hpp#L287) | Whether every entry of v is finite (damp::isfinite's test on the bits, so it holds under -ffast-math), with one branch for the whole vector |
| [`enu_from_ned`](inc/damp/estimation/ins_mechanization.hpp#L115) | Map a NED vector into ENU (axis permute) |
| [`eskf_imu`](inc/damp/estimation/eskf.hpp#L246) | Design Q_c, R, P₀ for a 6-state IMU attitude ESKF (gyro + accel) |
| [`eskf_marg`](inc/damp/estimation/eskf.hpp#L273) | Design Q_c, R, P₀ for a 6-state MARG attitude ESKF (gyro + accel + mag) |
| [`eso`](inc/damp/estimation/eso.hpp#L246) | An extended-state observer of a first- or second-order chain, every pole at −ω_o, deployed at Ts |
| [`extract_frf_features`](inc/damp/estimation/frequency_response.hpp#L772) | Extract peaks and valleys in one pass over the FRF table |
| [`extract_modes`](inc/damp/estimation/frequency_response.hpp#L747) | Extract resonant peaks (local \|G\| maxima) from an FRF table |
| [`extract_valleys`](inc/damp/estimation/frequency_response.hpp#L761) | Extract anti-resonance valleys (local \|G\| minima) from an FRF table |
| [`factorable_covariance`](inc/damp/estimation/sqrt_covariance.hpp#L213) | Whether P is a covariance a filter can factor: positive semidefinite and finite, as semidefinite_factor() takes it |
| [`fence_in_register`](inc/damp/estimation/detail/estimate.hpp#L50) | An empty asm that takes v in a floating-point register and hands it back: no instruction (fences_in_register() says where) |
| [`fences_in_register`](inc/damp/estimation/detail/estimate.hpp#L28) | Whether EstimateFence fences V in floating-point registers on this target (under Clang): a float or double, or a vector of them, where the scalar has such a register |
| [`first_order_plant_estimator`](inc/damp/estimation/parameter_estimation.hpp#L176) | Designs an online estimator of a first-order plant's gain K and time constant τ from y and u sampled every Ts |
| [`formed`](inc/damp/estimation/detail/estimate.hpp#L239) | v as it stands, formed before anything that follows reads it: a difference of two large numbers (a reference less its value at an operating point), which fast-math would otherwise regroup with the small term next to it |
| [`gravity_nav`](inc/damp/estimation/ins_mechanization.hpp#L92) | Gravity vector in the local-level frame [m/s²] |
| [`half_step_noise_factor`](inc/damp/estimation/detail/continuous_noise.hpp#L51) | Γ with Γ Γᵀ = (Ts/2)·Q_c, lower triangular: the factor of half a step's process noise, which the time update of a filter on a continuous model adds before and after the transition |
| [`heading_from_baseline_nav`](inc/damp/estimation/ins_eskf.hpp#L416) | Heading [rad] from a nav-frame baseline vector (dual-antenna difference) |
| [`impulse`](inc/damp/estimation/excitation/impulse.hpp#L84) | Build an impulse design: the pulse's width in whole samples at Ts |
| [`ins_aid_position`](inc/damp/estimation/ins_eskf.hpp#L383) | Predicted antenna / marker position with body lever-arm |
| [`ins_apply_correction`](inc/damp/estimation/ins_eskf.hpp#L369) | Inject filter correction into x and reset the error state |
| [`ins_error_jacobian`](inc/damp/estimation/ins_eskf.hpp#L277) | Discrete error-state transition for one IMU step, on its sparsity pattern |
| [`ins_eskf`](inc/damp/estimation/ins_eskf.hpp#L227) | Build Q_c / R / P0 for a 15-state INS ESKF from the IMU's noise densities |
| [`ins_heading`](inc/damp/estimation/ins_eskf.hpp#L401) | Horizontal heading [rad] of a body axis expressed in the nav frame |
| [`ins_inject`](inc/damp/estimation/ins_eskf.hpp#L320) | Inject δx into the nominal INS state (right-multiplicative q) |
| [`ins_predict`](inc/damp/estimation/ins_eskf.hpp#L349) | Mechanize nominal state and propagate the error covariance |
| [`ins_update_heading`](inc/damp/estimation/ins_eskf.hpp#L508) | Sparse dual-antenna / yaw heading update (scalar) |
| [`ins_update_orientation`](inc/damp/estimation/ins_eskf.hpp#L547) | Sparse orientation update from a measured body→nav quaternion |
| [`ins_update_pose`](inc/damp/estimation/ins_eskf.hpp#L572) | Generic pose alias: position then orientation (two sparse updates) |
| [`ins_update_pose_heading`](inc/damp/estimation/ins_eskf.hpp#L591) | Pose alias: position + dual-antenna heading (two sparse updates) |
| [`ins_update_position`](inc/damp/estimation/ins_eskf.hpp#L433) | Sparse position update: y = p + Rℓ |
| [`ins_update_velocity`](inc/damp/estimation/ins_eskf.hpp#L466) | Sparse velocity update: y = v at the IMU origin (no lever-arm) |
| [`ins_update_zupt`](inc/damp/estimation/ins_eskf.hpp#L486) | Zero-velocity update (ZUPT): velocity measurement of zero |
| [`joseph_ap_entry`](inc/damp/estimation/joseph.hpp#L42) | Entry (i, l) of A P with A = I − K H: P(i, l) − Σₘ K(i, m) (H P)(m, l) |
| [`joseph_ap_read_columns`](inc/damp/estimation/joseph.hpp#L52) | Row i of A P past its diagonal, in the columns H reads (the I-th of them each): the only ones the result reads there |
| [`joseph_gain`](inc/damp/estimation/joseph.hpp#L66) | K = (S⁻¹ H P)ᵀ from S and H P by Cholesky on its pivots' reciprocals, into `K`: false if S is not positive definite, K then unchanged |
| [`joseph_row_residual`](inc/damp/estimation/joseph.hpp#L82) | d(m) = (K R)(i, m) − row m of H times row i of A P, for each reading M |
| [`joseph_update`](inc/damp/estimation/joseph.hpp#L112) | P ← (I − K H) P (I − K H)ᵀ + K R Kᵀ with K = P Hᵀ S⁻¹ and S = H P Hᵀ + R, for an H whose zeros and ones are known at compile time (+1 more overload) |
| [`kalman`](inc/damp/estimation/kalman.hpp#L1265) | Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE for the process noise Q and the measurement noise R (+1 more overload) |
| [`madgwick`](inc/damp/estimation/sensor_fusion.hpp#L185) | Madgwick's β you have, checked: `design::madgwick({.beta = 0.1})` (+1 more overload) |
| [`mahony`](inc/damp/estimation/sensor_fusion.hpp#L266) | Check a Mahony filter's gains: `design::mahony({.Kp = 1.0, .Ki = 0.1})` |
| [`margins_from_frf`](inc/damp/estimation/frequency_response.hpp#L804) | Gain / phase margins from a fixed on-target FRF table |
| [`mechanize_step`](inc/damp/estimation/ins_mechanization.hpp#L209) | One dead-reckoning step from a raw IMU sample (subtracts the state's biases) |
| [`mechanize_step_from_corrected`](inc/damp/estimation/ins_mechanization.hpp#L174) | One dead-reckoning step from an IMU sample (strapdown mechanization) |
| [`mhe`](inc/damp/estimation/mhe.hpp#L1047) | Designs the moving-horizon estimator on a discrete plant, a window QP over the last NH + 1 states with Q per step (+1 more overload) |
| [`multi_sine`](inc/damp/estimation/excitation/multi_sine.hpp#L138) | Build a multi-sine design payload from a configuration |
| [`ned_from_enu`](inc/damp/estimation/ins_mechanization.hpp#L105) | Map an ENU vector into NED (axis permute) |
| [`nonfinite_carries`](inc/damp/estimation/detail/estimate.hpp#L272) | nonfinite_carry of entries I of v, or-ed: the top bit set where one is NaN or ±Inf |
| [`nonfinite_carry`](inc/damp/estimation/detail/estimate.hpp#L262) | The bits of x that carry into its top bit where x is NaN or ±Inf: its exponent, plus one exponent step (opaque, as isfinite's) |
| [`observer`](inc/damp/estimation/observer.hpp#L422) | Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise, placed at z-plane error poles, or given (+1 more overload) |
| [`parameter_drift_monitor`](inc/damp/estimation/parameter_estimation.hpp#L535) | Designs a drift monitor on a model's residual, its two averages tuned by time constants in seconds at the period Ts |
| [`pattern_row_times_factor_column`](inc/damp/estimation/sqrt_covariance.hpp#L435) | Row R of F times column J of the lower-triangular `S`: a term for each nonzero of the row at or below the diagonal of that column, and nothing else (+1 more overload) |
| [`perfect_row_scale`](inc/damp/estimation/sqrt_covariance.hpp#L696) | The scale of row m of a reading that has no noise of its own: 1/√(eps·‖f‖²), its noise taken at the rounding of its own prior variance ‖f‖² = c̃ P c̃ᵀ |
| [`perfect_rows_end`](inc/damp/estimation/sqrt_covariance.hpp#L590) | One past the last zero on the diagonal of a noise factor `L`: ReadingNoiseScale::perfect_end |
| [`prbs`](inc/damp/estimation/excitation/prbs.hpp#L170) | Build a PRBS design payload from a configuration |
| [`process_noise_factor`](inc/damp/estimation/sqrt_covariance.hpp#L396) | A factor Γ of the process noise on the state, Γ Γᵀ = G Q Gᵀ, for sqrt_time_update() |
| [`ramp`](inc/damp/estimation/excitation/ramp.hpp#L100) | Build a ramp design payload from a configuration |
| [`reading_noise_factor`](inc/damp/estimation/sqrt_covariance.hpp#L638) | The factor of a reading's noise covariance R (positive semidefinite; only its lower triangle is read), or an invalid one when R is indefinite or not finite |
| [`reading_noise_scale`](inc/damp/estimation/sqrt_covariance.hpp#L602) | The scale of a noise factor L (lower triangular, a non-negative diagonal): ReadingNoiseScale |
| [`reading_row_reach`](inc/damp/estimation/sqrt_covariance.hpp#L650) | The size of the terms row m of C S is summed from, ‖\|C_m\|·\|S\|‖: what a perfect row's ‖f‖ is measured against, so that "zero" is the rounding of those terms and not a literal |
| [`reading_row_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L472) | Row M of C S into CS, its entries K |
| [`reading_rows_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L478) | Rows M of C S into CS |
| [`reading_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L559) | CS = C S for a lower-triangular S and a dense C (+1 more overload) |
| [`reading_variance`](inc/damp/estimation/kalman.hpp#L108) | The variance of one reading from its sensor's noise density: σ² = asd²·B, a diagonal entry of KalmanNoise::R |
| [`reflect_rows_below`](inc/damp/estimation/sqrt_covariance.hpp#L242) | Apply row i's reflection of triangularize() to the rows below it: row k ← row k − s·v, with column i's sign turned when flip |
| [`relay_test`](inc/damp/estimation/relay_autotune.hpp#L329) | Sets up a relay-feedback test, checking its relay, its operating point, the limit cycle it measures and the command's box |
| [`rls`](inc/damp/estimation/rls.hpp#L335) | Designs a recursive least-squares estimator of NP parameters, updated every Ts |
| [`runnable_covariance`](inc/damp/estimation/sqrt_covariance.hpp#L226) | Whether a filter runs on P (a P₀, a process or a reading noise): factorable_covariance, refused with bad_weights when it is not and the filter is constant-evaluated |
| [`scale_whitened_row`](inc/damp/estimation/sqrt_covariance.hpp#L736) | Row m scaled to unit noise by scale, ν(m) = v·scale: false if its 1 + ‖f‖² is not finite |
| [`schroeder_multi_sine`](inc/damp/estimation/excitation/multi_sine.hpp#L193) | Build a multi-sine design payload with Schroeder phases applied |
| [`semidefinite_factor`](inc/damp/estimation/sqrt_covariance.hpp#L122) | The lower-triangular factor S of a positive semidefinite P, P = S Sᵀ, with a zero column where a pivot vanishes (+1 more overload) |
| [`specific_force_at_rest`](inc/damp/estimation/ins_mechanization.hpp#L226) | Specific force [m/s²] a stationary IMU measures for the given orientation |
| [`sqrt_add_noise`](inc/damp/estimation/sqrt_covariance.hpp#L552) | S ← the lower-triangular factor of S Sᵀ + Γ Γᵀ, for a lower-triangular S and Γ: the time update with A = I, [S, Γ] triangularized in place with no product |
| [`sqrt_measurement_update`](inc/damp/estimation/sqrt_covariance.hpp#L962) | Measurement update of the factor and the estimate with a reading of innovation ν, output matrix C and noise covariance R = L Lᵀ (+1 more overload) |
| [`sqrt_measurement_update_on_factor`](inc/damp/estimation/sqrt_covariance.hpp#L889) | Measurement update of the factor and the estimate with a reading already on the factor: its innovation ν, CS = C S and the factor L of its noise covariance |
| [`sqrt_time_update`](inc/damp/estimation/sqrt_covariance.hpp#L533) | Time update of the factor: S ← the lower-triangular factor of A S Sᵀ Aᵀ + Γ Γᵀ |
| [`start_factor`](inc/damp/estimation/sqrt_covariance.hpp#L203) | Start a filter's factor from `P0`: S its factor and true when P₀ is a covariance; otherwise S the identity and false at run time, refused under constant evaluation |
| [`state_variable_filter`](inc/damp/estimation/state_variable_filter.hpp#L102) | Design the filter F(s) = ω³/(s + ω)³ sampled at Ts |
| [`step`](inc/damp/estimation/excitation/step.hpp#L97) | Build a single-step design payload |
| [`step_train`](inc/damp/estimation/excitation/step_train.hpp#L99) | Build a step-train design payload from a configuration |
| [`stepped_sine`](inc/damp/estimation/excitation/stepped_sine.hpp#L111) | Build a stepped-sine design payload from a configuration |
| [`subtract_earlier_rows`](inc/damp/estimation/sqrt_covariance.hpp#L719) | Row m of CS and of ν less the rows before it through L: the returned ν(m) − Σ L(m, j) ν(j), and CS(m, ·) − Σ L(m, j) CS(j, ·) in place |
| [`times_factor_column_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L456) | Column J of A S into S, its rows `I`: the column computed whole first, since every row reads it |
| [`times_factor_columns_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L466) | Columns J of A S into S |
| [`times_factor_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L489) | S ← A S in place for a lower-triangular S: column j of the product reads column j of S only, so one column of scratch is all it takes (+1 more overload) |
| [`triangularize`](inc/damp/estimation/sqrt_covariance.hpp#L304) | [W E] Θ = [S 0] for an orthogonal Θ: W becomes the lower-triangular S with S Sᵀ = W Wᵀ + E Eᵀ, by Householder reflections, in place (+1 more overload) |
| [`whiten_reading`](inc/damp/estimation/sqrt_covariance.hpp#L768) | Whiten a reading in place with the factor L of its noise: each row of CS and of ν less the rows before it through L, then scaled to unit noise |
| [`with_schroeder_phases`](inc/damp/estimation/excitation/multi_sine.hpp#L170) | Assign Schroeder low-crest-factor phases to a multi-sine tone table |

## Filters & signal conditioning

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`Biquad`](inc/damp/filters/biquad.hpp#L534) | Second-order IIR (biquad) section runtime (+1 more overload) |
| [`BiquadCascade`](inc/damp/filters/biquad.hpp#L631) | Cascade of second-order sections (SOS) for higher-order IIR filters (+1 more overload) |
| [`Delay`](inc/damp/filters/delay.hpp#L28) | Discrete-time delay buffer |
| [`DsogiPll`](inc/damp/filters/pll.hpp#L669) | Dual-SOGI three-phase positive-sequence PLL (DSOGI-PLL) |
| [`FirDesignResult`](inc/damp/filters/fir.hpp#L67) | Window-method FIR design result |
| [`FirFilter`](inc/damp/filters/fir.hpp#L436) | Direct-form FIR filter runtime (tapped delay line + dot product) (+1 more overload) |
| [`FirstOrderCoeffs`](inc/damp/filters/iir_design.hpp#L31) | DSP coefficients for first-order IIR filter |
| [`FirstOrderSection`](inc/damp/filters/first_order_section.hpp#L44) | First-order IIR section runtime, Direct Form I (+1 more overload) |
| [`FirType`](inc/damp/filters/fir.hpp#L38) | Ideal frequency-selective response for design::fir (and matlab::fir1) |
| [`FirWindow`](inc/damp/filters/fir.hpp#L50) | Window applied to the ideal truncated impulse response |
| [`Goertzel`](inc/damp/filters/spectral.hpp#L51) | Generalized Goertzel single-bin DFT — amplitude/phase at one frequency |
| [`HarmonicAnalyzer`](inc/damp/filters/spectral.hpp#L203) | Harmonic analyzer — a Goertzel bank over a fundamental and K−1 harmonics |
| [`LowPass`](inc/damp/filters/lowpass.hpp#L215) | Nth-order low-pass filter (direct form I) (+1 more overload) |
| [`LowPassResult`](inc/damp/filters/lowpass.hpp#L56) | Direct-form coefficients of an Nth-order low-pass, with success / status |
| [`MedianFilter`](inc/damp/filters/median.hpp#L34) | Sliding-window median filter — nonlinear spike/outlier rejection |
| [`MovingAverage`](inc/damp/filters/moving_average.hpp#L69) | Moving-average (boxcar) filter — also a DC-preserving harmonic-notch comb |
| [`MSTOGI`](inc/damp/filters/sogi.hpp#L302) | Runtime MSTOGI with exact resonator and forward-Euler washout |
| [`NlmsFilter`](inc/damp/filters/fir.hpp#L547) | Normalized LMS adaptive FIR filter |
| [`PLLResult`](inc/damp/filters/pll.hpp#L84) | A PLL's design: its phase loop, its nominal frequency, the loop filter's PI design, and whether and why it failed. SinglePhasePLL, ThreePhasePLL and DsogiPll each run one |
| [`PLLSpec`](inc/damp/filters/pll.hpp#L54) | Sets a PLL's phase loop in physical units; design::pll takes it, and each PLL's gains and set_gains read and write it (+2 more overloads) |
| [`RobustExactDifferentiator`](inc/damp/filters/differentiator.hpp#L67) | First-order robust exact differentiator (super-twisting differentiator) |
| [`SecondOrderCoeffs`](inc/damp/filters/iir_design.hpp#L72) | DSP coefficients for second-order IIR filter |
| [`SecondOrderSectionsResult`](inc/damp/filters/biquad.hpp#L41) | An IIR filter as a cascade of second-order sections: the result BiquadCascade runs |
| [`SinglePhasePLL`](inc/damp/filters/pll.hpp#L384) | Single-Phase PLL |
| [`SOGI`](inc/damp/filters/sogi.hpp#L228) | Runtime SOGI quadrature-signal generator (live-frequency resonator) |
| [`SogiFll`](inc/damp/filters/sogi.hpp#L399) | SOGI with a Frequency-Locked Loop — self-tuning single-tone tracker |
| [`ThreePhasePLL`](inc/damp/filters/pll.hpp#L498) | Synchronous-reference-frame (SRF) PLL for balanced three-phase input |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`allpass`](inc/damp/filters/iir_design.hpp#L724) | Second-order all-pass filter design (continuous-time) (+1 more overload) |
| [`bandpass`](inc/damp/filters/iir_design.hpp#L615) | Second-order band-pass filter design (continuous-time) (+1 more overload) |
| [`butterworth_lowpass`](inc/damp/filters/iir_design.hpp#L782) | Butterworth low-pass filter design (+1 more overload) |
| [`comb_notch_window`](inc/damp/filters/moving_average.hpp#L35) | Window length for a moving-average comb that notches f_notch and all its harmonics: N = round(1 / (f_notch·Ts)) |
| [`continuous_lpf_exact_step`](inc/damp/filters/lowpass.hpp#L37) | Exact step of continuous first-order LPF ẏ = −ω_c (y − u) |
| [`fir`](inc/damp/filters/fir.hpp#L361) | Window-method FIR design from a cutoff in Hz and the sample time (+1 more overload) |
| [`highpass_1st`](inc/damp/filters/iir_design.hpp#L423) | First-order high-pass filter design (continuous-time) (+1 more overload) |
| [`highpass_2nd`](inc/damp/filters/iir_design.hpp#L559) | Second-order high-pass filter design (continuous-time) (+1 more overload) |
| [`highpass_sections`](inc/damp/filters/biquad.hpp#L495) | Nth-order Butterworth high-pass at cutoff fc as second-order sections, any order |
| [`highshelf`](inc/damp/filters/iir_design.hpp#L911) | High-shelf EQ filter: boost or cut everything above fc |
| [`lowpass`](inc/damp/filters/lowpass.hpp#L89) | Discretize a continuous low-pass TF (Tustin) into direct-form coefficients (+1 more overload) |
| [`lowpass_1st`](inc/damp/filters/iir_design.hpp#L366) | First-order low-pass filter design (continuous-time) (+1 more overload) |
| [`lowpass_2nd`](inc/damp/filters/iir_design.hpp#L480) | Second-order low-pass filter design (continuous-time) (+1 more overload) |
| [`lowpass_sections`](inc/damp/filters/biquad.hpp#L459) | Nth-order Butterworth low-pass at cutoff fc as second-order sections, any order |
| [`lowshelf`](inc/damp/filters/iir_design.hpp#L879) | Low-shelf EQ filter: boost or cut everything below fc |
| [`mstogi`](inc/damp/filters/sogi.hpp#L155) | Mixed Second/Third-Order Generalized Integrator (MSTOGI) (+1 more overload) |
| [`negative_sequence_ab`](inc/damp/filters/pll.hpp#L629) | Instantaneous negative-sequence αβ from a quadrature signal pair |
| [`notch`](inc/damp/filters/iir_design.hpp#L667) | Second-order band-reject (notch) filter design (continuous-time) (+1 more overload) |
| [`pade_delay_1st`](inc/damp/filters/pade.hpp#L33) | First-order Pade approximation of time delay (+1 more overload) |
| [`pade_delay_2nd`](inc/damp/filters/pade.hpp#L85) | Second-order Pade approximation of time delay (+1 more overload) |
| [`peaking`](inc/damp/filters/iir_design.hpp#L854) | Peaking (bell) EQ filter: boost or cut a band around f0 |
| [`pll`](inc/damp/filters/pll.hpp#L194) | Designs a phase-locked loop at a nominal frequency, its loop filter's PI from the phase loop's natural frequency and damping |
| [`positive_sequence_ab`](inc/damp/filters/pll.hpp#L608) | Instantaneous positive-sequence αβ from a quadrature signal pair |
| [`ring_back`](inc/damp/filters/detail/ring.hpp#L30) | The slot j samples before newest in a ring of last + 1 slots (newest ≤ last, j ≤ last + 1) |
| [`ring_next`](inc/damp/filters/detail/ring.hpp#L25) | The slot after i in a ring of last + 1 slots (i ≤ last) |
| [`second_order_sections`](inc/damp/filters/biquad.hpp#L368) | Factor a discrete transfer function in z into second-order sections, for BiquadCascade (+1 more overload) |
| [`sogi`](inc/damp/filters/sogi.hpp#L71) | Second-Order Generalized Integrator (SOGI) design (+1 more overload) |
| [`to_coeffs`](inc/damp/filters/iir_design.hpp#L132) | Convert StateSpace system to first-order DSP coefficients (+4 more overloads) |

> **Pose / trajectory helpers (core)**

## Trajectory value types

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`Jet`](inc/damp/trajectory/trajectory_types.hpp#L98) | Truncated jet of a scalar motion sample: d[k] = s⁽ᵏ⁾ |
| [`TrajectoryBoundary`](inc/damp/trajectory/trajectory_types.hpp#L176) | Boundary conditions at one endpoint of a polynomial trajectory: a position and its time derivatives through jerk |
| [`TrajectoryLimits`](inc/damp/trajectory/trajectory_types.hpp#L48) | Asymmetric kinematic limits for a trapezoidal or S-curve motion profile |
| [`TrajectoryState`](inc/damp/trajectory/trajectory_types.hpp#L79) | A point on a motion profile: commanded position, velocity, acceleration |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`factorial`](inc/damp/trajectory/trajectory_types.hpp#L204) | k! (exact for modest k in float/double; used up through nonic BVP / jets) |
| [`falling_factorial`](inc/damp/trajectory/trajectory_types.hpp#L217) | Falling factorial i·(i−1)···(i−k+1) = i! / (i−k)! — the k-th derivative coefficient of tⁱ. Zero when i < k |

## Kinematics / pose

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`Pose`](inc/damp/kinematics/pose.hpp#L62) | Rigid-body pose: a translation and an orientation (unit quaternion) |
| [`Translation3`](inc/damp/kinematics/pose.hpp#L39) | A 3-D translation — a thin Vec3 with domain-named conveniences |

## Motor control pack (if present)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`DqCommand`](inc/damp/motor/foc.hpp#L127) | Clamped dq voltage command from FOController::step |
| [`FOController`](inc/damp/motor/foc.hpp#L151) | dq current regulator: PI + decoupling FF → clamped Vdq |
| [`Modulator`](inc/damp/motor/modulation.hpp#L501) | Thin scheme-holding wrapper for FOC / deploy paths |
| [`PwmScheme`](inc/damp/motor/modulation.hpp#L77) | Carrier-based three-phase VSI modulation scheme |
| [`SvmDuties`](inc/damp/motor/modulation.hpp#L101) | Result of a duty-map: half-bridge duties plus an over-modulation flag |
| [`TorqueSpeedPoint`](inc/damp/motor/spm.hpp#L149) | One sample of the SPM torque–speed envelope (MTPA i_d=0 branch) |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`constant_power_torque_limit`](inc/damp/motor/foc.hpp#L85) | Constant-power torque ceiling Tₘₐₓ = P_rated / \|ω\| |
| [`current_loop_pi`](inc/damp/motor/foc.hpp#L66) | The PI of an R–L current loop 1/(L s + R) at the bandwidth ω_c, deployed at `Ts`: design::pid of the gains Kp = ω_c·L, Kᵢ = ω_c·R |
| [`decoupling_feedforward`](inc/damp/motor/foc.hpp#L113) | Decoupling + back-EMF feedforward at R = 0 (reference currents) |
| [`dpwm_zero_sequence`](inc/damp/motor/modulation.hpp#L267) | DPWM zero-sequence for a chosen discontinuous scheme |
| [`duties_from_phase_voltages`](inc/damp/motor/modulation.hpp#L362) | Map phase voltages + zero-sequence to clamped half-bridge duties |
| [`flux_from_Kv`](inc/damp/motor/spm.hpp#L55) | λ from Kᵥ via torque_constant_from_Kv |
| [`flux_from_torque_constant`](inc/damp/motor/spm.hpp#L37) | λ from datasheet Kₜ (amplitude / peak-per-phase convention) |
| [`iq_from_torque`](inc/damp/motor/spm.hpp#L71) | i_q = T_e / Kₜ for id = 0 |
| [`linear_modulation_voltage`](inc/damp/motor/modulation.hpp#L125) | Peak phase voltage at the linear SVPWM hexagon limit |
| [`max_iq`](inc/damp/motor/spm.hpp#L113) | Max positive i_q for an SPM (i_d = 0) at electrical speed |
| [`max_torque_at_speed`](inc/damp/motor/spm.hpp#L169) | SPM max-torque point at a mechanical speed (i_d = 0 only) |
| [`modulation_duty_cycles`](inc/damp/motor/modulation.hpp#L404) | Carrier-based VSI duty cycles from an αβ voltage command |
| [`modulation_index`](inc/damp/motor/modulation.hpp#L163) | Modulation index relative to the linear SVPWM circle |
| [`modulation_zero_sequence`](inc/damp/motor/modulation.hpp#L328) | Zero-sequence for any PwmScheme |
| [`motor_constant`](inc/damp/motor/spm.hpp#L63) | Motor constant Kₘ = Kₜ / √R [Nm/√W] |
| [`six_step_duty_cycles`](inc/damp/motor/modulation.hpp#L470) | Classical six-step (full-wave) duty pattern from the αβ angle |
| [`six_step_fundamental_voltage`](inc/damp/motor/modulation.hpp#L144) | Six-step (square-wave) fundamental peak phase voltage |
| [`steady_state_vdq`](inc/damp/motor/spm.hpp#L79) | Steady-state Vdq (rotor frame) |
| [`steady_state_voltage_magnitude`](inc/damp/motor/spm.hpp#L92) | \|Vdq\| at a steady-state operating point |
| [`svm_duty_cycles`](inc/damp/motor/modulation.hpp#L447) | Space-vector PWM duty cycles from an αβ voltage command |
| [`svpwm_zero_sequence`](inc/damp/motor/modulation.hpp#L198) | Min-max zero-sequence injection for space-vector PWM |
| [`thipwm_zero_sequence`](inc/damp/motor/modulation.hpp#L227) | Third-harmonic injection (THIPWM) zero-sequence — 1/6 of fundamental |
| [`torque`](inc/damp/motor/spm.hpp#L103) | Electromagnetic torque of an SPM (i_d = 0): T_e = Kₜ i_q |
| [`torque_constant_from_flux`](inc/damp/motor/spm.hpp#L29) | Kₜ = 1½ p λ [Nm/A] (amplitude-invariant) |
| [`torque_constant_from_Kv`](inc/damp/motor/spm.hpp#L46) | Kₜ from hobby Kᵥ [RPM/V] (peak line-to-line / bus-volt sense) |
| [`torque_speed_envelope`](inc/damp/motor/spm.hpp#L200) | Fixed table of SPM torque–speed envelope samples (host / LUT bake) |
| [`voltage_circle_radius`](inc/damp/motor/foc.hpp#L101) | SVPWM voltage-circle radius Vₘₐₓ = m · Vdc / √3 |

> **Embedded helpers — controls-adjacent utilities (not ETL)**

## Embedded helpers (controls-adjacent utilities)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`AdaptiveLut1D`](inc/damp/toolbox/lookup.hpp#L427) | Adaptive 1-D lookup: fixed breakpoints, online-updated cell values |
| [`AdaptiveLut2D`](inc/damp/toolbox/lookup.hpp#L500) | Adaptive 2-D lookup: fixed grid, online-updated cells (nearest grid node) |
| [`AdaptOutOfRange`](inc/damp/toolbox/lookup.hpp#L47) | How AdaptiveLut1D / AdaptiveLut2D treat samples outside the breakpoint span |
| [`AffineCal`](inc/damp/toolbox/scaling.hpp#L82) | Affine sensor calibration `y = gain·x + offset` |
| [`AnalogCrossMode`](inc/damp/toolbox/conditioning.hpp#L467) | How two redundant analog channels should relate in engineering units |
| [`AnalogCrossResult`](inc/damp/toolbox/conditioning.hpp#L489) | Output of cross_check_analog |
| [`AnalogCrossStatus`](inc/damp/toolbox/conditioning.hpp#L475) | Result of comparing two redundant analog channels |
| [`AnalogInput`](inc/damp/toolbox/io.hpp#L47) | A single analog input: range/fault check on the raw reading, then affine calibration to engineering units |
| [`AxisInput`](inc/damp/toolbox/io.hpp#L148) | Operator-axis conditioning chain (joystick / RC stick → command) |
| [`AxisPosition`](inc/damp/encoder/axis_position.hpp#L46) | The position of an axis, rotary or linear: an exact count carrying its own scale |
| [`BLINK`](inc/damp/toolbox/iec61131.hpp#L539) | BLINK (free-running square-wave / flasher) |
| [`Bounds`](inc/damp/toolbox/bounds.hpp#L89) | A per-channel closed-interval box constraint |
| [`Button`](inc/damp/toolbox/io.hpp#L196) | Debounced momentary push-button with edge and long-press detection |
| [`ConstantInertiaFeedforward`](inc/damp/toolbox/actuator.hpp#L200) | Per-axis decoupled torque feedforward: `τ = J·a + b·v + τ_c·sign(v) + g` |
| [`Counter`](inc/damp/toolbox/logic.hpp#L272) | Edge-counting up/down counter: increments on each rising edge of up, decrements on each rising edge of down. Returns the running count, saturating at the limits of T (no wrap / signed overflow) |
| [`CTD`](inc/damp/toolbox/iec61131.hpp#L351) | CTD Counter (Count Down) |
| [`CTU`](inc/damp/toolbox/iec61131.hpp#L311) | CTU Counter (Count Up) |
| [`CTUD`](inc/damp/toolbox/iec61131.hpp#L391) | CTUD Counter (Count Up Down) |
| [`Debounce`](inc/damp/toolbox/logic.hpp#L211) | Debounce: the output adopts in only after in differs from the current output continuously for stable_time. Rejects contact bounce and brief glitches. (Not an IEC block — the one everyone hand-rolls.) |
| [`DemandLimit`](inc/damp/toolbox/bounds.hpp#L275) | Caps what a state-feedback law's outer terms ask of one of its states, as an outer loop's limit does in a cascade |
| [`DFF`](inc/damp/toolbox/iec61131.hpp#L448) | D Flip-Flop (edge-triggered data latch) |
| [`DLATCH`](inc/damp/toolbox/iec61131.hpp#L479) | D Latch (level-sensitive / transparent latch) |
| [`DrivePair`](inc/damp/toolbox/io.hpp#L235) | Left/right actuator pair (differential/arcade drive output) |
| [`EncoderGate`](inc/damp/encoder/gate.hpp#L113) | Validates encoder readings before they reach the tracker |
| [`EncoderGateConfig`](inc/damp/encoder/gate.hpp#L43) | Configuration for EncoderGate. Positions in counts, as the tracker's |
| [`EncoderTracker`](inc/damp/encoder/tracker.hpp#L239) | Encoder position (exact) and speed (smoothed) from absolute counts, from design::encoder_tracker (+1 more overload) |
| [`EncoderTrackerResult`](inc/damp/encoder/tracker.hpp#L71) | An encoder tracker's design: its loop, the gains it runs, its starting state and whether it interpolates position, and whether and why it failed |
| [`EncoderTrackerSpec`](inc/damp/encoder/tracker.hpp#L43) | Sets an encoder tracker's loop; design::encoder_tracker takes it, and EncoderTracker::gains and set_gains read and write it |
| [`EncoderVerdict`](inc/damp/encoder/gate.hpp#L31) | What EncoderGate made of a reading |
| [`Extrapolation`](inc/damp/toolbox/lookup.hpp#L35) | Out-of-range behaviour for a Lut1D / Lut2D / Lut3D query beyond its breakpoints |
| [`F_TRIG`](inc/damp/toolbox/iec61131.hpp#L151) | F_TRIG (Falling Edge Trigger) |
| [`FallingEdge`](inc/damp/toolbox/logic.hpp#L47) | Falling-edge detector: true on the tick x goes true → false |
| [`HolonomicOutput`](inc/damp/toolbox/io.hpp#L356) | Four-wheel actuator set (mecanum/holonomic drive output), X-config |
| [`Hysteresis`](inc/damp/toolbox/conditioning.hpp#L284) | Hysteresis comparator (Schmitt trigger): bool output with separate on/off thresholds to reject chatter |
| [`InterpolatePosition`](inc/damp/encoder/tracker.hpp#L62) | Makes an encoder tracker's position() the loop's sub-count estimate, not the last reading extrapolated by the speed |
| [`Interpolation`](inc/damp/toolbox/lookup.hpp#L41) | In-range interpolant for Lut1D (2-D stays bilinear; use SplineSurface for C¹ grids) |
| [`Latch`](inc/damp/toolbox/logic.hpp#L65) | Set/reset latch. @tparam SetDominant which input wins when both are asserted (default: set-dominant, e.g. a trip overriding a clear) |
| [`Lut1D`](inc/damp/toolbox/lookup.hpp#L108) | 1-D interpolating lookup table over monotonic breakpoints |
| [`Lut2D`](inc/damp/toolbox/lookup.hpp#L200) | 2-D bilinear interpolating lookup table over a regular grid |
| [`Lut3D`](inc/damp/toolbox/lookup.hpp#L274) | 3-D trilinear interpolating lookup table over a regular grid |
| [`OffDelayTimer`](inc/damp/toolbox/logic.hpp#L135) | Off-delay timer: output goes true immediately when in is true and stays true until in has been false continuously for delay |
| [`OnDelayTimer`](inc/damp/toolbox/logic.hpp#L99) | On-delay timer: output goes true once in has been held true continuously for delay; drops immediately when in goes false |
| [`Periodic`](inc/damp/toolbox/timing.hpp#L177) | Periodic trigger — fires once per elapsed period |
| [`PhaseUnwrapper`](inc/damp/encoder/unwrap.hpp#L44) | Counts whole periods from successive fine phases (no hardware counter) |
| [`PulseTimer`](inc/damp/toolbox/logic.hpp#L170) | Pulse timer (non-retriggerable): a rising edge of in emits a fixed |
| [`QuadMode`](inc/damp/encoder/quadrature.hpp#L45) | Quadrature decode resolution (edges counted per A/B cycle) |
| [`QuadratureDecoder`](inc/damp/encoder/quadrature.hpp#L77) | Software A/B quadrature decoder with optional index |
| [`R_TRIG`](inc/damp/toolbox/iec61131.hpp#L116) | R_TRIG (Rising Edge Trigger) |
| [`RangeMonitor`](inc/damp/toolbox/conditioning.hpp#L403) | Analog-input range/fault monitor (NAMUR NE43 pattern) |
| [`RedundantAnalogPair`](inc/damp/toolbox/io.hpp#L91) | Dual-channel analog input with same-slope or opposite-slope cross-check |
| [`RisingEdge`](inc/damp/toolbox/logic.hpp#L33) | Rising-edge detector: true on the tick x goes false → true |
| [`RS`](inc/damp/toolbox/iec61131.hpp#L89) | RS Latch (Reset-Set Latch) |
| [`ServoAxis`](inc/damp/toolbox/actuator.hpp#L106) | One servoactuator transmission: SI joint unit ⟷ drive (motor) units |
| [`ServoBank`](inc/damp/toolbox/actuator.hpp#L232) | A bank of ServoAxis transmissions: maps a synchronized multi-axis TrajectoryState array straight to drive commands in one call |
| [`ServoCommand`](inc/damp/toolbox/actuator.hpp#L83) | A drive-native servoactuator setpoint: position, velocity, torque |
| [`SignalRange`](inc/damp/toolbox/conditioning.hpp#L352) | The measuring span and wire-fault limits of an analog input (NAMUR NE43 pattern) |
| [`SignalStatus`](inc/damp/toolbox/conditioning.hpp#L320) | Classification of an analog input against its valid/fault bands |
| [`SinCosCalibration`](inc/damp/encoder/sincos.hpp#L65) | Per-channel gain/offset trims for the sin/cos front end (hardware calibration) |
| [`SinCosSample`](inc/damp/encoder/sincos.hpp#L77) | One decoded sin/cos sample: the fine phase and the signal amplitude |
| [`SlewLimiter`](inc/damp/toolbox/conditioning.hpp#L220) | Slew-rate limiter: bound how fast the output may follow the target |
| [`SplineSurface`](inc/damp/toolbox/lookup.hpp#L393) | 2-D interpolating surface with smooth (Catmull-Rom spline) blending |
| [`SR`](inc/damp/toolbox/iec61131.hpp#L61) | SR Latch (Set-dominant Set-Reset Latch) |
| [`Stopwatch`](inc/damp/toolbox/timing.hpp#L98) | Free-running elapsed-time accumulator |
| [`TFF`](inc/damp/toolbox/iec61131.hpp#L504) | T Flip-Flop (toggle on rising edge) |
| [`Thermistor`](inc/damp/toolbox/thermistor.hpp#L183) | NTC thermistor linearization (resistance → temperature) |
| [`ThermistorResult`](inc/damp/toolbox/thermistor.hpp#L43) | Fitted NTC coefficients in Steinhart-Hart form |
| [`Timeout`](inc/damp/toolbox/timing.hpp#L133) | One-shot timeout |
| [`TOF`](inc/damp/toolbox/iec61131.hpp#L221) | TOF Timer (Timer Off Delay) |
| [`Toggle`](inc/damp/toolbox/logic.hpp#L243) | Toggle (T flip-flop): output flips on each rising edge of in |
| [`TON`](inc/damp/toolbox/iec61131.hpp#L181) | TON Timer (Timer On Delay) |
| [`TP`](inc/damp/toolbox/iec61131.hpp#L259) | TP Timer (Timer Pulse) |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`catmull_1d`](inc/damp/toolbox/lookup.hpp#L339) | 1-D non-uniform Catmull-Rom (cubic Hermite) evaluation |
| [`classify_range`](inc/damp/toolbox/conditioning.hpp#L369) | Classify x against the valid span and the wire-fault limits of range |
| [`combine_quadrature`](inc/damp/encoder/sincos.hpp#L119) | Absolute position from a quadrature edge counter and the fine phase |
| [`cross_check_analog`](inc/damp/toolbox/conditioning.hpp#L543) | Cross-check two calibrated analog readings for redundant sensors |
| [`deadband`](inc/damp/toolbox/conditioning.hpp#L47) | Dead zone over `[lower, upper]`, matching Simulink®'s Dead Zone block (+1 more overload) |
| [`decode_sincos`](inc/damp/encoder/sincos.hpp#L91) | Trim a (sin, cos) pair and decode its phase |
| [`differential_drive`](inc/damp/toolbox/io.hpp#L263) | Differential (tank) drive mixer: throttle + turn → left/right |
| [`encoder_tracker`](inc/damp/encoder/tracker.hpp#L175) | Designs an encoder PLL's gains from its bandwidth and certifies them at the period between readings |
| [`expo`](inc/damp/toolbox/conditioning.hpp#L202) | Exponential response curve `y = (1−k)·x + k·x³` (RC "expo") |
| [`h_pattern`](inc/damp/toolbox/io.hpp#L286) | H-pattern (dual-lever / tank) drive: one lever per track, no mixing |
| [`holonomic_drive`](inc/damp/toolbox/io.hpp#L387) | Four-wheel holonomic drive mixer (mecanum / omni) |
| [`inverse_deadband`](inc/damp/toolbox/conditioning.hpp#L79) | Inverse dead zone: add an offset to overcome a physical dead zone (valve overlap, static friction, motor stiction), with independent negative/positive offsets (+1 more overload) |
| [`inverse_deadband_sine`](inc/damp/toolbox/conditioning.hpp#L162) | Sine-shaped inverse dead zone (full boost once \|x\|≥w) |
| [`inverse_deadband_soft`](inc/damp/toolbox/conditioning.hpp#L138) | Smooth inverse dead zone via soft-sign (tanh-like Coulomb boost) |
| [`inverse_lerp`](inc/damp/toolbox/scaling.hpp#L47) | Inverse of lerp: the fraction t such that `lerp(a, b, t) == x` |
| [`is_fault`](inc/damp/toolbox/conditioning.hpp#L334) | True for a wire fault (FaultLow/FaultHigh) — i.e. not a real reading at all |
| [`is_usable`](inc/damp/toolbox/conditioning.hpp#L508) | True when a channel reading may still be used (in-span or saturated) |
| [`is_valid`](inc/damp/toolbox/conditioning.hpp#L329) | True only for the in-span status |
| [`iso_c_drive`](inc/damp/toolbox/io.hpp#L305) | ISO-C (single-stick, coordinated / curvature) drive |
| [`lerp`](inc/damp/toolbox/scaling.hpp#L34) | Linear interpolation between a and b by fraction t |
| [`LIMIT`](inc/damp/toolbox/iec61131.hpp#L590) | LIMIT (IEC 61131-3 selection function): clamp in to [mn, mx] |
| [`linear_screw`](inc/damp/toolbox/actuator.hpp#L169) | Build a ServoAxis for a linear axis driven by a leadscrew/belt |
| [`lut_segment`](inc/damp/toolbox/lookup.hpp#L62) | Index of the interpolation segment containing x |
| [`MUX`](inc/damp/toolbox/iec61131.hpp#L609) | MUX (IEC 61131-3 multiplexer): select input k of N (0-based) |
| [`poly_horner`](inc/damp/toolbox/scaling.hpp#L137) | Evaluate a polynomial at x by Horner's method |
| [`rescale`](inc/damp/toolbox/scaling.hpp#L68) | Affine map of x from the input range to the output range |
| [`rotary_gearbox`](inc/damp/toolbox/actuator.hpp#L152) | Build a ServoAxis for a rotary joint behind a gearbox |
| [`scaled_deadband`](inc/damp/toolbox/conditioning.hpp#L183) | Center dead zone that rescales the surviving range back to full span |
| [`SEL`](inc/damp/toolbox/iec61131.hpp#L598) | SEL (IEC 61131-3 binary selection): g ? in1 : in0 |
| [`soft_sign`](inc/damp/toolbox/conditioning.hpp#L105) | Smooth unit direction x / √(x²+ε²) ∈ (−1,1) |
| [`steer_map`](inc/damp/toolbox/io.hpp#L345) | Curve-driven steering map — arbitrary `(throttle, turn)` geometry |
| [`steinhart_hart`](inc/damp/toolbox/thermistor.hpp#L128) | Fit the Steinhart-Hart coefficients from three calibration points |
| [`thermistor_beta`](inc/damp/toolbox/thermistor.hpp#L82) | Fit NTC coefficients from the Beta-parameter model |
| [`two_point_cal`](inc/damp/toolbox/scaling.hpp#L111) | Fit an AffineCal through two `(raw, engineering)` points |
| [`wrapped_delta`](inc/damp/encoder/quadrature.hpp#L39) | Signed difference between two unsigned counter readings, wrap-safe |

> **Host — analysis, sim, MATLAB® aliases**

## Frequency-domain analysis (host)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`BodeResult`](inc/damp/analysis/frequency.hpp#L59) | Bode plot data for a SISO system |
| [`DiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L36) | Disk margin of a SISO loop: the disk size α and the gain and phase margins it guarantees |
| [`FrequencyPoint`](inc/damp/analysis/frequency.hpp#L37) | Single-point frequency response result |
| [`GangOfFourResult`](inc/damp/analysis/sensitivity.hpp#L29) | Gang of four of a loop u = C(r − y): S, T, PS and CS, each a state-space model on the closed loop's states |
| [`GangOfSevenResult`](inc/damp/analysis/sensitivity.hpp#L45) | Gang of seven of a two-degree-of-freedom loop u = K[r; y]: the gang of four of its feedback path plus the reference responses |
| [`HinfNormResult`](inc/damp/analysis/norms.hpp#L125) | H∞ norm of a stable system and the frequency of its peak |
| [`ImpedanceResult`](inc/damp/analysis/frequency.hpp#L915) | Result of impedance frequency response evaluation |
| [`LoopDiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L55) | Loop-at-a-time disk margins of a square MIMO loop: one SISO disk margin per channel |
| [`LoopResponseResult`](inc/damp/analysis/frequency.hpp#L420) | Open-loop and closed-loop frequency response package |
| [`LoopSummary`](inc/damp/analysis/frequency.hpp#L453) | Compact loop summary metrics for quick stability/robustness checks |
| [`LsimInfo`](inc/damp/analysis/time_response.hpp#L513) | Transient characteristics of an arbitrary response signal |
| [`LsimResult`](inc/damp/analysis/time_response.hpp#L66) | Result of a single-trajectory simulation: time, output, and state history |
| [`MiddlebrookResult`](inc/damp/analysis/frequency.hpp#L939) | Result of Middlebrook minor loop gain analysis |
| [`NicholsPoint`](inc/damp/analysis/frequency.hpp#L694) | Single-point Nichols chart sample (open-loop phase vs magnitude) |
| [`NicholsResult`](inc/damp/analysis/frequency.hpp#L706) | Nichols chart locus across a frequency sweep |
| [`NyquistPoint`](inc/damp/analysis/frequency.hpp#L374) | Single-point Nyquist response data |
| [`NyquistResult`](inc/damp/analysis/frequency.hpp#L386) | Nyquist response data across a frequency sweep |
| [`PoleInfo`](inc/damp/analysis/poles.hpp#L52) | Natural frequency and damping ratio for each pole |
| [`PoleZeroMap`](inc/damp/analysis/poles.hpp#L98) | Poles and zeros of a system, for pole-zero plotting |
| [`RootLocusResult`](inc/damp/analysis/poles.hpp#L230) | Root-locus data: closed-loop poles along a gain grid |
| [`SigmaPoint`](inc/damp/analysis/frequency.hpp#L779) | Singular values of G(jω) at one frequency |
| [`SigmaResult`](inc/damp/analysis/frequency.hpp#L793) | Singular-value frequency response over a grid |
| [`StepInfo`](inc/damp/analysis/time_response.hpp#L381) | Step-response characteristics of a single output signal |
| [`TimeResponse`](inc/damp/analysis/time_response.hpp#L51) | Multi-channel time-domain response sampled on a time grid |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`arange`](inc/damp/analysis/linspace.hpp#L115) | Half-open arithmetic range [start, stop) with step step (+2 more overloads) |
| [`bode`](inc/damp/analysis/frequency.hpp#L267) | Compute Bode plot data for a SISO state-space system (+2 more overloads) |
| [`canonical_phase_margin`](inc/damp/analysis/frequency.hpp#L150) | Normalize phase margin to (-180, 180] |
| [`damp`](inc/damp/analysis/poles.hpp#L70) | Compute natural frequency and damping for each pole |
| [`dcgain`](inc/damp/analysis/norms.hpp#L42) | Compute DC gain of a continuous-time system |
| [`disk_margin`](inc/damp/analysis/disk_margin.hpp#L158) | Disk margin of a SISO loop L under unity negative feedback |
| [`frf_s_or_z`](inc/damp/analysis/frequency.hpp#L1019) | FRF evaluation point: jω (continuous) or e^{jωTs} (discrete) |
| [`gain_margin_unwrapped`](inc/damp/analysis/frequency.hpp#L211) | Find the gain margin using the unwrapped phase trajectory |
| [`gang_of_four`](inc/damp/analysis/sensitivity.hpp#L207) | Gang of four of a plant P and a controller C on the error, u = C(r − y) |
| [`gang_of_seven`](inc/damp/analysis/sensitivity.hpp#L150) | Gang of seven of a plant and a two-degree-of-freedom controller u = K[r; y] |
| [`geomspace`](inc/damp/analysis/linspace.hpp#L68) | Geometric sequence from start to end (endpoint values, not exponents) (+1 more overload) |
| [`impedance`](inc/damp/analysis/frequency.hpp#L1090) | Compute impedance frequency response from a SISO impedance transfer function |
| [`impedance_from_admittance`](inc/damp/analysis/frequency.hpp#L1045) | Compute impedance frequency response from a SISO admittance system |
| [`impulse`](inc/damp/analysis/time_response.hpp#L198) | Impulse response of a (MIMO) state-space system (+1 more overload) |
| [`initial`](inc/damp/analysis/time_response.hpp#L246) | Initial-condition (free) response of a (MIMO) state-space system |
| [`linspace`](inc/damp/analysis/linspace.hpp#L36) | num evenly spaced values from start to end inclusive (+1 more overload) |
| [`loop_at_a_time_disk_margin`](inc/damp/analysis/disk_margin.hpp#L197) | Loop-at-a-time disk margins of a square MIMO loop L under unity negative feedback |
| [`loop_metrics`](inc/damp/analysis/frequency.hpp#L485) | One-call loop analysis: compute L/S/T response and return compact metrics (+1 more overload) |
| [`loop_response`](inc/damp/analysis/frequency.hpp#L590) | Compute open-loop L, sensitivity S, complementary sensitivity T, and Nyquist data (+1 more overload) |
| [`lsim`](inc/damp/analysis/time_response.hpp#L284) | Forced time response of a (MIMO) state-space system to an input signal (+1 more overload) |
| [`lsiminfo`](inc/damp/analysis/time_response.hpp#L533) | Compute transient characteristics from an output/time signal |
| [`middlebrook`](inc/damp/analysis/frequency.hpp#L1133) | Middlebrook stability analysis of a cascaded source and load from their impedances |
| [`nichols`](inc/damp/analysis/frequency.hpp#L723) | Build Nichols points from existing Bode data (+2 more overloads) |
| [`norm_h2`](inc/damp/analysis/norms.hpp#L81) | H2 norm of a state-space system |
| [`norm_hinf`](inc/damp/analysis/norms.hpp#L343) | H∞ norm of a stable state-space system, sup σ̄(G) over the imaginary axis or the unit circle, and its frequency |
| [`nyquist`](inc/damp/analysis/frequency.hpp#L502) | Compute Nyquist data for a SISO state-space system (+1 more overload) |
| [`phase_margin_unwrapped`](inc/damp/analysis/frequency.hpp#L169) | Find the phase margin using the unwrapped phase trajectory |
| [`poles`](inc/damp/analysis/poles.hpp#L40) | Compute open-loop poles (eigenvalues of A matrix) |
| [`poly_roots`](inc/damp/analysis/poles.hpp#L146) | Roots of a polynomial given highest power first (MATLAB® `roots`) |
| [`pzmap`](inc/damp/analysis/poles.hpp#L169) | Pole-zero map of a SISO transfer function (MATLAB® `pzmap(tf)`) (+2 more overloads) |
| [`rlocus`](inc/damp/analysis/poles.hpp#L289) | Root locus of a SISO state-space plant over an explicit gain grid (+1 more overload) |
| [`sigma`](inc/damp/analysis/frequency.hpp#L836) | Singular-value frequency response of a (possibly MIMO) state-space system (+1 more overload) |
| [`step`](inc/damp/analysis/time_response.hpp#L164) | Step response of a (MIMO) state-space system (+1 more overload) |
| [`stepinfo`](inc/damp/analysis/time_response.hpp#L402) | Compute step-response characteristics from an output/time signal (+1 more overload) |
| [`summarize_loop_response`](inc/damp/analysis/frequency.hpp#L465) | Summarize loop_response() results into one compact metrics struct |
| [`unwrap_phase_deg`](inc/damp/analysis/frequency.hpp#L127) | Unwrap phase data in degrees to avoid +/-180 discontinuities |

## Simulation / SIL harness (host)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`AdaptiveOptions`](inc/damp/simulation/solver.hpp#L355) | Options for adaptive-step ODE integration |
| [`AdaptiveStepIntegrator`](inc/damp/simulation/integrator.hpp#L134) | Integrator that reports a genuine embedded local-error estimate |
| [`AdaptiveStepSolver`](inc/damp/simulation/solver.hpp#L410) | Adaptive-step ODE solver (+1 more overload) |
| [`BackwardEuler`](inc/damp/simulation/integrator.hpp#L362) | Backward Euler integrator |
| [`BDF2`](inc/damp/simulation/integrator.hpp#L421) | Backward Differentiation Formula 2 (BDF2) integrator |
| [`CachedZoh`](inc/damp/simulation/cached_zoh.hpp#L62) | Cached discrete ZOH maps Ad, Bd for step size h |
| [`Discrete`](inc/damp/simulation/integrator.hpp#L152) | Discrete-time integrator (no integration, just one step) |
| [`DP45`](inc/damp/simulation/integrator.hpp#L796) | Dormand-Prince 5(4) adaptive integrator — the ode45 pair |
| [`ErrorTolerance`](inc/damp/simulation/solver.hpp#L302) | Scalar-or-vector local-error tolerance for adaptive ODE control |
| [`EventSimConfig`](inc/damp/simulation/hybrid.hpp#L67) | Configuration for event-driven hybrid / multi-rate style runs |
| [`Exact`](inc/damp/simulation/integrator.hpp#L186) | Exact integrator for LTI systems |
| [`FixedStepSolver`](inc/damp/simulation/solver.hpp#L145) | Fixed-step ODE solver (+1 more overload) |
| [`ForwardEuler`](inc/damp/simulation/integrator.hpp#L242) | Forward Euler integrator |
| [`Heun`](inc/damp/simulation/integrator.hpp#L879) | Heun's method (Improved Euler, RK2) integrator |
| [`HybridEventAction`](inc/damp/simulation/hybrid.hpp#L104) | Action applied when an event fires (after Exact advance to the event time) |
| [`HybridSimulationResult`](inc/damp/simulation/hybrid.hpp#L79) | Result of a piecewise-LTI hybrid simulation |
| [`IntegrationResult`](inc/damp/simulation/integrator.hpp#L62) | Result of an integration step |
| [`LogPolicy`](inc/damp/simulation/hybrid.hpp#L58) | How often to record samples along a hybrid trajectory |
| [`MultiRateConfig`](inc/damp/simulation/multirate.hpp#L81) | Configuration for multi-rate closed-loop runs |
| [`PiecewiseLTI`](inc/damp/simulation/hybrid.hpp#L93) | Plant: NModes continuous LTI pieces (same state/input/output dimensions) |
| [`RK23`](inc/damp/simulation/integrator.hpp#L934) | Bogacki-Shampine 2(3) adaptive integrator |
| [`RK3`](inc/damp/simulation/integrator.hpp#L1001) | Classical 3rd-order Runge-Kutta (RK3) integrator |
| [`RK4`](inc/damp/simulation/integrator.hpp#L726) | Classical 4th-order Runge-Kutta (RK4) integrator |
| [`SimulationResult`](inc/damp/simulation/simulate.hpp#L140) | Result of a closed-loop simulation |
| [`SisoReferenceAdapter`](inc/damp/simulation/simulate.hpp#L108) | Adapt a SISO `step(r, y)` controller for callables that want `u = f(y)` or `u = f(t, y)` (the older simulate contracts) |
| [`SolveResult`](inc/damp/simulation/solver.hpp#L86) | Result of an ODE solve operation |
| [`SymplecticEuler`](inc/damp/simulation/integrator.hpp#L297) | Semi-implicit (symplectic) Euler for mechanical systems |
| [`Trapezoidal`](inc/damp/simulation/integrator.hpp#L668) | Trapezoidal (Tustin) integrator |
| [`TRBDF2`](inc/damp/simulation/integrator.hpp#L543) | TR-BDF2 composite integrator with an embedded error estimate (the ode23tb scheme) |
| [`TwoRateSimulationResult`](inc/damp/simulation/multirate.hpp#L108) | Result of a two-rate cascade simulation |
| [`XyPlotOpts`](inc/damp/simulation/plot_plotly.hpp#L539) | Optional axis framing for plot_xy |
| [`XySeries`](inc/damp/simulation/plot_plotly.hpp#L519) | One series for a planar (x, y) scatter / path plot |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`adaptive_solve`](inc/damp/simulation/solver.hpp#L834) | Adaptive-step solve in one call |
| [`apply_wet_plotly_shell`](inc/damp/simulation/plot_plotly.hpp#L66) | Apply damp's full-window HTML shell to plotlypp-generated markup |
| [`bodemag`](inc/damp/simulation/plot_plotly.hpp#L803) | Plot a magnitude-only Bode diagram (log frequency, dB magnitude) |
| [`bodeplot`](inc/damp/simulation/plot_plotly.hpp#L789) | Plot magnitude and phase Bode subplots |
| [`exact_lti_step`](inc/damp/simulation/hybrid.hpp#L308) | Exact open-loop step of a single continuous LTI system |
| [`extract_channel`](inc/damp/simulation/plot_plotly.hpp#L225) | Extract the i-th element from each vector entry into a std::vector<double> |
| [`fires_at`](inc/damp/simulation/multirate.hpp#L73) | True when base tick tick is a firing instant for divisor |
| [`fixed_solve`](inc/damp/simulation/solver.hpp#L286) | Fixed-step solve in one call |
| [`impulseplot`](inc/damp/simulation/plot_plotly.hpp#L740) | Plot an impulse response, one trace per input/output pair |
| [`locate_zero_crossing_exact`](inc/damp/simulation/hybrid.hpp#L338) | Locate a state zero-crossing of g(x) on an Exact LTI segment |
| [`lsimplot`](inc/damp/simulation/plot_plotly.hpp#L756) | Plot a forced (lsim) simulation, one trace per output |
| [`nicholsplot`](inc/damp/simulation/plot_plotly.hpp#L949) | Plot a Nichols chart (open-loop phase vs magnitude) with M-circle grid |
| [`nyquistplot`](inc/damp/simulation/plot_plotly.hpp#L828) | Plot a Nyquist locus with the -1 critical point marked |
| [`panel_color`](inc/damp/simulation/plot_plotly.hpp#L316) | Plotly default colorway entry for index i within a single subplot |
| [`panel_legend`](inc/damp/simulation/plot_plotly.hpp#L299) | Per-panel legend box just right of a stacked subplot band |
| [`panel_legend_id`](inc/damp/simulation/plot_plotly.hpp#L285) | Legend id for subplot row (1-based): "legend", "legend2", … |
| [`panel_x_domain`](inc/damp/simulation/plot_plotly.hpp#L275) | Horizontal domain for stacked multi-panel x-axes |
| [`plot_bode`](inc/damp/simulation/plot_plotly.hpp#L424) | Plot Bode magnitude and phase as subplots |
| [`plot_line`](inc/damp/simulation/plot_plotly.hpp#L493) | Simple line plot of time vs value |
| [`plot_simulation`](inc/damp/simulation/plot_plotly.hpp#L345) | Plot simulation results with subplots for states, outputs, and inputs |
| [`plot_step`](inc/damp/simulation/plot_plotly.hpp#L628) | Plot step response data |
| [`plot_xy`](inc/damp/simulation/plot_plotly.hpp#L560) | Multi-series planar scatter (true 2-D path / locus) (+1 more overload) |
| [`plots_root_for`](inc/damp/simulation/plot_plotly.hpp#L120) | Walk up from dir until a directory named "plots" is found |
| [`pzplot`](inc/damp/simulation/plot_plotly.hpp#L855) | Plot a pole-zero map on the complex plane (poles as ×, zeros as ○) |
| [`quantize`](inc/damp/simulation/quantize.hpp#L66) | ADC reading of x: x rounded to the nearest multiple of lsb, then clamped to [lo, hi] |
| [`rlocusplot`](inc/damp/simulation/plot_plotly.hpp#L1047) | Plot a root locus (closed-loop poles vs gain) on the complex plane |
| [`sigmaplot`](inc/damp/simulation/plot_plotly.hpp#L1004) | Plot singular-value frequency response (log frequency, dB) |
| [`simulate`](inc/damp/simulation/simulate.hpp#L175) | Simulate a nonlinear plant with a controller in closed loop |
| [`simulate_cached_zoh`](inc/damp/simulation/cached_zoh.hpp#L177) | Simulate a continuous LTI plant with fixed ZOH step and held input (+1 more overload) |
| [`simulate_cached_zoh_multirate`](inc/damp/simulation/cached_zoh.hpp#L258) | Multi-rate ZOH: held control samples, dense plant samples for plotting |
| [`simulate_discrete`](inc/damp/simulation/simulate.hpp#L555) | Simulate a discrete-time system with a controller |
| [`simulate_discrete_nonlinear`](inc/damp/simulation/simulate.hpp#L504) | Simulate a discrete-time nonlinear plant with a controller |
| [`simulate_lti`](inc/damp/simulation/simulate.hpp#L383) | Simulate a continuous LTI system with a controller |
| [`simulate_lti_siso`](inc/damp/simulation/simulate.hpp#L445) | SIL: continuous SISO LTI plant under a sampled SISO controller with constant reference |
| [`simulate_multirate`](inc/damp/simulation/multirate.hpp#L142) | Multi-rate closed-loop simulation with MultiRateConfig (+1 more overload) |
| [`simulate_piecewise_lti`](inc/damp/simulation/hybrid.hpp#L185) | Simulate a piecewise-LTI plant with Exact integration between events |
| [`simulate_sampled`](inc/damp/simulation/simulate.hpp#L252) | Simulate a continuous plant under a discrete (sampled) controller — multi-rate |
| [`simulate_state_feedback`](inc/damp/simulation/simulate.hpp#L327) | Simulate a nonlinear plant with state-feedback controller |
| [`simulate_two_rate`](inc/damp/simulation/multirate.hpp#L266) | Two-rate cascade with MultiRateConfig (+1 more overload) |
| [`simulate_two_rate_lti`](inc/damp/simulation/multirate.hpp#L415) | Two-rate cascade on a continuous LTI plant (A, B, C, D) |
| [`siso_ref`](inc/damp/simulation/simulate.hpp#L127) | Build a SisoReferenceAdapter for a SISO `step(r, y)` controller |
| [`stepplot`](inc/damp/simulation/plot_plotly.hpp#L724) | Plot a step response, one trace per input/output pair |
| [`to_double_vector`](inc/damp/simulation/plot_plotly.hpp#L238) | Convert std::vector\<T\> to std::vector<double> |
| [`to_std_vector`](inc/damp/simulation/plot_plotly.hpp#L213) | Convert a ColVec<N,T> to std::vector<double> for plotlypp |
| [`write_html`](inc/damp/simulation/plot_plotly.hpp#L147) | Write a plotlypp figure to HTML with damp's shell (prefer over writeHtml) |
| [`write_hybrid_trace_npy`](inc/damp/simulation/npy_export.hpp#L101) | Pack HybridSimulationResult into (N, 2+NX+NU+NY) float64: t, mode, x..., u..., y |
| [`write_npy_f64`](inc/damp/simulation/npy_export.hpp#L42) | Write a C-order float64 array as a .npy file |

## MATLAB®-style aliases (host)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`AllMarginResult`](inc/damp/matlab.hpp#L1500) | All classical margins including delay margin (superset of margin) |
| [`MarginResult`](inc/damp/matlab.hpp#L1452) | Gain/phase margins and their crossover frequencies |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`acker`](inc/damp/matlab.hpp#L971) | Single-input pole placement (MATLAB®'s acker) |
| [`allmargin`](inc/damp/matlab.hpp#L1521) | Gain, phase, and delay margins of a SISO loop over a frequency grid |
| [`balreal`](inc/damp/matlab.hpp#L396) | MATLAB® short alias for design::balanced_realization |
| [`balred`](inc/damp/matlab.hpp#L415) | MATLAB® short alias for design::balanced_reduction to NR states |
| [`bandwidth`](inc/damp/matlab.hpp#L1609) | -3 dB bandwidth of a SISO system over a frequency grid |
| [`c2d`](inc/damp/matlab.hpp#L478) | MATLAB® interface function c2d to discretize a continuous-time state-space system (+2 more overloads) |
| [`canon`](inc/damp/matlab.hpp#L553) | MATLAB® canon(sys) / canon(sys, 'modal'): real modal canonical form and its transform (+1 more overload) |
| [`ctrb`](inc/damp/matlab.hpp#L439) | MATLAB® short alias for controllability_matrix (+1 more overload) |
| [`ctrbf`](inc/damp/matlab.hpp#L594) | MATLAB® ctrbf(A, B, C): controllability staircase form, its orthogonal transform and rank |
| [`d2d`](inc/damp/matlab.hpp#L511) | MATLAB® d2d: resample a ZOH-discrete model to a new sample time |
| [`diskmargin`](inc/damp/matlab.hpp#L1538) | Disk margin of a SISO loop (+1 more overload) |
| [`dlqe`](inc/damp/matlab.hpp#L1089) | Discrete linear-quadratic estimator from matrices (MATLAB®'s dlqe) |
| [`dlqr`](inc/damp/matlab.hpp#L1037) | Discrete-time Linear-Quadratic Regulator design (MATLAB®'s dlqr) |
| [`dlyap`](inc/damp/matlab.hpp#L1629) | MATLAB® alias for the discrete Lyapunov solve AXAᵀ−X+Q=0 |
| [`dlyapchol`](inc/damp/matlab.hpp#L1649) | MATLAB® alias for the Cholesky factor of the discrete Lyapunov solution (X = RᵀR) |
| [`eig`](inc/damp/matlab.hpp#L722) | MATLAB® short alias for the eigenvalues of a square matrix |
| [`estim`](inc/damp/matlab.hpp#L784) | Form the state estimator from a plant and an estimator gain |
| [`expm`](inc/damp/matlab.hpp#L734) | MATLAB® short alias for the matrix exponential (mat::expm) |
| [`eye`](inc/damp/matlab.hpp#L662) | Create an identity matrix of size n x n |
| [`fir1`](inc/damp/matlab.hpp#L239) | MATLAB®'s fir1(n, Wn): a window-method FIR of order n, n + 1 taps, at the cutoff (+1 more overload) |
| [`gram`](inc/damp/matlab.hpp#L1705) | MATLAB® alias for the controllability/observability Gramian of a system |
| [`hankelsv`](inc/damp/matlab.hpp#L405) | MATLAB® short alias for design::hankel_singular_values |
| [`hinfnorm`](inc/damp/matlab.hpp#L1731) | MATLAB® alias for the H∞ system norm [ninf, fpeak] = hinfnorm(sys, tol) |
| [`isstable`](inc/damp/matlab.hpp#L1562) | Stability predicate for a state-space model (+1 more overload) |
| [`kalmd`](inc/damp/matlab.hpp#L1113) | Discrete Kalman estimator for a continuous plant and continuous noise (MATLAB®'s kalmd) |
| [`linmod`](inc/damp/matlab.hpp#L643) | MATLAB®-style nonlinear linearization about an operating point |
| [`logm`](inc/damp/matlab.hpp#L760) | MATLAB® short alias for the principal matrix logarithm (mat::log) |
| [`logspace`](inc/damp/matlab.hpp#L1424) | n points from 10ᵃ to 10ᵇ, logarithmically spaced (decade exponents, as MATLAB®'s) |
| [`lqg`](inc/damp/matlab.hpp#L1233) | Linear-Quadratic-Gaussian regulator design |
| [`lqgreg`](inc/damp/matlab.hpp#L1261) | Combine separate Kalman filter and LQR designs into an LQG controller (+1 more overload) |
| [`lqgtrack`](inc/damp/matlab.hpp#L1310) | Linear-Quadratic-Gaussian design with integral action for tracking (+2 more overloads) |
| [`lqi`](inc/damp/matlab.hpp#L1193) | Linear-Quadratic Integral design for tracking (+2 more overloads) |
| [`lqr`](inc/damp/matlab.hpp#L1017) | Continuous-time LQR design (MATLAB®'s lqr) |
| [`lqrd`](inc/damp/matlab.hpp#L1052) | Sampled-data LQR from a continuous plant: ZOH dynamics + Van Loan cost (MATLAB®'s lqrd) (+1 more overload) |
| [`lqry`](inc/damp/matlab.hpp#L1139) | Output-weighted continuous LQR (state cost Q = Cᵀ Q_y C) (+1 more overload) |
| [`lyap`](inc/damp/matlab.hpp#L1619) | MATLAB® alias for the continuous Lyapunov solve AX+XAᵀ+Q=0 |
| [`lyapchol`](inc/damp/matlab.hpp#L1639) | MATLAB® alias for the Cholesky factor of the continuous Lyapunov solution (X = RᵀR) |
| [`make1DOF`](inc/damp/matlab.hpp#L357) | Force 1-DOF setpoint weights on a PID design result (b=c=1) |
| [`make2DOF`](inc/damp/matlab.hpp#L373) | Apply 2-DOF setpoint weights on a PID design result |
| [`margin`](inc/damp/matlab.hpp#L1473) | Gain and phase margins of a SISO loop over a frequency grid |
| [`minreal`](inc/damp/matlab.hpp#L387) | MATLAB® short alias for design::minreal, with its default tolerance √ε |
| [`modred`](inc/damp/matlab.hpp#L428) | MATLAB® short alias for design::eliminate_states (0-based indices) |
| [`norm`](inc/damp/matlab.hpp#L1721) | MATLAB® alias for the H2 system norm norm(sys,2) |
| [`null`](inc/damp/matlab.hpp#L707) | MATLAB® short alias for an orthonormal null-space basis: an optional, empty when the SVD fails |
| [`obsv`](inc/damp/matlab.hpp#L455) | MATLAB® short alias for observability_matrix (+1 more overload) |
| [`obsvf`](inc/damp/matlab.hpp#L604) | MATLAB® obsvf(A, B, C): observability staircase form, its orthogonal transform and rank |
| [`ones`](inc/damp/matlab.hpp#L671) | N×N matrix of ones |
| [`pade`](inc/damp/matlab.hpp#L1591) | Padé approximation of order N (1 or 2) of the pure delay e^{−sT} |
| [`pid`](inc/damp/matlab.hpp#L302) | MATLAB®-style parallel-form continuous PID constructor |
| [`pidstd`](inc/damp/matlab.hpp#L325) | Standard-form continuous PID constructor (1-DOF) |
| [`pidstd2`](inc/damp/matlab.hpp#L344) | Standard-form continuous 2-DOF PID constructor |
| [`pidtune`](inc/damp/matlab.hpp#L1361) | Plant-aware PID tune at crossover ωc (MATLAB® pidtune spelling): a 60° PID, the continuous gains |
| [`pinv`](inc/damp/matlab.hpp#L694) | MATLAB® short alias for the Moore–Penrose pseudoinverse: an optional, empty when the SVD fails |
| [`place`](inc/damp/matlab.hpp#L996) | Robust multi-input pole placement (MATLAB®'s place) |
| [`pole`](inc/damp/matlab.hpp#L1436) | MATLAB® short alias for the open-loop poles of a system |
| [`prescale`](inc/damp/matlab.hpp#L534) | MATLAB® prescale: diagonal state scaling that balances A, B and C |
| [`quadprog`](inc/damp/matlab.hpp#L1660) | MATLAB® alias for the dense inequality-constrained QP solve (+1 more overload) |
| [`reg`](inc/damp/matlab.hpp#L815) | Form the observer-based compensator y → u from a plant, K and L |
| [`sqrtm`](inc/damp/matlab.hpp#L747) | MATLAB® short alias for the principal matrix square root (mat::sqrt) |
| [`ss`](inc/damp/matlab.hpp#L134) | MATLAB®-style state-space model constructor |
| [`ss2ss`](inc/damp/matlab.hpp#L584) | MATLAB® ss2ss(sys, T): the model in the state z = T·x |
| [`ss2zpk`](inc/damp/matlab.hpp#L279) | MATLAB® short alias for SISO to_zpk (state space → zero-pole-gain) |
| [`ssbal`](inc/damp/matlab.hpp#L543) | MATLAB® ssbal: diagonal state balancing of [A B; C 0] |
| [`svd`](inc/damp/matlab.hpp#L685) | MATLAB® short alias for the singular value decomposition |
| [`tf`](inc/damp/matlab.hpp#L98) | MATLAB®-style transfer function constructor (+1 more overload) |
| [`tf2sos`](inc/damp/matlab.hpp#L195) | MATLAB®-style transfer function → second-order sections, from MATLAB®'s z⁻¹ vectors (+1 more overload) |
| [`tf2zpk`](inc/damp/matlab.hpp#L170) | MATLAB® short alias for to_zpk (transfer function → zero-pole-gain) |
| [`thiran`](inc/damp/matlab.hpp#L625) | MATLAB® thiran: fractional-delay all-pass of order N for a delay tau at Ts |
| [`tzero`](inc/damp/matlab.hpp#L614) | MATLAB® tzero(sys): the finite invariant zeros of a model with any number of inputs and outputs |
| [`upsample`](inc/damp/matlab.hpp#L524) | MATLAB® upsample: sys(z) → sys(zᴸ) at Ts / L |
| [`zp2sos`](inc/damp/matlab.hpp#L270) | MATLAB®-style zero-pole-gain → second-order sections, H(z) = k·Π(z − zᵢ)/Π(z − pⱼ) |
| [`zpk`](inc/damp/matlab.hpp#L157) | MATLAB®-style zero-pole-gain model constructor |
| [`zpk2tf`](inc/damp/matlab.hpp#L179) | MATLAB® short alias for ZPK::to_transfer_function |

## Math backends

Internal, compile-time-selected implementations of the `damp::` scalar-math surface (`sin`/`cos`/`sqrt`/`exp`/…), chosen via `damp/config.hpp`. Every backend exposes the same functions, so they're listed once here as files rather than repeated in the tables above. The public dispatcher is [`damp/math/math.hpp`](inc/damp/math/math.hpp).

| File | Role |
| ---- | ---- |
| [`damp/math/math_backend.hpp`](inc/damp/math/math_backend.hpp) | Pluggable runtime math backend selection (freestanding-safe) |
| [`damp/math/std_fallback.hpp`](inc/damp/math/std_fallback.hpp) | Composable std:: (\<cmath\>) base for the hosted math backends |
| [`damp/math/damp_backend.hpp`](inc/damp/math/damp_backend.hpp) | Fast float and double math backend (trig.hpp) over the std:: fallback |
| [`damp/math/series_backend.hpp`](inc/damp/math/series_backend.hpp) | Freestanding runtime math backend: routes scalar math to the constexpr series in constexpr_math.hpp, pulling no hosted headers (no \<cmath\>) |
| [`damp/math/constexpr_math.hpp`](inc/damp/math/constexpr_math.hpp) | Compile-time scalar math for the damp:: dispatch layer |
| [`damp/math/trig.hpp`](inc/damp/math/trig.hpp) | Fast float and double sine, cosine and inverse trig, with Cody–Waite reduction |

## Examples

Runnable programs in `examples/` (31 total). Build with `make` (or `tup --quiet examples`); outputs go to `examples/build/`.

| Example | Description |
| ------- | ----------- |
| [`adrc_sil.cpp`](examples/control/adrc/adrc_sil.cpp) | ADRC vs well-tuned PI-D on a rigid inertia (host SIL + plot) |
| [`adrc_sketch.cpp`](examples/control/adrc/adrc_sketch.cpp) | Position ADRC — flashable sketch (Design Is Deploy) |
| [`cart_pole_sil.cpp`](examples/control/cart_pole/cart_pole_sil.cpp) | Cart-pole LQG — host SIL: the model the design linearized, under the sketch's law |
| [`cart_pole_sketch.cpp`](examples/control/cart_pole/cart_pole_sketch.cpp) | Cart-pole LQG — flashable sketch (Design Is Deploy) |
| [`encoder_velocity_sil.cpp`](examples/estimation/encoder_velocity/encoder_velocity_sil.cpp) | Encoder velocity — host SIL: the sketch's tracker against differencing, a low-pass and Levant's differentiator, on a fine encoder and on hall sensors |
| [`encoder_velocity_sketch.cpp`](examples/estimation/encoder_velocity/encoder_velocity_sketch.cpp) | Encoder velocity — flashable sketch (Design Is Deploy) |
| [`eskf_sil.cpp`](examples/estimation/eskf/eskf_sil.cpp) | MARG attitude ESKF — host SIL: a rotating body with a gyro bias, under the sketch's filter |
| [`eskf_sketch.cpp`](examples/estimation/eskf/eskf_sketch.cpp) | MARG attitude ESKF — flashable sketch (Design Is Deploy) |
| [`example_math_backend.cpp`](examples/example_math_backend.cpp) | Pluggable math backend: a Clarke/Park round trip through MathBackend<float>, checked |
| [`fo_plant_inertia_sil.cpp`](examples/estimation/fo_plant_inertia/fo_plant_inertia_sil.cpp) | Online J and b — host SIL: an axis under the sketch's identification |
| [`fo_plant_inertia_sketch.cpp`](examples/estimation/fo_plant_inertia/fo_plant_inertia_sketch.cpp) | Online J and b — flashable sketch (Design Is Deploy) |
| [`foc_sil.cpp`](examples/motor/foc/foc_sil.cpp) | PMSM FOC current loop — host SIL: the windings at a fixed speed under the sketch's tick, PI against I-P |
| [`foc_sketch.cpp`](examples/motor/foc/foc_sketch.cpp) | PMSM FOC current loop — flashable sketch (Design Is Deploy) |
| [`heater_lqg_sil.cpp`](examples/control/heater_lqg/heater_lqg_sil.cpp) | Heater with dead time — host SIL for the LQG with a disturbance model, the dead time in one sample: the sketch's law on a hotend with the true transport delay, a colder room than assumed, and a fan at 240 s |
| [`heater_lqg_sketch.cpp`](examples/control/heater_lqg/heater_lqg_sketch.cpp) | Heater with dead time — LQG with a disturbance model, the dead time in one sample, flashable sketch |
| [`heater_mpc_sil.cpp`](examples/control/heater_mpc/heater_mpc_sil.cpp) | Heater with dead time — host SIL: the delay-aware MPC vs the same MPC without the delay |
| [`heater_mpc_sketch.cpp`](examples/control/heater_mpc/heater_mpc_sketch.cpp) | Heater with dead time — MPC with a disturbance model, flashable sketch (Design Is Deploy) |
| [`ins_navigator_sil.cpp`](examples/estimation/ins_navigator/ins_navigator_sil.cpp) | 15-state INS navigator — host SIL: a vehicle with a biased IMU, under the sketch's navigator |
| [`ins_navigator_sketch.cpp`](examples/estimation/ins_navigator/ins_navigator_sketch.cpp) | 15-state INS navigator — flashable sketch (Design Is Deploy) |
| [`lpf_sil.cpp`](examples/control/lpf/lpf_sil.cpp) | Low-pass filter — host check of the deployed float filters: −3 dB at fc on both, the first order's step |
| [`lpf_sketch.cpp`](examples/control/lpf/lpf_sketch.cpp) | Low-pass filter — flashable sketch |
| [`lqi_sil.cpp`](examples/control/lqi/lqi_sil.cpp) | Position LQI — host SIL: the sketch's law, its force limit in the design, against the same LQI clamped outside it |
| [`lqi_sketch.cpp`](examples/control/lqi/lqi_sketch.cpp) | Position LQI with a force limit — flashable sketch |
| [`pendulum_sil.cpp`](examples/control/pendulum/pendulum_sil.cpp) | Pendulum LQR — host SIL: the model the designs linearized, under the sketch's law, upright and held at 0.5 rad |
| [`pendulum_sketch.cpp`](examples/control/pendulum/pendulum_sketch.cpp) | Pendulum LQR — flashable sketch (Design Is Deploy): the law redesigned at start-up for the angle it holds |
| [`pid_sil.cpp`](examples/control/pid/pid_sil.cpp) | Motor speed PI — host SIL: the FOPDT the design tuned, under the sketch's law |
| [`pid_sketch.cpp`](examples/control/pid/pid_sketch.cpp) | Motor speed PI — flashable sketch (Design Is Deploy) |
| [`reaction_wheel_sil.cpp`](examples/control/reaction_wheel/reaction_wheel_sil.cpp) | Reaction-wheel gallery — host SIL: every law balances the body through a push and a payload |
| [`reaction_wheel_sketch.cpp`](examples/control/reaction_wheel/reaction_wheel_sketch.cpp) | Reaction-wheel cascade PI — flashable sketch (Design Is Deploy) |
| [`workflow_end_to_end_sil.cpp`](examples/control/workflow_end_to_end/workflow_end_to_end_sil.cpp) | Linearize → LQGI → deploy — host SIL: the loop's margins, then the model under the sketch's law |
| [`workflow_end_to_end_sketch.cpp`](examples/control/workflow_end_to_end/workflow_end_to_end_sketch.cpp) | Linearize → LQGI → deploy — flashable sketch (Design Is Deploy) |
