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
| [`AnalyticDynamics`](inc/damp/concepts.hpp#L347) | Dynamics that provide their own Jacobians: f.jacobian(x, u) → DynamicsJacobian |
| [`AnalyticMeasurement`](inc/damp/concepts.hpp#L373) | A Measurement that provides its own Jacobians: h.jacobian(x, u) → MeasurementJacobian |
| [`Clamped`](inc/damp/backend.hpp#L412) | A value clamped to an interval and the end it was clamped to (damp::clamp_with_side) |
| [`ClampSide`](inc/damp/backend.hpp#L392) | The end of an interval a clamp took a value to (damp::clamp_with_side): none, the lower end (the value came up to lo), or the upper end (it came down to hi). Its value is the side's sign: lower −1, upper +1 |
| [`Dynamics`](inc/damp/concepts.hpp#L309) | Continuous-time nonlinear dynamics ẋ = f(x, u): a callable returning ẋ as a ColVec<NX, T> |
| [`DynamicsJacobian`](inc/damp/concepts.hpp#L328) | Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u) |
| [`FeedbackLaw`](inc/damp/concepts.hpp#L226) | An LQ or MPC law that holds outputs at y_ref: control(y_ref), step(y_ref, m), and track(u, y_ref, m) in place of step while another source drives the plant (u the input applied) |
| [`FeedbackRuntime`](inc/damp/concepts.hpp#L210) | Shared lifecycle of an LQ or MPC runtime: measurement, time update, applied input |
| [`HoldsLimits`](inc/damp/concepts.hpp#L119) | A law whose run-time limits are read with limits() and set with set_limits(lim) |
| [`Measurement`](inc/damp/concepts.hpp#L322) | Nonlinear measurement y = h(x, u): a callable returning y as a ColVec<NY, T> |
| [`MeasurementJacobian`](inc/damp/concepts.hpp#L335) | Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u) |
| [`optional`](inc/damp/backend.hpp#L191) | The optional of a toolchain with no C++ standard headers (ETL_NO_STL) |
| [`ParameterEstimator`](inc/damp/concepts.hpp#L273) | Online grey-box parameter estimator: physical parameters + gating |
| [`PatternMeasurement`](inc/damp/concepts.hpp#L367) | A Measurement whose jacobian(x, u) returns C = ∂h/∂x as an NY × NX PatternMatrix: zeros and ones known at compile time, the other entries computed at (x, u) |
| [`ReadsLimits`](inc/damp/concepts.hpp#L108) | A law whose limits are read with limits(): every law's, a `constexpr` design's Law<kRes, T>'s too, whose limits are constants of the type |
| [`RecursiveEstimator`](inc/damp/concepts.hpp#L191) | The recursive filter contract: KalmanFilter's surface |
| [`ReportsCommand`](inc/damp/concepts.hpp#L135) | A law that reports the command its last tick returned: last_command() |
| [`ReportsUpdateStatus`](inc/damp/concepts.hpp#L166) | An estimator that reports what its last measurement update did: last_status() |
| [`ReportsValidity`](inc/damp/concepts.hpp#L141) | A law that says whether it runs: valid() is false when it was built from a design it refuses |
| [`ResetsEstimate`](inc/damp/concepts.hpp#L173) | An estimator restarted from an estimate and its covariance: reset(x0, P0), the covariance checked as at construction (valid() false until one that is a covariance) |
| [`SignalSource`](inc/damp/concepts.hpp#L258) | Self-clocked signal source: u = step(), finished when done() |
| [`SisoController`](inc/damp/concepts.hpp#L97) | Scalar output-feedback controller: u = step(r, y), fixed rate |
| [`SisoLaw`](inc/damp/concepts.hpp#L157) | The whole SISO runtime contract: a SisoController that reads its limits, tracks, reports its command, and says whether it runs |
| [`SisoTracking`](inc/damp/concepts.hpp#L131) | A SISO law that hands over without a bump: track(u, r, y) in place of step(r, y) while another source drives the plant, u the input it applies |
| [`StateEstimator`](inc/damp/concepts.hpp#L245) | State estimator: x̂ = step(y, u) — the fused per-tick form |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`array_as`](inc/damp/backend.hpp#L483) | Element-wise static_cast of a damp::array to scalar type U (precision rebind) |
| [`bit_cast`](inc/damp/backend.hpp#L168) | Reinterpret the bits of from as To, usable in constant evaluation (etl::bit_cast is not, without the STL) |
| [`bit_width`](inc/damp/backend.hpp#L174) | Bits needed to represent value, as int like std::bit_width (etl::bit_width returns T) |
| [`clamp`](inc/damp/backend.hpp#L383) | x clamped to [lo, hi], by value: min(max(lo, x), hi) |
| [`clamp_side`](inc/damp/backend.hpp#L406) | The side clamps took x to, read off what they made of it, `v`: upper where v is below x (it came down to an upper end), lower where above, none where they are equal (v is x itself where nothing bound). One comparison of the operands, the rule damp::clamp_with_side reads one clamp's side by and a law a chain of clamps' (detail::SisoCommand::emit_with_side). A NaN gives one of the three, whichever the comparison gave |
| [`clamp_with_side`](inc/damp/backend.hpp#L439) | x clamped to [lo, hi] as damp::clamp clamps it, and the end it was clamped to |
| [`is_constant_evaluated`](inc/damp/backend.hpp#L157) | True during constant evaluation; the builtin needs no header |
| [`max`](inc/damp/backend.hpp#L346) | The larger of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`min`](inc/damp/backend.hpp#L340) | The smaller of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`minmax`](inc/damp/backend.hpp#L452) | Ordered {min, max} pair returned by value (+1 more overload) |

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
| [`MultiTurn`](inc/damp/math/turns.hpp#L180) | An angle over many turns as an int64 count of 2⁻³² turn: exact over ±2³¹ turns |
| [`Quaternion`](inc/damp/math/geometry.hpp#L360) | Unit quaternion rotation (w, x, y, z) (Hamilton product) |
| [`SequenceComponents`](inc/damp/math/transforms.hpp#L515) | Symmetrical (sequence) components of a three-phase phasor set |
| [`SplitReal`](inc/damp/math/split_real.hpp#L47) | A real number split into an exact integer part and a floating-point remainder |
| [`Transform4`](inc/damp/math/geometry.hpp#L783) | 4×4 homogeneous transform (SE(3) interop / DH export) |
| [`TurnPhase`](inc/damp/math/turns.hpp#L110) | An angle on one turn as a uint32 count of 2⁻³² turn, wrapping by overflow |
| [`TurnStep`](inc/damp/math/turns.hpp#L48) | An angle increment as an integer count of 2⁻³² turn, the step TurnPhase and MultiTurn take |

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
| [`ceil`](inc/damp/math/math.hpp#L406) | Ceiling — smallest integer ≥ x |
| [`clarke_park_transform`](inc/damp/math/transforms.hpp#L405) | Fused Clarke-Park transform (abc → dq) |
| [`clarke_transform`](inc/damp/math/transforms.hpp#L278) | Clarke transform (abc → αβ) |
| [`copysign`](inc/damp/math/math.hpp#L533) | Copy sign — magnitude of mag with the sign of sgn_src |
| [`cos`](inc/damp/math/math.hpp#L168) | Cosine |
| [`db2mag`](inc/damp/math/math.hpp#L616) | Decibels to magnitude, 10^(db/20) |
| [`deg2rad`](inc/damp/math/math.hpp#L638) | Degrees to radians, deg·π/180 |
| [`exp`](inc/damp/math/math.hpp#L257) | Exponential function |
| [`finite_non_negative`](inc/damp/math/math.hpp#L575) | True if x is finite and non-negative (x ≥ 0) |
| [`finite_positive`](inc/damp/math/math.hpp#L565) | True if x is finite and strictly greater than zero |
| [`floor`](inc/damp/math/math.hpp#L394) | Floor — largest integer ≤ x |
| [`fmod`](inc/damp/math/math.hpp#L438) | Floating-point remainder, x − y·trunc(x/y) (sign of x), matching std::fmod's truncated-quotient convention |
| [`hypot`](inc/damp/math/math.hpp#L75) | Euclidean distance hypot(x, y) = √(x² + y²), without overflow |
| [`instantaneous_power`](inc/damp/math/transforms.hpp#L497) | Instantaneous active and reactive power from dq quantities (+1 more overload) |
| [`inverse_clarke_transform`](inc/damp/math/transforms.hpp#L309) | Inverse Clarke transform (αβ → abc) |
| [`inverse_park_clarke_transform`](inc/damp/math/transforms.hpp#L424) | Fused inverse Park-Clarke transform (dq → abc) |
| [`inverse_park_transform`](inc/damp/math/transforms.hpp#L383) | Inverse Park transform (dq → αβ) |
| [`inverse_symmetrical_components`](inc/damp/math/transforms.hpp#L572) | Inverse symmetrical-component transform (012 → abc) |
| [`isfinite`](inc/damp/math/math.hpp#L552) | Finiteness test — false for NaN and ±∞ |
| [`log`](inc/damp/math/math.hpp#L275) | Natural logarithm |
| [`log10`](inc/damp/math/math.hpp#L457) | Base-10 logarithm, log10(x) = ln(x) / ln(10) |
| [`mag2db`](inc/damp/math/math.hpp#L602) | Magnitude to decibels, 20·log10(mag) |
| [`nearbyint`](inc/damp/math/math.hpp#L422) | Round to nearest integer; ties to even (IEEE default / `FE_TONEAREST`) |
| [`park_transform`](inc/damp/math/transforms.hpp#L356) | Park transform (αβ → dq) |
| [`pow`](inc/damp/math/math.hpp#L305) | Power function with a real exponent, base^exponent (+1 more overload) |
| [`rad2deg`](inc/damp/math/math.hpp#L627) | Radians to degrees, rad·180/π |
| [`sgn`](inc/damp/math/math.hpp#L474) | Sign function — −1 if val < 0, 1 if val > 0, 0 if val == 0 |
| [`sin`](inc/damp/math/math.hpp#L181) | Sine |
| [`sincos`](inc/damp/math/math.hpp#L199) | Combined sine and cosine, {sin(x), cos(x)} |
| [`sincos_turns`](inc/damp/math/math.hpp#L225) | Sine and cosine of an angle in turns, {sin(2πt), cos(2πt)} (+1 more overload) |
| [`smooth_sign`](inc/damp/math/math.hpp#L521) | Smoothed sign: an odd quintic through ±width, exactly ±1 outside it |
| [`sqrt`](inc/damp/math/complex.hpp#L338) | Compute complex square root (constexpr) (+1 more overload) |
| [`symmetrical_components`](inc/damp/math/transforms.hpp#L543) | Forward symmetrical-component (Fortescue) transform (abc → 012) |
| [`tan`](inc/damp/math/math.hpp#L240) | Tangent |
| [`wrap`](inc/damp/math/math.hpp#L660) | Wrap x into the half-open interval [min, max) (period max − min) |
| [`wrap_pi`](inc/damp/math/math.hpp#L704) | Wrap an angle to [−π, π) |
| [`wrap_two_pi`](inc/damp/math/math.hpp#L722) | Wrap an angle to [0, 2π) |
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
| [`EigenResult`](inc/damp/matrix/eigen.hpp#L45) | Eigenvalue computation result |
| [`FullQR`](inc/damp/matrix/decomposition.hpp#L971) | Result of a full (complete) QR factorization |
| [`GeneralizedEigenResult`](inc/damp/matrix/generalized_eigen.hpp#L63) | Generalized eigenvalues of A − λB: the finite ones, and how many there are |
| [`is_matrix_element`](inc/damp/matrix/matrix_traits.hpp#L39) | True if T may be a Matrix element type |
| [`LDLT`](inc/damp/matrix/decomposition.hpp#L329) | LDLᴴ factors with symmetric pivoting: P·A·Pᵀ = L·D·Lᴴ, D block diagonal with 1×1 and 2×2 blocks |
| [`LowerTriangle`](inc/damp/matrix/views.hpp#L164) | Lower triangular view of a square matrix |
| [`Matrix`](inc/damp/matrix/core.hpp#L479) | Fixed-size, stack-allocated matrix for linear algebra operations |
| [`MatrixLike`](inc/damp/matrix/matrix_traits.hpp#L95) | Concept for any type that provides 2D matrix-like element access |
| [`MatrixLikeOf`](inc/damp/matrix/matrix_traits.hpp#L105) | Concept for a MatrixLike type with specific dimensions |
| [`NullSpace`](inc/damp/matrix/svd.hpp#L658) | Orthonormal basis for the null space (kernel) of a matrix |
| [`PatternEntry`](inc/damp/matrix/pattern_matrix.hpp#L29) | What an entry of a sparsity pattern is known to be at compile time |
| [`PatternMatrix`](inc/damp/matrix/pattern_matrix.hpp#L521) | A matrix on a sparsity pattern: an entry the pattern knows has no storage, and in a product it has no term (a 0) or no multiply (a 1); the other entries are its values |
| [`QRDecomposition`](inc/damp/matrix/decomposition.hpp#L853) | Thin QR factorization A = QR (Householder) |
| [`RowVec`](inc/damp/matrix/rowvec.hpp#L27) | Row vector specialization of Matrix<1, N, T> |
| [`RowView`](inc/damp/matrix/views.hpp#L202) | Non-owning row view of a matrix |
| [`SamePrecision`](inc/damp/matrix/matrix_traits.hpp#L84) | Two matrix element types mix in one operator without rounding: equal, or a real and the complex of its own precision |
| [`SingularValuesResult`](inc/damp/matrix/svd.hpp#L72) | Result of a values-only singular value computation |
| [`SparsityPattern`](inc/damp/matrix/pattern_matrix.hpp#L60) | Which entries of an R × C matrix are exactly 0, exactly 1, or known only at run time |
| [`SVDResult`](inc/damp/matrix/svd.hpp#L48) | Result of a full singular value decomposition A = U·Σ·Vᴴ |
| [`SymmetricEigenResult`](inc/damp/matrix/eigen.hpp#L1430) | Eigenvalues and eigenvectors of a symmetric (Hermitian) matrix: A = V·diag(λ)·Vᴴ |
| [`SymmetricEigenvaluesResult`](inc/damp/matrix/eigen.hpp#L1452) | Eigenvalues of a symmetric (Hermitian) matrix, without the eigenvectors |
| [`TransposeView`](inc/damp/matrix/views.hpp#L455) | Non-owning transpose view of a matrix (zero-copy) |
| [`UpperTriangle`](inc/damp/matrix/views.hpp#L123) | Upper triangular view of a square matrix |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`all_of`](inc/damp/matrix/core.hpp#L1751) | Whether p holds for every entry of `A`: the matrix counterpart of std::all_of |
| [`any_of`](inc/damp/matrix/core.hpp#L1775) | Whether p holds for some entry of `A`: the matrix counterpart of std::any_of |
| [`backward_substitute_transpose`](inc/damp/matrix/solve.hpp#L80) | Backward substitution for Lᴴx = b (Lᵀx = b for real T) |
| [`blkdiag`](inc/damp/matrix/concat.hpp#L133) | Block-diagonal assembly of MatrixLike arguments |
| [`cholesky`](inc/damp/matrix/decomposition.hpp#L170) | Cholesky decomposition for positive-definite matrices |
| [`cholesky_solve`](inc/damp/matrix/solve.hpp#L315) | Solve AX = B via Cholesky (A = LLᴴ) |
| [`compute_eigenvalues`](inc/damp/matrix/eigen.hpp#L1388) | Compute the eigenvalues (and Schur vectors) of a real square matrix |
| [`cos`](inc/damp/matrix/functions.hpp#L1352) | Matrix cosine via scaling and double-angle reconstruction |
| [`cosh`](inc/damp/matrix/functions.hpp#L1386) | Matrix hyperbolic cosine cosh(A) = (exp(A) + exp(−A))/2 |
| [`default_tol`](inc/damp/matrix/matrix_traits.hpp#L122) | Type-appropriate default tolerance for floating-point comparisons. float  ~7 decimal digits  → 1e-6 double ~15 decimal digits → 1e-12 |
| [`det`](inc/damp/matrix/functions.hpp#L173) | Matrix determinant det(A) |
| [`diag`](inc/damp/matrix/concat.hpp#L53) | Square diagonal matrix from scalars: diag(10.0, 0.1, 100.0, 10.0) (+4 more overloads) |
| [`eps`](inc/damp/matrix/matrix_traits.hpp#L112) | Machine epsilon of T's real scalar (MATLAB® eps). Scale it by problem size and magnitude to build a relative tolerance |
| [`expm`](inc/damp/matrix/functions.hpp#L697) | Matrix exponential by scaling and squaring (Al-Mohy & Higham 2009) |
| [`forward_substitute`](inc/damp/matrix/solve.hpp#L52) | Forward substitution for Lx = b |
| [`full_qr`](inc/damp/matrix/decomposition.hpp#L996) | Full QR factorization via Householder reflections (real or complex T) |
| [`generalized_eigenvalues`](inc/damp/matrix/generalized_eigen.hpp#L907) | Generalized eigenvalues of the real pencil A − λB: the λ with det(A − λB) = 0 |
| [`hcat`](inc/damp/matrix/concat.hpp#L157) | Horizontal concatenation (same row count) |
| [`infinity_norm`](inc/damp/matrix/functions.hpp#L39) | Infinity norm ‖A‖∞: maximum absolute row sum |
| [`inverse`](inc/damp/matrix/solve.hpp#L500) | Inverse A⁻¹ of a square matrix, by mat::solve(A, I) |
| [`is_symmetric_or_hermitian`](inc/damp/matrix/decomposition.hpp#L126) | True if A equals its transpose (real) or conjugate transpose (complex) |
| [`ldlt`](inc/damp/matrix/decomposition.hpp#L643) | Symmetric indefinite LDLᴴ with rook pivoting: P·A·Pᵀ = L·D·Lᴴ, D block diagonal (1×1 and 2×2) |
| [`ldlt_solve`](inc/damp/matrix/solve.hpp#L336) | Solve AX = B via pivoted LDLᴴ (P·A·Pᵀ = L·D·Lᴴ, symmetric indefinite) |
| [`log`](inc/damp/matrix/functions.hpp#L1029) | Principal matrix logarithm via inverse scaling and squaring |
| [`lu_decomposition`](inc/damp/matrix/decomposition.hpp#L698) | LU decomposition with partial pivoting |
| [`lu_solve`](inc/damp/matrix/solve.hpp#L442) | Solve AX = B via LU with partial pivoting |
| [`null_space`](inc/damp/matrix/svd.hpp#L706) | Orthonormal basis for the null space {x : A·x = 0} via SVD |
| [`null_space_from_svd`](inc/damp/matrix/svd.hpp#L678) | Orthonormal basis for the null space of a matrix from a precomputed SVD result of it: as null_space(A), for a caller that reads the same SVD for more (the pseudoinverse) |
| [`one_norm`](inc/damp/matrix/functions.hpp#L68) | One-norm ‖A‖₁: maximum absolute column sum |
| [`pow`](inc/damp/matrix/functions.hpp#L1132) | Integer matrix power via binary exponentiation (+1 more overload) |
| [`pseudo_inverse`](inc/damp/matrix/svd.hpp#L649) | Moore–Penrose pseudoinverse A⁺ via SVD |
| [`pseudo_inverse_from_svd`](inc/damp/matrix/svd.hpp#L604) | Moore–Penrose pseudoinverse A⁺ from a precomputed SVD result of A: as pseudo_inverse(A), for a caller that reads the same SVD for more (the rank, the null space) |
| [`qr_decompose`](inc/damp/matrix/decomposition.hpp#L900) | Thin QR via Householder reflections |
| [`quadratic_form`](inc/damp/matrix/core.hpp#L1548) | Symmetric congruence (quadratic) form  S = M X Mᵀ (+1 more overload) |
| [`quadratic_form_in_place`](inc/damp/matrix/pattern_matrix.hpp#L720) | S ← F S Fᵀ in place, for a symmetric S: every multiply the pattern can skip, skipped |
| [`rank`](inc/damp/matrix/functions.hpp#L235) | Numerical rank: the number of singular values above rel_tol·σₘₐₓ |
| [`rank_from_svd`](inc/damp/matrix/svd.hpp#L589) | Numerical rank from a precomputed SVD result |
| [`scale_by_pow2`](inc/damp/matrix/core.hpp#L443) | Multiply x by 2^exp (+1 more overload) |
| [`sin`](inc/damp/matrix/functions.hpp#L1335) | Matrix sine via scaling and double-angle reconstruction |
| [`sincos`](inc/damp/matrix/functions.hpp#L1319) | Compute sin(A) and cos(A) together via scaling and double-angle reconstruction |
| [`singular_values`](inc/damp/matrix/svd.hpp#L538) | Singular values of a matrix without forming the singular vectors U and V |
| [`sinh`](inc/damp/matrix/functions.hpp#L1370) | Matrix hyperbolic sine sinh(A) = (exp(A) − exp(−A))/2 |
| [`solve`](inc/damp/matrix/solve.hpp#L470) | Solve AX = B — Cholesky when Hermitian, else LU (+2 more overloads) |
| [`sqrt`](inc/damp/matrix/functions.hpp#L983) | Principal matrix square root by the real Schur method |
| [`svd`](inc/damp/matrix/svd.hpp#L566) | Full singular value decomposition A = U·Σ·Vᴴ (one-sided Jacobi) |
| [`symmetric_eigen`](inc/damp/matrix/eigen.hpp#L1637) | Eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix |
| [`symmetric_eigenvalues`](inc/damp/matrix/eigen.hpp#L1654) | Eigenvalues of a symmetric (Hermitian) matrix, ascending, without the eigenvectors |
| [`symmetric_product`](inc/damp/matrix/core.hpp#L1579) | A·B where the product is known to be symmetric: its lower triangle, mirrored |
| [`times_transpose`](inc/damp/matrix/pattern_matrix.hpp#L696) | A dense matrix times Hᵀ for a sparse H: A Hᵀ |
| [`transform`](inc/damp/matrix/core.hpp#L1727) | Apply f to every entry, B(i, j) = f(A(i, j)): the matrix counterpart of std::transform |
| [`two_norm`](inc/damp/matrix/functions.hpp#L105) | Spectral norm ‖A‖₂ = σₘₐₓ(A) |
| [`vcat`](inc/damp/matrix/concat.hpp#L180) | Vertical concatenation (same column count) |

## LTI systems (SS / TF / ZPK / discretize)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`DiscretizationMethod`](inc/damp/systems/discretization.hpp#L33) | Discretization methods for continuous-time state-space systems |
| [`DiscretizationResult`](inc/damp/systems/discretization.hpp#L56) | A discretized or resampled model with its success / status, read like an optional |
| [`FrictionParams`](inc/damp/systems/friction.hpp#L51) | Sets the parameters of a friction model, shared by stribeck_force and LuGre |
| [`InputDelay`](inc/damp/systems/discretization.hpp#L584) | Models an actuator transport delay of θ seconds between issuing a command and the plant receiving it, using N delay states per input (0 ≤ θ ≤ N·Ts) |
| [`LuGre`](inc/damp/systems/friction.hpp#L170) | Runs the LuGre friction model, which covers presliding and breakaway as well as steady sliding |
| [`OperatingPoint`](inc/damp/systems/operating_point.hpp#L78) | Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about |
| [`OutputDelay`](inc/damp/systems/discretization.hpp#L621) | Models a measurement transport delay of θ seconds using N delay states per output (0 ≤ θ ≤ N·Ts), so the reading arriving at sample k is y(t_k − θ) |
| [`PolyRootsResult`](inc/damp/systems/zpk.hpp#L92) | Roots of a real polynomial given highest power first |
| [`SsFeed`](inc/damp/systems/state_space.hpp#L741) | One term of a linear output mix: k · y_iy |
| [`StaircaseFormResult`](inc/damp/systems/realization.hpp#L659) | A model in staircase coordinates, the orthogonal transform that took it there, and its rank |
| [`StateScaling`](inc/damp/systems/realization.hpp#L43) | A model in balanced state coordinates, and the diagonal scaling that took it there |
| [`StateSpace`](inc/damp/systems/state_space.hpp#L158) | State-space representation for linear time-invariant systems (discrete or continuous) |
| [`StateSpaceZPKResult`](inc/damp/systems/zpk.hpp#L647) | SISO state-space → ZPK conversion result with runtime zero count |
| [`StateTransformResult`](inc/damp/systems/realization.hpp#L129) | A model in new state coordinates z = transform·x, and the transform that took it there |
| [`TransferFunction`](inc/damp/systems/transfer_function.hpp#L132) | SISO polynomial transfer function G(s) = num(s)/den(s) |
| [`TransmissionZerosResult`](inc/damp/systems/zeros.hpp#L57) | The finite invariant zeros of a state-space model and their count |
| [`ZPK`](inc/damp/systems/zpk.hpp#L184) | Zero-pole-gain (ZPK) representation of a SISO LTI system |
| [`ZPKResult`](inc/damp/systems/zpk.hpp#L410) | Result of converting a transfer function to zero-pole-gain form |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`balance_states`](inc/damp/systems/realization.hpp#L87) | Balance a model by a diagonal state scaling, so A, B, and C have comparable magnitudes |
| [`companion_form`](inc/damp/systems/realization.hpp#L626) | Companion form of a SISO model, MATLAB®'s canon(sys, 'companion'): B = e₁, −α in A's last column |
| [`controllability_staircase`](inc/damp/systems/realization.hpp#L805) | Controllability staircase form: the controllable part split off by an orthogonal transform |
| [`controllable_canonical_form`](inc/damp/systems/realization.hpp#L528) | Controllable canonical form of a SISO model: ones on A's superdiagonal, −α in its last row, B = eₙ |
| [`discretize`](inc/damp/systems/discretization.hpp#L340) | Discretize a continuous-time state-space system (+3 more overloads) |
| [`eval_frf`](inc/damp/systems/state_space.hpp#L286) | Evaluate frequency response of a state-space system |
| [`feedback`](inc/damp/systems/state_space.hpp#L444) | Negative feedback: y = sys1(u − sys2(y)) (+1 more overload) |
| [`feedback_read`](inc/damp/systems/state_space.hpp#L924) | Unity (or weighted) negative feedback around G_loop, read G_out |
| [`fractional_delay`](inc/damp/systems/discretization.hpp#L522) | Fractional-delay all-pass filter of order N (Thiran): z⁻ᴰ for a real D = delay / Ts |
| [`lft`](inc/damp/systems/state_space.hpp#L558) | Lower linear fractional transformation: K closes the loop from P's last outputs to its last inputs |
| [`minreal_zpk`](inc/damp/systems/zpk.hpp#L846) | Cancels the matching pole-zero pairs of a zero-pole-gain model |
| [`mix`](inc/damp/systems/state_space.hpp#L806) | Fold plant outputs into one input: v = g u + Σ kᵢ yᵢ (+1 more overload) |
| [`mix_outputs`](inc/damp/systems/state_space.hpp#L883) | Linear combination of outputs: y = Σ αⱼ yⱼ |
| [`modal_form`](inc/damp/systems/realization.hpp#L291) | Real modal canonical form: A block diagonal, one block per mode |
| [`observability_staircase`](inc/damp/systems/realization.hpp#L864) | Observability staircase form: the observable part split off by an orthogonal transform |
| [`observable_canonical_form`](inc/damp/systems/realization.hpp#L578) | Observable canonical form of a SISO model: ones on A's subdiagonal, −α in its last column, C = eₙᵀ |
| [`parallel`](inc/damp/systems/state_space.hpp#L377) | Parallel connection (shared input, summed outputs) |
| [`poly_roots`](inc/damp/systems/zpk.hpp#L114) | Compute roots of a real polynomial given highest power first |
| [`resample`](inc/damp/systems/discretization.hpp#L411) | Resample a ZOH-discrete model to a new sample time |
| [`select`](inc/damp/systems/state_space.hpp#L765) | SISO channel slice y_iy / u_iu |
| [`series`](inc/damp/systems/state_space.hpp#L321) | Series connection: sys2 follows sys1 (u → sys1 → sys2 → y) |
| [`similarity_transform`](inc/damp/systems/realization.hpp#L380) | Change the state basis to z = T·x: (T·A·T⁻¹, T·B, C·T⁻¹, D), and T·G for the noise input |
| [`ss2tf`](inc/damp/systems/zpk.hpp#L790) | MATLAB®-style alias for SISO to_transfer_function |
| [`ss_gain`](inc/damp/systems/state_space.hpp#L752) | Static gain y = k u (no states) |
| [`stribeck_force`](inc/damp/systems/friction.hpp#L109) | Steady sliding friction at speed v: g(v)·sign(v) + Fv·v |
| [`stribeck_level`](inc/damp/systems/friction.hpp#L94) | Stribeck level g(v) = Fc + (Fs − Fc)·e^{−(v/vs)²}: the sliding friction magnitude at speed v |
| [`subtract`](inc/damp/systems/state_space.hpp#L639) | Differencing connection: outputs y = y₁ − y₂ |
| [`to_transfer_function`](inc/damp/systems/zpk.hpp#L760) | SISO state-space → transfer function, size NX+1 / NX+1 |
| [`to_zpk`](inc/damp/systems/zpk.hpp#L447) | Convert a SISO transfer function to zero-pole-gain form (+1 more overload) |
| [`transmission_zeros`](inc/damp/systems/zeros.hpp#L400) | The finite invariant zeros of a state-space model with any number of inputs and outputs |
| [`upsample`](inc/damp/systems/discretization.hpp#L471) | Upsample a discrete model by an integer factor: sys(z) → sys(zᴸ) at Ts / L |

> **Design-time — not for the PWM interrupt**

## Design-time synthesis (not PWM-rate)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`ActiveSetResult`](inc/damp/design/qp_types.hpp#L134) | Result of an active-set QP solve that hands back its active set, not a multiplier per row |
| [`ActuatorLimits`](inc/damp/design/actuator_limits.hpp#L60) | Bounds the command u, per input |
| [`ActuatorRateLimits`](inc/damp/design/actuator_limits.hpp#L111) | Bounds how fast the command moves, per input, in the input's units per second |
| [`ADRCResult`](inc/damp/controllers/adrc.hpp#L107) | Holds an ADRC design deployed at a sample period: the bandwidths, the PD gains, the ESO's matrices, the limits the law starts with, and Ts |
| [`AMIGO`](inc/damp/design/pid_design.hpp#L175) | Tunes a robust PI (M_s ≈ 1.4) by Åström and Hägglund's AMIGO rule, on an FOPDT or on a relay test's ultimate point and static gain |
| [`AntiWindup`](inc/damp/design/anti_windup.hpp#L57) | Sets how fast a PID's integral term or a PR's resonant terms unwind after a clamp, and bounds them |
| [`BalancedRealizationResult`](inc/damp/design/model_reduction.hpp#L79) | Holds a balanced realization: the model, its Hankel singular values, and the transform |
| [`BalancedReductionResult`](inc/damp/design/model_reduction.hpp#L105) | Holds a reduced-order model from balanced truncation or residualization, and its error bound |
| [`ClosedLoopModel`](inc/damp/design/close_loop.hpp#L122) | Holds a closed inner loop as the plant of an outer design: a discrete model from the driven inner references to the outputs the outer law reads |
| [`CommandProjectionResult`](inc/damp/controllers/action_governor.hpp#L89) | Holds a projected command, whether it was changed, and how the projection ended |
| [`CustomDisturbance`](inc/damp/design/disturbance.hpp#L303) | Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements) (+1 more overload) |
| [`DareMethod`](inc/damp/design/riccati.hpp#L1117) | DARE solver selection for dare() |
| [`DerivativeFilter`](inc/damp/design/pid_design.hpp#L251) | Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s) |
| [`DesignStatus`](inc/damp/design/status.hpp#L34) | Why a design failed, one value per cause class (not per code branch) |
| [`DisturbanceLimits`](inc/damp/design/actuator_limits.hpp#L145) | Bounds the disturbance estimate d̂, per disturbance state, in d's units |
| [`DisturbanceModel`](inc/damp/design/disturbance.hpp#L548) | A disturbance model with states: InputDisturbance, OutputDisturbance, PlantDisturbance, or CustomDisturbance (every one but Absent) |
| [`DisturbanceModelFor`](inc/damp/design/disturbance.hpp#L564) | A disturbance model on a plant of NX states and NY outputs in T: a CustomDisturbance of those sizes and scalar, or one that takes the plant's own |
| [`DrivenReferences`](inc/damp/design/close_loop.hpp#L49) | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}` |
| [`ESCResult`](inc/damp/controllers/esc.hpp#L177) | Holds an extremum-seeking design: the gains, the direction and demodulation phase, the initial operating point, the limits, and the Ts the runtime starts from |
| [`FixedInputs`](inc/damp/design/trim.hpp#L84) | Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}` (+1 more overload) |
| [`FixedStates`](inc/damp/design/trim.hpp#L51) | Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}` (+1 more overload) |
| [`FOPDT`](inc/damp/design/pid_design.hpp#L83) | Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and SIMC and AMIGO tune |
| [`InitialEstimate`](inc/damp/design/options.hpp#L121) | Starts a recursive estimator from the estimate given, one entry per state or parameter |
| [`InnerTicks`](inc/damp/design/close_loop.hpp#L98) | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}` |
| [`InputDisturbance`](inc/damp/design/disturbance.hpp#L125) | Models an unmeasured load or actuator bias on each input as a random-walk state added to u (B_d = B, C_d = D) (+1 more overload) |
| [`InvariantSetResult`](inc/damp/design/invariant_set.hpp#L41) | Holds the polytope G x ≤ h that `design::maximal_invariant_set` computed, and its status |
| [`JacobianStep`](inc/damp/design/linearization.hpp#L66) | Sets the relative perturbation step for central-difference Jacobians in `design::linearize` and `design::trim`: hᵢ = ε·max(\|pᵢ\|, 1) |
| [`JordanBlock`](inc/damp/design/poles.hpp#L89) | Specifies a closed-loop eigenvalue and the length of the Jordan chain placed at it |
| [`JordanObjective`](inc/damp/design/poles.hpp#L107) | Sets what a placement with several inputs optimizes with its free eigenvectors (JordanPoles) |
| [`JordanPoles`](inc/damp/design/poles.hpp#L152) | Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective |
| [`LeadLagResult`](inc/damp/controllers/lead_lag.hpp#L171) | Holds a lead-lag design deployed at a sample period: its sections in series, the limits the law starts with, and Ts |
| [`LinearizationResult`](inc/damp/design/linearization.hpp#L381) | Result of nonlinear operating-point linearization: Jacobians A, B, C, D, operating point, drift ẋ = f(x_op, u_op), and status |
| [`LinearizedModel`](inc/damp/design/plant_model.hpp#L51) | A model linearized about a point: its StateSpace from to_state_space(), the point as operating_point (an OperatingPoint{.x, .u, .y}), whether the model rests there as at_rest(), and success and status, as design::linearize's LinearizationResult has them |
| [`LoopShape`](inc/damp/design/pid_design.hpp#L204) | Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin |
| [`LQRCost`](inc/damp/design/lqr_cost.hpp#L47) | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant |
| [`LQRResult`](inc/damp/design/riccati.hpp#L1595) | The bare LQR gain [K, S, e]: what matlab::lqr, dlqr, and lqry return |
| [`MeasuredDisturbance`](inc/damp/design/disturbance.hpp#L404) | Feeds forward an input you measure but don't command, such as a load torque, a feed rate ,        or the ambient temperature, read each tick |
| [`MeasuredOutputs`](inc/damp/design/close_loop.hpp#L76) | Selects the plant outputs that the outer law reads, as in `MeasuredOutputs{1}` |
| [`MinimalRealizationResult`](inc/damp/design/minreal.hpp#L88) | Holds a minimal realization: the reduced model, its order, and the number of states removed |
| [`ModelReductionMethod`](inc/damp/design/model_reduction.hpp#L63) | Selects how a reduction eliminates states: drop them, or hold them at their steady state |
| [`MPCResult`](inc/damp/controllers/mpc_types.hpp#L643) | An MPC design: the condensed QP, the estimator when there is one, the steady-state target the runtime poses the QP about, and the limits the law starts with; consumed by damp::MPC |
| [`OptionOf`](inc/damp/design/options.hpp#L137) | An option of the kind `Kind`: a type that names it, `using option_kind = Kind;` |
| [`OutputDisturbance`](inc/damp/design/disturbance.hpp#L181) | Models an unmeasured additive offset on each measurement as a random-walk state added to y (B_d = 0, C_d = I) (+1 more overload) |
| [`OutputInverse`](inc/damp/design/model_inverse.hpp#L1608) | Runs a stable inverse of a model: the state and the input that make its outputs follow a reference over a preview |
| [`OutputInverseResult`](inc/damp/design/model_inverse.hpp#L389) | Holds the stable inverse of a discrete model over a preview of NP output samples |
| [`Parallel`](inc/damp/design/pid_design.hpp#L120) | Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule |
| [`PIDResult`](inc/damp/controllers/pid.hpp#L495) | Holds a PID design deployed at a sample period: the continuous gains, the limits the law starts with, and Ts |
| [`PlaceResult`](inc/damp/design/pole_placement.hpp#L89) | Pole-placement design result: the gain K, the achieved closed-loop poles e, and Ts |
| [`PlantDisturbance`](inc/damp/design/disturbance.hpp#L235) | Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H (+1 more overload) |
| [`PlantModel`](inc/damp/design/plant_model.hpp#L64) | The plant of a design on a linear model: a StateSpace, whose point is given as an OperatingPoint option (zero without one), or a LinearizedModel, which carries its own |
| [`PolePlacement`](inc/damp/design/pid_design.hpp#L226) | Places the closed-loop poles of a first- or second-order plant in closed form: a pair s² + 2ζω·s + ω² and, with ωᵢ > 0, the integrator's pole at −ωᵢ |
| [`Poles`](inc/damp/design/poles.hpp#L64) | Places the closed-loop poles, in place of an LQ cost or a PID tuning rule |
| [`PRResult`](inc/damp/controllers/pr.hpp#L257) | Holds a proportional-resonant design deployed at a sample period: the gains, the harmonics it resonates at, the limits the law starts with, and Ts |
| [`QPIterations`](inc/damp/design/qp_types.hpp#L235) | Caps the number of QP solver iterations per tick |
| [`QPResult`](inc/damp/design/qp_types.hpp#L105) | Holds the answer of a QP solve: the minimizer, the multipliers, the cost, and how it ended |
| [`QPStatus`](inc/damp/design/qp_types.hpp#L58) | Says how a QP solve ended, or that a tick had no solve to run (Refused) |
| [`RepetitiveResult`](inc/damp/controllers/repetitive.hpp#L156) | Holds a repetitive controller's design: its configuration and its status |
| [`RestTolerance`](inc/damp/design/linearization.hpp#L114) | Widens what a design accepts as rest: the drift \|ẋᵢ\| allowed per state, and the error allowed per output from 0 or from a trim's target |
| [`SetpointWeights`](inc/damp/design/pid_design.hpp#L270) | Weights the setpoint in a 2-DOF PID's proportional and derivative terms, u = Kp(b·r − y) + I + K_d·d/dt(c·r − y) |
| [`SIMC`](inc/damp/design/pid_design.hpp#L163) | Tunes a PID on an FOPDT model using Skogestad's SIMC rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)) |
| [`SMCResult`](inc/damp/controllers/smc.hpp#L96) | Holds a sliding-mode design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| [`SmithPredictorResult`](inc/damp/controllers/smith_predictor.hpp#L107) | Holds a Smith predictor design: the primary PID at Ts, the discretized first-order plant model, and the input delay |
| [`Softness`](inc/damp/design/state_limits.hpp#L58) | Sets how readily each end of an OutputLimits or a StateLimits gives way |
| [`Standard`](inc/damp/design/pid_design.hpp#L139) | Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d |
| [`StateDerivative`](inc/damp/design/trim.hpp#L121) | Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0) |
| [`StateFeedbackLimits`](inc/damp/design/actuator_limits.hpp#L170) | Runtime limits for a state-feedback controller (command, command rate, integrators, outer-state demand, and disturbance estimate) in physical units |
| [`StateFeedbackResult`](inc/damp/controllers/state_feedback_types.hpp#L578) | A state-feedback design: the gain, and the parts the law's options add |
| [`StateFeedforward`](inc/damp/design/model_inverse.hpp#L1368) | Runs a plant-inversion feedforward: the input that moves the model from one state reference to the next |
| [`StateFeedforwardResult`](inc/damp/design/model_inverse.hpp#L137) | Holds the plant-inversion feedforward of a discrete model: the maps B⁺ and B⁺(A − I) that give the input u from a state reference |
| [`StateLimits`](inc/damp/design/state_limits.hpp#L103) | Bounds the listed states over an MPC's horizon or an MHE's window, soft by default |
| [`StateSpaceResult`](inc/damp/design/model_result.hpp#L60) | Holds a designed state-space model and the status of its design |
| [`STSMCResult`](inc/damp/controllers/stsmc.hpp#L115) | Holds a super-twisting design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| [`TargetPoint`](inc/damp/design/model_inverse.hpp#L1543) | Holds one point of a reference trajectory, a state and the input at it, as `OutputInverse::step` returns it |
| [`TrackedOutputs`](inc/damp/design/tracked_outputs.hpp#L54) | Gives a law a y_ref without integral action or a disturbance model, or picks which outputs y_ref covers (+1 more overload) |
| [`TransferFunctionResult`](inc/damp/design/model_result.hpp#L35) | Holds a designed transfer function and the status of its design |
| [`TrimResult`](inc/damp/design/trim.hpp#L139) | Result of `design::trim`: the operating point it reached, iteration count, and status |
| [`TwoSidedRows`](inc/damp/design/qp_types.hpp#L183) | The constraint rows of a QP with two-sided limits, l ≤ A·z ≤ u, each side with its own softness on the last variable |
| [`Ultimate`](inc/damp/design/pid_design.hpp#L102) | Specifies a relay test's ultimate point, the gain K_u and period T_u at which the loop oscillates, and the plant's static gain K |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`adrc`](inc/damp/controllers/adrc.hpp#L315) | Designs a linear ADRC law from controller and observer bandwidths and the plant gain, deployed at Ts |
| [`balanced_norm`](inc/damp/design/stability.hpp#L37) | ‖D⁻¹·A_cl·D‖_F, D the scaling of mat::detail::balance_exponents: the scale of the roundoff of A_cl's poles, in no unit of the states' |
| [`balanced_realization`](inc/damp/design/model_reduction.hpp#L496) | Transforms a stable model to balanced coordinates, its states in order of their Hankel singular values |
| [`balanced_reduction`](inc/damp/design/model_reduction.hpp#L616) | Reduces a stable model to `NR` balanced states |
| [`care`](inc/damp/design/riccati.hpp#L1376) | Solve the Continuous-time Algebraic Riccati Equation (CARE): a math tool, X and no gain |
| [`cbf_relative_degree_1`](inc/damp/controllers/action_governor.hpp#L240) | Builds the inequality on the command that keeps a system in its safe set |
| [`checked_status`](inc/damp/design/status.hpp#L92) | The status of a design whose checks are its sample time and its parameters: invalid_sample_time when the sample time fails, else invalid_parameter when a parameter does, else ok |
| [`close_loop`](inc/damp/design/close_loop.hpp#L473) | Closes a designed inner controller around its plant to form a discrete plant model for outer-loop design |
| [`closed_loop_poles`](inc/damp/design/stability.hpp#L601) | Compute closed-loop poles (eigenvalues) with state feedback |
| [`controllability_gramian`](inc/damp/design/stability.hpp#L412) | Continuous/discrete controllability Gramian W_c |
| [`controllability_matrix`](inc/damp/design/stability.hpp#L82) | Compute the controllability matrix [B, AB, A²B, ..., A^(N-1)B] |
| [`damping_ratio_from_overshoot_percent`](inc/damp/design/pid_design.hpp#L1047) | Converts a percent overshoot to the damping ratio of the second-order response that has it |
| [`dare`](inc/damp/design/riccati.hpp#L1292) | Solve the Discrete Algebraic Riccati Equation (DARE): a math tool, X and no gain |
| [`discrete_lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L518) | Cholesky factor of the discrete Lyapunov solution: A X Aᵀ − X + B Bᵀ = 0, X = RᵀR |
| [`discretize_lqr_cost`](inc/damp/design/riccati.hpp#L1712) | Converts a continuous LQ cost to the exact weights per step of its sampled form |
| [`dlyap`](inc/damp/design/lyapunov.hpp#L478) | Solve the discrete-time Lyapunov (Stein) equation A X Aᵀ − X + Q = 0 |
| [`eliminate_states`](inc/damp/design/model_reduction.hpp#L700) | Eliminates the listed states of a model and keeps the others as they are |
| [`esc`](inc/damp/controllers/esc.hpp#L308) | Designs an extremum-seeking controller from its dither, adaptation gain, and filter corners, deployed at Ts |
| [`esc_mppt`](inc/damp/controllers/esc.hpp#L365) | Designs an extremum-seeking controller that maximizes a measured power by perturbing the operating point (a converter's duty cycle or reference voltage), deployed at Ts |
| [`hankel_singular_values`](inc/damp/design/model_reduction.hpp#L543) | Computes the Hankel singular values of a stable model |
| [`is_controllable`](inc/damp/design/stability.hpp#L477) | Check if a system is controllable |
| [`is_observable`](inc/damp/design/stability.hpp#L491) | Check if a system is observable |
| [`is_stabilizable`](inc/damp/design/stability.hpp#L514) | Check if (A, B) of sys is a stabilizable pair, in the domain of sys |
| [`is_stable`](inc/damp/design/stability.hpp#L535) | Stability of a state-space model, in the domain of sys |
| [`lag`](inc/damp/controllers/lead_lag.hpp#L345) | Designs a lag compensator that raises the DC gain below a crossover, deployed at Ts |
| [`lead`](inc/damp/controllers/lead_lag.hpp#L307) | Designs a lead compensator that adds phase boost at crossover, deployed at Ts |
| [`lead_lag`](inc/damp/controllers/lead_lag.hpp#L411) | Designs a lead and a lag in series at one crossover frequency, deployed at Ts |
| [`lead_lag_direct`](inc/damp/controllers/lead_lag.hpp#L442) | Builds a first-order lead or lag section from the gain, zero, and pole you have, deployed at Ts |
| [`linearize`](inc/damp/design/linearization.hpp#L681) | Linearizes a nonlinear `Dynamics` and `Measurement` model about an operating point to obtain continuous Jacobians A, B, C, and D (+1 more overload) |
| [`lyap`](inc/damp/design/lyapunov.hpp#L452) | Solve the continuous-time Lyapunov equation A X + X Aᵀ + Q = 0 |
| [`lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L500) | Cholesky factor of the continuous Lyapunov solution: A X + X Aᵀ + B Bᵀ = 0, X = RᵀR |
| [`maximal_invariant_set`](inc/damp/design/invariant_set.hpp#L286) | Computes the largest set of states from which x⁺ = A x stays inside G₀ x ≤ h₀ |
| [`minreal`](inc/damp/design/minreal.hpp#L324) | Removes the uncontrollable and unobservable modes of a model |
| [`mpc`](inc/damp/controllers/mpc.hpp#L495) | Designs a constrained linear MPC on a discrete plant, its cost weights per prediction step (+1 more overload) |
| [`observability_gramian`](inc/damp/design/stability.hpp#L440) | Continuous/discrete observability Gramian W_o |
| [`observability_matrix`](inc/damp/design/stability.hpp#L112) | Compute the observability matrix [C; CA; CA²; ...; CA^(N-1)] |
| [`on_boundary_band`](inc/damp/design/stability.hpp#L47) | The distance inside the stability boundary (1 − \|λ\|, or −Re λ) within which a pole of a loop of NX states whose balanced norm is bal_norm is on the boundary to within the roundoff of computing it: n·ε·max(1, ‖D⁻¹·A_cl·D‖_F) discrete, n·ε·‖D⁻¹·A_cl·D‖_F continuous |
| [`output_inverse`](inc/damp/design/model_inverse.hpp#L1163) | Designs a stable preview-based inverse of a discrete model, computing the state and input trajectory that tracks output reference y over a preview of NP samples (+1 more overload) |
| [`phase_margin_from_damping_ratio`](inc/damp/design/pid_design.hpp#L1087) | Converts a damping ratio to the phase margin of the second-order loop that has it |
| [`pid`](inc/damp/design/pid_design.hpp#L749) | Tunes a PID by SIMC or AMIGO on a first-order-plus-dead-time model, deployed at Ts (+6 more overloads) |
| [`pr`](inc/damp/controllers/pr.hpp#L437) | Designs a proportional-resonant controller from its gains and resonant frequency, deployed at Ts |
| [`project_affine`](inc/damp/controllers/action_governor.hpp#L152) | Finds the command nearest a desired one that meets a set of linear inequalities |
| [`project_box`](inc/damp/controllers/action_governor.hpp#L74) | Clamps each channel of a command into its interval of a `Bounds` box |
| [`rank`](inc/damp/design/stability.hpp#L455) | Numerical rank of a matrix (forwards to mat::rank) (+1 more overload) |
| [`repetitive`](inc/damp/controllers/repetitive.hpp#L273) | Designs a plug-in repetitive controller with a scalar robustness filter Q = q, deployed at Ts |
| [`repetitive_binomial`](inc/damp/controllers/repetitive.hpp#L323) | Designs a plug-in repetitive controller with a binomial zero-phase FIR robustness filter, deployed at Ts |
| [`smc`](inc/damp/controllers/smc.hpp#L192) | Designs a first-order sliding-mode controller from the gains you choose, deployed at Ts |
| [`smith_predictor`](inc/damp/controllers/smith_predictor.hpp#L338) | Designs a Smith predictor for a first-order plant with input dead time, its primary a PID tuned on the delay-free model or given by its gains (+1 more overload) |
| [`solve_miqp`](inc/damp/design/qp.hpp#L443) | Solves a quadratic program whose marked variables must be integers |
| [`solve_qp`](inc/damp/design/qp.hpp#L156) | Solves a quadratic program under inequality constraints (+1 more overload) |
| [`solve_qp_admm`](inc/damp/design/qp.hpp#L290) | Solves a convex quadratic program to a set tolerance by ADMM |
| [`solve_qp_interior_point`](inc/damp/design/qp.hpp#L365) | Solves a quadratic program by an interior-point method |
| [`stability_margin`](inc/damp/design/stability.hpp#L563) | Distance from the poles of sys to its domain's stability boundary |
| [`state_feedback`](inc/damp/controllers/state_feedback.hpp#L576) | Designs a state-feedback law in the plant's own time domain, its gain from an LQ cost, placed at poles, or given (+1 more overload) |
| [`state_feedforward`](inc/damp/design/model_inverse.hpp#L326) | Designs plant-inversion feedforward for a discrete model, computing the input that drives x⁺ = A·x + B·u along a state trajectory (+1 more overload) |
| [`stsmc`](inc/damp/controllers/stsmc.hpp#L216) | Designs a super-twisting controller from a bound on the matched disturbance's rate, deployed at Ts (+1 more overload) |
| [`suggest_mpc_horizon`](inc/damp/controllers/mpc.hpp#L612) | Suggests an MPC's horizons from the settling time you want of the closed loop (+1 more overload) |
| [`trim`](inc/damp/design/trim.hpp#L793) | Finds an operating point `(x, u)` of a nonlinear model where `ẋ = f(x, u)` equals 0 (or a given `StateDerivative`) while holding fixed states, fixed inputs, and output targets (+1 more overload) |
| [`unbounded_bound`](inc/damp/design/qp_types.hpp#L92) | Returns the sentinel to write in a bound vector where a row has no limit |

> **Runtime — tick objects and signal processing**

## Runtime controllers

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`ActionGovernor`](inc/damp/controllers/action_governor.hpp#L291) | Projects a controller's command onto linear limits, and holds the last safe command when it cannot |
| [`ActiveSetSolver`](inc/damp/controllers/qp_solvers.hpp#L57) | Solves a tick's QP by the active set from the beginning, and keeps nothing between ticks |
| [`AdmmSettings`](inc/damp/controllers/qp_solvers.hpp#L248) | Sets the penalty, the tolerances, and the relaxation of an ADMM solve (+1 more overload) |
| [`AdmmSolver`](inc/damp/controllers/qp_solvers.hpp#L353) | Solves a tick's QP by ADMM to a set tolerance, starting from the last tick's solution (+1 more overload) |
| [`ADRCController`](inc/damp/controllers/adrc.hpp#L417) | Runs an active disturbance rejection controller (ADRC), which estimates the total disturbance on a first- or second-order plant and cancels it |
| [`ADRCGains`](inc/damp/controllers/adrc.hpp#L56) | Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀ |
| [`ADRCLimits`](inc/damp/controllers/adrc.hpp#L77) | Holds the limits of an ADRC law: on its command and on the command's move |
| [`Cascade`](inc/damp/controllers/composition.hpp#L90) | Runs two SISO controllers in cascade: the outer one's command is the inner one's reference |
| [`CBFConstraint`](inc/damp/controllers/action_governor.hpp#L194) | Holds one linear inequality A u ≤ b on the command, from a control barrier function |
| [`DareCost`](inc/damp/controllers/mpc_types.hpp#L206) | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default) |
| [`ESCGains`](inc/damp/controllers/esc.hpp#L153) | Holds an extremum-seeking law's dither, adaptation gain, and filter corners, which `ExtremumSeekingController` retunes at run time |
| [`ESCLimits`](inc/damp/controllers/esc.hpp#L104) | Holds the limits of an extremum-seeking law: on the input it applies, û plus the dither, and on its operating point û |
| [`ESCSpec`](inc/damp/controllers/esc.hpp#L78) | Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies; Ts is passed beside it |
| [`ExtremumSeekingController`](inc/damp/controllers/esc.hpp#L432) | Runs an extremum-seeking controller, which moves an input toward the maximum or the minimum of a measured objective without a model |
| [`ExtremumType`](inc/damp/controllers/esc.hpp#L56) | Selects whether an extremum-seeking law climbs to a maximum or descends to a minimum of the objective |
| [`FilterSpec`](inc/damp/controllers/state_feedback_types.hpp#L331) | The spec of a law's filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, an ObserverGain for one given |
| [`Gain`](inc/damp/controllers/state_feedback_types.hpp#L296) | Gives the state-feedback gain K directly, in place of an LQ cost or poles |
| [`GainSpec`](inc/damp/controllers/state_feedback_types.hpp#L327) | The spec of a law's gain: LQRCost for the LQ gain, Poles for a placed one, a Gain for one given. The spec is an argument, never an option |
| [`Handover`](inc/damp/controllers/state_feedback_types.hpp#L521) | Makes the return from track() bumpless: the command starts at the tracked input and fades to the law's own with time constant fade_time |
| [`Harmonics`](inc/damp/controllers/pr.hpp#L199) | Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}` |
| [`IntegralAction`](inc/damp/controllers/state_feedback_types.hpp#L468) | Adds integral action on y_ref − y, with its own cost, limits, and anti-windup (+1 more overload) |
| [`IntegralDesign`](inc/damp/controllers/state_feedback_types.hpp#L528) | The integral action of a design: the integrated outputs, their maps of the state and the input, the per-sample step, and the maps the anti-windup moves the integrators through |
| [`InteriorPointSolver`](inc/damp/controllers/qp_solvers.hpp#L721) | Solves a tick's QP by an interior-point method, in about as many steps however many limits bind |
| [`InvariantSet`](inc/damp/controllers/mpc_types.hpp#L285) | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to NT_max hard rows |
| [`LagSpec`](inc/damp/controllers/lead_lag.hpp#L121) | Specifies a lag compensator by its DC gain boost and how far below the crossover it sits |
| [`Law`](inc/damp/controllers/law.hpp#L143) | Gives the runtime a design deploys as, from the design's result: `Law<kRes, float> law;` (+3 more overloads) |
| [`LeadLagController`](inc/damp/controllers/lead_lag.hpp#L506) | Runs a lead-lag compensator, first-order sections in series, on the tracking error |
| [`LeadLagGains`](inc/damp/controllers/lead_lag.hpp#L82) | Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p) |
| [`LeadLagLimits`](inc/damp/controllers/lead_lag.hpp#L145) | Holds the limits of a lead-lag law: on its output and on the output's move |
| [`LeadLagSpec`](inc/damp/controllers/lead_lag.hpp#L129) | Specifies a lead and a lag in series at one crossover frequency |
| [`LeadSpec`](inc/damp/controllers/lead_lag.hpp#L114) | Specifies a lead compensator by its peak phase boost and target crossover frequency |
| [`MPC`](inc/damp/controllers/mpc.hpp#L888) | Runs a model-predictive controller on the measured state, or on an estimator's estimate of it |
| [`MPCArtifacts`](inc/damp/controllers/mpc_types.hpp#L378) | Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC |
| [`MPCCost`](inc/damp/controllers/mpc_types.hpp#L119) | Weights an MPC's output error, its moves, and each input's distance from its target, and sets the penalty on the soft limits' slack |
| [`MPCHorizonSuggestion`](inc/damp/controllers/mpc.hpp#L571) | Holds the horizons `suggest_mpc_horizon` suggests for an MPC |
| [`MPCLimits`](inc/damp/controllers/mpc_types.hpp#L315) | Holds the limits an MPC takes at run time (MATLAB®'s online constraints), in physical units: on u, on Δu, on the outputs its `OutputLimits` lists, on the states its `StateLimits` lists, and on the disturbance estimate d̂ |
| [`NoEstimator`](inc/damp/controllers/state_feedback_types.hpp#L47) | The estimator of a law that measures its state: none, an empty type, so a `[[no_unique_address]]` member of it takes no storage |
| [`OperatingPointLimits`](inc/damp/controllers/esc.hpp#L134) | Bounds an extremum-seeking controller's operating point û |
| [`OutputLimits`](inc/damp/controllers/mpc_types.hpp#L171) | Bounds the listed plant outputs over the whole prediction horizon, soft by default |
| [`PIDController`](inc/damp/controllers/pid.hpp#L747) | Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it |
| [`PIDGains`](inc/damp/controllers/pid.hpp#L347) | Holds a PID's continuous-time gains, its setpoint weights, its derivative filter, and its tracking time |
| [`PIDLimits`](inc/damp/controllers/pid.hpp#L306) | Holds the limits of a PID law: on its command, on the command's move, and on its integral term |
| [`PIDMode`](inc/damp/controllers/pid.hpp#L38) | Picks the terms a `PIDController` computes |
| [`PRController`](inc/damp/controllers/pr.hpp#L536) | Runs a proportional-resonant (PR) controller, which tracks a sine at its resonance without steady-state error |
| [`PRGains`](inc/damp/controllers/pr.hpp#L120) | Holds a proportional-resonant law's gains, frequency, and tracking time, which `PRController` retunes at run time |
| [`PRLimits`](inc/damp/controllers/pr.hpp#L230) | Holds the limits of a PR law: on its command, on the command's move, and on its resonant terms |
| [`PRSpec`](inc/damp/controllers/pr.hpp#L101) | Sets a proportional-resonant controller's proportional gain, resonant gain, resonant frequency, and bandwidth |
| [`RepetitiveConfig`](inc/damp/controllers/repetitive.hpp#L97) | Holds a repetitive controller's configuration: its period, its learning gain, its robustness filter, and its phase lead |
| [`RepetitiveController`](inc/damp/controllers/repetitive.hpp#L390) | Runs a repetitive controller beside a base controller, and learns the correction that cancels a periodic error |
| [`RepetitiveSpec`](inc/damp/controllers/repetitive.hpp#L79) | Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter DC gain, and phase lead; Ts is passed beside it |
| [`SMCController`](inc/damp/controllers/smc.hpp#L279) | Runs a first-order sliding-mode controller, which drives the tracking error onto a line in the error and error-rate plane and holds it there |
| [`SMCGains`](inc/damp/controllers/smc.hpp#L49) | Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant input gain b₀, and boundary-layer thickness φ |
| [`SMCLimits`](inc/damp/controllers/smc.hpp#L71) | Holds the limits of an SMC law: on its command and on the command's move |
| [`SmithPredictor`](inc/damp/controllers/smith_predictor.hpp#L455) | Runs a Smith predictor: a primary controller on the plant's output with the dead time taken out of the feedback |
| [`StateFeedback`](inc/damp/controllers/state_feedback_runtime.hpp#L195) | Runs a state-feedback law, `u = u − K·(x̂ − x )`, on the measured state or on an estimator's estimate of it |
| [`STSMCController`](inc/damp/controllers/stsmc.hpp#L317) | Runs a super-twisting controller, a sliding mode with a continuous command |
| [`STSMCGains`](inc/damp/controllers/stsmc.hpp#L50) | Specifies a super-twisting controller's gains k₁ and k₂, surface slope λ, linear gain k_lin, and smoothed-sign half-width φ |
| [`STSMCLimits`](inc/damp/controllers/stsmc.hpp#L92) | Holds the limits of a super-twisting law: on its command and on the command's move |
| [`STSMCSpec`](inc/damp/controllers/stsmc.hpp#L75) | Specifies a super-twisting controller by the bound L on the matched disturbance's rate, \|ḋ\| ≤ L |
| [`SwitchedController`](inc/damp/controllers/composition.hpp#L335) | Switches one command between three SISO controllers, a normal one, an experiment, and a backup, without a bump |
| [`SwitchedLimits`](inc/damp/controllers/composition.hpp#L270) | Holds the limits of a `SwitchedController`, on its command and on the command's move |
| [`SwitchMode`](inc/damp/controllers/composition.hpp#L257) | Names the law of a `SwitchedController` that drives the plant |
| [`TerminalCost`](inc/damp/controllers/mpc_types.hpp#L234) | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it |
| [`WarmStartActiveSetSolver`](inc/damp/controllers/qp_solvers.hpp#L131) | Solves a tick's QP by the active set, starting from the last tick's: the default of `MPC` and `MHE` (+1 more overload) |

## Observers & estimators

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`AdaptationGate`](inc/damp/estimation/parameter_estimation.hpp#L790) | Decides whether a new set of parameter estimates is safe to apply, from its confidence and its change |
| [`AttitudeNoise`](inc/damp/estimation/eskf.hpp#L113) | Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its initial uncertainty |
| [`Chirp`](inc/damp/estimation/excitation/chirp.hpp#L164) | Generates a chirp, a sine whose frequency sweeps from one value to another over a set time |
| [`ChirpConfig`](inc/damp/estimation/excitation/chirp.hpp#L40) | Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law |
| [`ChirpMode`](inc/damp/estimation/excitation/chirp.hpp#L24) | Selects how a chirp's frequency moves from its start to its end |
| [`ChirpResult`](inc/damp/estimation/excitation/chirp.hpp#L83) | Design result for a chirp: its configuration, its period, and whether and why it failed. Chirp runs it |
| [`ClassicalDOB`](inc/damp/estimation/dob.hpp#L1011) | Runs a classical disturbance observer, which estimates the disturbance at the plant's input and subtracts it from your controller's command |
| [`ClassicalDOBResult`](inc/damp/estimation/dob.hpp#L398) | Design result for the classical Pₙ⁻¹·Q disturbance observer |
| [`ClassicalDOBSpec`](inc/damp/estimation/dob.hpp#L290) | Sets the Q filter of a classical disturbance observer, as in `ClassicalDOBSpec{.q_bandwidth = 200.0}` |
| [`ColumnsFrom`](inc/damp/estimation/sqrt_covariance.hpp#L353) | Column i of a lower-trapezoidal E, its rows i…, from Γ: what triangularize<true>() reads first at its step i, loaded there, so E is never copied whole |
| [`ColumnsInPlace`](inc/damp/estimation/sqrt_covariance.hpp#L339) | E as it is: triangularize() on an E whose every column is in place |
| [`ComplementaryFilter`](inc/damp/estimation/sensor_fusion.hpp#L489) | Fuses a gyroscope's rates with an accelerometer's tilt to estimate an orientation (+1 more overload) |
| [`ComplementaryResult`](inc/damp/estimation/sensor_fusion.hpp#L136) | Design result for a complementary filter: crossover time constant τ and status |
| [`ComplementarySpec`](inc/damp/estimation/sensor_fusion.hpp#L85) | Sets a complementary filter's crossover by its time constant τ, where the rate hands over to the reading |
| [`DOB`](inc/damp/estimation/dob.hpp#L802) | Runs a first-order disturbance observer, which estimates a disturbance from the error of your model's prediction and subtracts it from the command |
| [`DOBLimits`](inc/damp/estimation/dob.hpp#L98) | Runtime limits of a disturbance observer: the box it clamps d̂ into |
| [`DOBResult`](inc/damp/estimation/dob.hpp#L113) | First-order disturbance observer design: its tuning, the per-sample innovation weight and leak it runs at Ts, its deadband and limits, and the status |
| [`DOBSpec`](inc/damp/estimation/dob.hpp#L64) | Tunes a first-order disturbance observer in physical units, by its bandwidth and its leak time |
| [`DOBState`](inc/damp/estimation/dob.hpp#L746) | Holds a DOB's memory between ticks: the estimate, the last innovation, and whether it has run |
| [`ErrorStateJacobian`](inc/damp/estimation/eskf.hpp#L330) | Holds the transition F and the noise input G of one step of an error state |
| [`ErrorStateKalmanFilter`](inc/damp/estimation/eskf.hpp#L430) | Runs an error-state Kalman filter, which estimates the small error of a state you integrate yourself |
| [`ErrorStateKalmanFilterConfig`](inc/damp/estimation/eskf.hpp#L360) | Gives an ErrorStateKalmanFilter its process-noise density and its initial covariance |
| [`ESKFOrientationFilter`](inc/damp/estimation/sensor_fusion.hpp#L1353) | Runs an error-state Kalman filter that estimates an orientation and the gyroscope's bias from an IMU, with or without a magnetometer |
| [`ESKFPredictFn`](inc/damp/estimation/eskf.hpp#L343) | Callable that returns one predict step's transition F, or F and G in an |
| [`ESKFResult`](inc/damp/estimation/eskf.hpp#L143) | Error-state Kalman filter design: the process-noise density, the readings' covariance, the initial covariance, and whether and why it failed |
| [`ESO`](inc/damp/estimation/eso.hpp#L379) | Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped disturbance on it |
| [`ESOGains`](inc/damp/estimation/eso.hpp#L59) | Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀ |
| [`ESOResult`](inc/damp/estimation/eso.hpp#L75) | Extended-state observer design: the continuous gains β and the discrete ESO at Ts |
| [`ExtendedKalmanFilter`](inc/damp/estimation/ekf.hpp#L134) | Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it at the estimate |
| [`FactorRowReach`](inc/damp/estimation/sqrt_covariance.hpp#L666) | reading_row_reach() of a C and a factor S, row by row: what a perfect row's test reads, as a function object |
| [`FilteredSignal`](inc/damp/estimation/state_variable_filter.hpp#L204) | Holds one signal after a state-variable filter: its filtered value and first two derivatives |
| [`FirstOrderPlantEstimator`](inc/damp/estimation/parameter_estimation.hpp#L246) | Estimates a first-order plant's gain K and time constant τ online, from its output and input samples |
| [`FirstOrderPlantEstimatorConfig`](inc/damp/estimation/parameter_estimation.hpp#L95) | Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator; Ts is passed separately |
| [`FirstOrderPlantEstimatorResult`](inc/damp/estimation/parameter_estimation.hpp#L106) | Design result for a first-order plant estimator: its RLS on y[k] = a·y[k−1] + b·u[k−1], its confidence scale, and whether and why it failed |
| [`FixedGainObserver`](inc/damp/estimation/fixed_gain_observer.hpp#L190) | Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give |
| [`FrequencyResponseEstimator`](inc/damp/estimation/frequency_response.hpp#L158) | Measures a plant's frequency response at a table of frequencies, from its input and output samples |
| [`FrfFeatureKind`](inc/damp/estimation/frequency_response.hpp#L422) | Tells a peak of \|G\| (a resonance) from a valley (an anti-resonance) |
| [`FrfFeatureResult`](inc/damp/estimation/frequency_response.hpp#L495) | The peaks and the valleys of a measured frequency response |
| [`FrfMargins`](inc/damp/estimation/frequency_response.hpp#L518) | The stability margins of a measured open loop |
| [`FrfPoint`](inc/damp/estimation/frequency_response.hpp#L39) | Holds one measured point G(j2πf) of a frequency response: its magnitude, phase, and coherence |
| [`FrictionFitResult`](inc/damp/estimation/friction_identification.hpp#L33) | Result of a friction fit: the curve's parameters, the offset in the data, the residual, and whether and why the fit failed |
| [`GivenRowReach`](inc/damp/estimation/sqrt_covariance.hpp#L675) | Row sizes given as a vector, reach[m]: the UnscentedKalmanFilter's, from its sigma points |
| [`Impulse`](inc/damp/estimation/excitation/impulse.hpp#L132) | Generates an impulse, a rectangular pulse of a set height and width, then 0 |
| [`ImpulseConfig`](inc/damp/estimation/excitation/impulse.hpp#L33) | Sets an impulse's height and its width |
| [`ImpulseResult`](inc/damp/estimation/excitation/impulse.hpp#L53) | Design result for an impulse: its configuration, the samples the pulse lasts at Ts, and whether and why it failed. Impulse runs it |
| [`ImuSample`](inc/damp/estimation/ins_mechanization.hpp#L125) | Holds one IMU sample in the body frame |
| [`InnovationDeadband`](inc/damp/estimation/dob.hpp#L85) | Makes a disturbance observer ignore an innovation smaller than the threshold |
| [`InsNavigator`](inc/damp/estimation/ins_eskf.hpp#L728) | Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings |
| [`InsNoise`](inc/damp/estimation/ins_eskf.hpp#L194) | Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty |
| [`InsState`](inc/damp/estimation/ins_mechanization.hpp#L139) | Holds a strapdown navigation state: orientation, velocity, position, and the IMU's biases |
| [`KalmanFilter`](inc/damp/estimation/kalman_filter.hpp#L639) | Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick |
| [`KalmanNoise`](inc/damp/estimation/kalman_filter.hpp#L227) | Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts |
| [`LimitCycle`](inc/damp/estimation/relay_autotune.hpp#L148) | Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled |
| [`MadgwickFilter`](inc/damp/estimation/sensor_fusion.hpp#L832) | Runs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer by gradient descent |
| [`MadgwickGains`](inc/damp/estimation/sensor_fusion.hpp#L209) | Gives the gain β of a Madgwick filter directly |
| [`MadgwickResult`](inc/damp/estimation/sensor_fusion.hpp#L227) | Madgwick filter design: its gain β, and whether and why it failed |
| [`MadgwickSpec`](inc/damp/estimation/sensor_fusion.hpp#L191) | Sets a Madgwick filter's gain from its gyroscope's measurement error |
| [`MahonyFilter`](inc/damp/estimation/sensor_fusion.hpp#L1001) | Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer |
| [`MahonyGains`](inc/damp/estimation/sensor_fusion.hpp#L329) | Sets the proportional and integral gains of a Mahony filter, which act on the orientation error |
| [`MahonyResult`](inc/damp/estimation/sensor_fusion.hpp#L348) | Mahony filter design: its gains Kp and Ki, and whether and why it failed |
| [`MHE`](inc/damp/estimation/mhe.hpp#L1518) | Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and holds the estimate inside limits |
| [`MHELimits`](inc/damp/estimation/mhe.hpp#L363) | Runtime limits of a moving-horizon estimator: bounds on the states its StateLimits lists, in physical units and in the order of StateLimits::states, and with a disturbance model bounds on the disturbance estimate d̂, in d's units |
| [`MHEResult`](inc/damp/estimation/mhe.hpp#L419) | Moving-horizon estimator design: the window QP's data, which `design::mhe` forms and `damp::MHE` runs on |
| [`ModeExtractorConfig`](inc/damp/estimation/frequency_response.hpp#L457) | Sets which peaks and valleys the extraction keeps from a measured frequency response |
| [`ModeExtractorResult`](inc/damp/estimation/frequency_response.hpp#L472) | The peaks or the valleys of a measured frequency response, at most MaxModes of them |
| [`MultiSine`](inc/damp/estimation/excitation/multi_sine.hpp#L261) | Generates a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose |
| [`MultiSineConfig`](inc/damp/estimation/excitation/multi_sine.hpp#L53) | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each |
| [`MultiSineResult`](inc/damp/estimation/excitation/multi_sine.hpp#L96) | Design result for a multi-sine: its configuration, its period, and whether and why it failed. MultiSine runs it |
| [`NavFrame`](inc/damp/estimation/ins_mechanization.hpp#L77) | Selects the local level navigation frame: NED or ENU |
| [`ObserverGain`](inc/damp/estimation/observer.hpp#L177) | Gives a filter's innovation gain M directly, in place of a noise or poles |
| [`ObserverJordanPoles`](inc/damp/estimation/observer.hpp#L113) | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective |
| [`ObserverPoles`](inc/damp/estimation/observer.hpp#L81) | Places a filter's error poles, in place of a KalmanNoise's Kalman gain |
| [`ObserverResult`](inc/damp/estimation/kalman_filter.hpp#L341) | A filter design: its discrete model, the innovation gain M, the predictor gain L = A·M, the error poles, and for a Kalman gain the noise and the steady-state covariance P |
| [`OrientationEstimate`](inc/damp/estimation/sensor_fusion.hpp#L114) | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope |
| [`ParameterDriftMonitor`](inc/damp/estimation/parameter_estimation.hpp#L639) | Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one |
| [`ParameterDriftMonitorResult`](inc/damp/estimation/parameter_estimation.hpp#L463) | Design result for a residual drift monitor: its tuning, the per-sample weights of its two averages at Ts, its warm-up sample count, and whether and why it failed |
| [`ParameterDriftMonitorSpec`](inc/damp/estimation/parameter_estimation.hpp#L446) | Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor |
| [`ParameterLimits`](inc/damp/estimation/rls.hpp#L96) | Projects a recursive least-squares parameter estimate θ into element-wise bounds after each update |
| [`PRBS`](inc/damp/estimation/excitation/prbs.hpp#L214) | Generates a pseudo-random binary sequence, which switches a command between two opposite levels in a fixed, repeatable pattern |
| [`PRBSConfig`](inc/damp/estimation/excitation/prbs.hpp#L89) | Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed |
| [`PRBSResult`](inc/damp/estimation/excitation/prbs.hpp#L134) | Design result for a PRBS: its configuration, its length in chips, its period, and whether and why it failed. PRBS runs it |
| [`Ramp`](inc/damp/estimation/excitation/ramp.hpp#L132) | Generates a ramp, which moves a command from 0 to a target at a constant rate and holds it there |
| [`RampConfig`](inc/damp/estimation/excitation/ramp.hpp#L32) | Sets a ramp's target, its rate and how long the target is held |
| [`RampResult`](inc/damp/estimation/excitation/ramp.hpp#L65) | Design result for a ramp: its configuration, its period, and whether and why it failed. Ramp runs it |
| [`ReadingNoiseFactor`](inc/damp/estimation/sqrt_covariance.hpp#L622) | A reading's noise covariance R factored for sqrt_measurement_update(): R = L Lᵀ, the reciprocals of L's pivots, and whether R is a covariance at all |
| [`ReadingNoiseScale`](inc/damp/estimation/sqrt_covariance.hpp#L583) | What whiten_reading() reads of a reading's noise factor L besides L: the reciprocal of each pivot and where the perfect rows end, taken once where L is set and not on every update |
| [`RecursiveArrival`](inc/damp/estimation/mhe.hpp#L340) | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹ |
| [`RelayAutotuneOutput`](inc/damp/estimation/relay_autotune.hpp#L375) | What one tick of a RelayAutotuner returns: the command to apply, and the result once there is one |
| [`RelayAutotuner`](inc/damp/estimation/relay_autotune.hpp#L415) | Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives |
| [`RelayAutotuneStatus`](inc/damp/estimation/relay_autotune.hpp#L363) | The state of a relay test |
| [`RelayLimits`](inc/damp/estimation/relay_autotune.hpp#L182) | The limits a relay test takes at run time: the box its command is clamped into |
| [`RelayTestResult`](inc/damp/estimation/relay_autotune.hpp#L196) | A relay test's design: the relay, the experiment around it, and whether and why it failed |
| [`RelayTestSpec`](inc/damp/estimation/relay_autotune.hpp#L116) | Specifies the relay amplitudes and hysteresis for a relay-feedback experiment |
| [`ResonantMode`](inc/damp/estimation/frequency_response.hpp#L433) | Holds one resonance or anti-resonance of a measured frequency response |
| [`RLS`](inc/damp/estimation/rls.hpp#L461) | Runs a recursive least-squares estimator, which fits a linear regression's NP parameters to one sample at a time |
| [`RLSGains`](inc/damp/estimation/rls.hpp#L67) | Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀ |
| [`RLSLimits`](inc/damp/estimation/rls.hpp#L112) | Runtime limits of a recursive least-squares estimator: the projection box applied to θ |
| [`RLSResult`](inc/damp/estimation/rls.hpp#L185) | Recursive least-squares design for NP parameters: its tuning, the forgetting factor at its period, the estimate it starts from, its box, and whether and why it failed |
| [`RLSState`](inc/damp/estimation/rls.hpp#L386) | An RLS runtime's state: the estimate, its covariance, and the last update's prediction, residual, and gain |
| [`ScalarEstimate`](inc/damp/estimation/sensor_fusion.hpp#L103) | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope |
| [`StateVariableFilter`](inc/damp/estimation/state_variable_filter.hpp#L247) | Runs a state-variable filter on several signals at once, for their filtered values and first two derivatives |
| [`StateVariableFilterResult`](inc/damp/estimation/state_variable_filter.hpp#L99) | State-variable filter design: the filter's discrete model at Ts, which every signal shares, and whether and why the design failed |
| [`StateVariableFilterSpec`](inc/damp/estimation/state_variable_filter.hpp#L78) | Sets a state-variable filter by the frequency of its triple pole |
| [`Step`](inc/damp/estimation/excitation/step.hpp#L151) | Generates a single step of a command, held for a set time or until the plant's output settles |
| [`StepConfig`](inc/damp/estimation/excitation/step.hpp#L39) | Sets a step's level, how long it is held, and when the plant's output counts as settled |
| [`SteppedSine`](inc/damp/estimation/excitation/stepped_sine.hpp#L158) | Generates a stepped sine, which runs a sine at one frequency after another from a table |
| [`SteppedSineConfig`](inc/damp/estimation/excitation/stepped_sine.hpp#L33) | Sets a stepped sine's table of frequencies, its amplitude, and how many cycles of each it runs |
| [`SteppedSineResult`](inc/damp/estimation/excitation/stepped_sine.hpp#L76) | Design result for a stepped sine: its configuration, its period, and whether and why it failed. SteppedSine runs it |
| [`StepResult`](inc/damp/estimation/excitation/step.hpp#L78) | Design result for a step: its configuration, its period, and whether and why it failed. Step runs it |
| [`StepTrain`](inc/damp/estimation/excitation/step_train.hpp#L129) | Generates a step train, which alternates a command between two opposite levels for a set number of cycles |
| [`StepTrainConfig`](inc/damp/estimation/excitation/step_train.hpp#L32) | Sets a step train's two levels, how long each is held, and how many cycles it runs |
| [`StepTrainResult`](inc/damp/estimation/excitation/step_train.hpp#L65) | Design result for a step train: its configuration, its period, and whether and why it failed. StepTrain runs it |
| [`Timeout`](inc/damp/estimation/relay_autotune.hpp#L170) | Sets the maximum duration a relay-feedback experiment may run before failing |
| [`Tone`](inc/damp/estimation/excitation/multi_sine.hpp#L29) | Sets the amplitude, frequency, and phase of one sine in a multi-sine |
| [`UnscentedKalmanFilter`](inc/damp/estimation/ukf.hpp#L189) | Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian |
| [`UnscentedParams`](inc/damp/estimation/ukf.hpp#L61) | Sets where an UnscentedKalmanFilter's sigma points lie, and how they are weighted |
| [`UpdateStatus`](inc/damp/estimation/sqrt_covariance.hpp#L54) | What an estimator's last update did, its last_status(): taken, or refused with the estimate (and a filter's covariance) unchanged |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`carlson_update`](inc/damp/estimation/sqrt_covariance.hpp#L820) | Carlson's triangular update for row m of a whitened reading: S ← S T with T Tᵀ = I − f fᵀ/α, f = Sᵀc̃ᵀ the row of CS and α = 1 + fᵀf |
| [`chirp`](inc/damp/estimation/excitation/chirp.hpp#L138) | Designs a chirp from its amplitude, its two frequencies, and its duration, at the sample period Ts |
| [`cholesky_downdate`](inc/damp/estimation/sqrt_covariance.hpp#L1009) | Rank-one downdate of a factor: S ← the lower-triangular factor of S Sᵀ − v vᵀ, refused when that is not positive definite along every column v moves |
| [`classical_dob`](inc/damp/estimation/dob.hpp#L629) | Designs the classical disturbance observer of a continuous nominal plant sampled at Ts, with a Q filter of NQ first-order sections (+1 more overload) |
| [`complementary`](inc/damp/estimation/sensor_fusion.hpp#L172) | Designs a complementary filter from its crossover time constant τ |
| [`covariance_factor_or_identity`](inc/damp/estimation/sqrt_covariance.hpp#L185) | The factor a filter starts from: of P when it is a covariance; otherwise refused under constant evaluation, and the identity at run time |
| [`covariance_of_factor`](inc/damp/estimation/sqrt_covariance.hpp#L72) | The covariance P = S Sᵀ of a lower-triangular factor S, exactly symmetric |
| [`discretize_process_noise`](inc/damp/estimation/kalman.hpp#L188) | Computes the covariance that a continuous process noise adds to a sampled model over one period |
| [`dob`](inc/damp/estimation/dob.hpp#L255) | Designs a first-order disturbance observer updated every Ts, tuned in physical units by a bandwidth and a leak time |
| [`enu_from_ned`](inc/damp/estimation/ins_mechanization.hpp#L116) | Converts a NED vector to ENU |
| [`eskf_imu`](inc/damp/estimation/eskf.hpp#L272) | Designs an attitude filter for a gyroscope and an accelerometer, from the noise of the two sensors |
| [`eskf_marg`](inc/damp/estimation/eskf.hpp#L313) | Designs an attitude filter for a gyroscope, an accelerometer, and a magnetometer, from their noise |
| [`eso`](inc/damp/estimation/eso.hpp#L253) | Designs an extended-state observer of a first- or second-order chain, every pole at −ωo, deployed at Ts |
| [`extract_frf_features`](inc/damp/estimation/frequency_response.hpp#L831) | Finds at most MaxPeaks local maxima and MaxValleys local minima of \|G\| in the table |
| [`extract_modes`](inc/damp/estimation/frequency_response.hpp#L765) | Finds at most MaxModes local maxima of \|G\| in the table, the highest first |
| [`extract_valleys`](inc/damp/estimation/frequency_response.hpp#L802) | Finds at most MaxModes local minima of \|G\| in the table, the deepest first |
| [`factorable_covariance`](inc/damp/estimation/sqrt_covariance.hpp#L213) | Whether P is a covariance a filter can factor: positive semidefinite and finite, as semidefinite_factor() takes it |
| [`first_order_plant_estimator`](inc/damp/estimation/parameter_estimation.hpp#L181) | Designs an online estimator of a first-order plant's gain K and time constant τ from (y, u) sampled every Ts |
| [`fit_friction`](inc/damp/estimation/friction_identification.hpp#L304) | Fits Fc, Fs, vs, Fv, and an offset to the forces measured at a set of steady speeds |
| [`gravity_nav`](inc/damp/estimation/ins_mechanization.hpp#L93) | Returns the gravity vector in the local level frame [m/s²] |
| [`heading_from_baseline_nav`](inc/damp/estimation/ins_eskf.hpp#L456) | Computes the heading [rad] of a baseline between two antennas, from north toward east |
| [`impulse`](inc/damp/estimation/excitation/impulse.hpp#L98) | Designs an impulse from its height and its width, at the sample period Ts |
| [`ins_aid_position`](inc/damp/estimation/ins_eskf.hpp#L423) | Predicts the position of an antenna or a marker at a lever arm in the body frame |
| [`ins_apply_correction`](inc/damp/estimation/ins_eskf.hpp#L409) | Adds the filter's correction to x and resets the error state |
| [`ins_error_jacobian`](inc/damp/estimation/ins_eskf.hpp#L302) | Computes the transition of the 15-state error over one IMU step, on its sparsity pattern |
| [`ins_eskf`](inc/damp/estimation/ins_eskf.hpp#L252) | Designs the filter of a strapdown inertial navigator from the noise of its IMU and of a position reading |
| [`ins_heading`](inc/damp/estimation/ins_eskf.hpp#L441) | Computes the horizontal heading [rad] of a body axis, from north toward east |
| [`ins_inject`](inc/damp/estimation/ins_eskf.hpp#L345) | Adds the error state δx to the nominal INS state (right-multiplicative q) |
| [`ins_predict`](inc/damp/estimation/ins_eskf.hpp#L386) | Integrates one IMU sample into the nominal state and propagates the error covariance |
| [`ins_update_heading`](inc/damp/estimation/ins_eskf.hpp#L549) | Corrects the state with a heading reading, such as a dual-antenna baseline's or a compass's |
| [`ins_update_orientation`](inc/damp/estimation/ins_eskf.hpp#L594) | Corrects the state with an orientation reading, a body→nav quaternion |
| [`ins_update_pose`](inc/damp/estimation/ins_eskf.hpp#L624) | Corrects the state with a pose reading: the position, then the orientation |
| [`ins_update_pose_heading`](inc/damp/estimation/ins_eskf.hpp#L643) | Corrects the state with a position, then a heading. A refused position stops the update |
| [`ins_update_position`](inc/damp/estimation/ins_eskf.hpp#L473) | Corrects the state with a position reading, y = p + R·ℓ with the lever arm ℓ |
| [`ins_update_velocity`](inc/damp/estimation/ins_eskf.hpp#L506) | Corrects the state with a velocity reading at the IMU's origin (no lever arm) |
| [`ins_update_zupt`](inc/damp/estimation/ins_eskf.hpp#L526) | Corrects the state with a velocity of zero, while the IMU is known to be at rest (ZUPT) |
| [`joseph_ap_entry`](inc/damp/estimation/joseph.hpp#L42) | Entry (i, l) of A P with A = I − K H: P(i, l) − Σₘ K(i, m) (H P)(m, l) |
| [`joseph_ap_read_columns`](inc/damp/estimation/joseph.hpp#L52) | Row i of A P past its diagonal, in the columns H reads (the I-th of them each): the only ones the result reads there |
| [`joseph_gain`](inc/damp/estimation/joseph.hpp#L66) | K = (S⁻¹ H P)ᵀ from S and H P by Cholesky on its pivots' reciprocals, into `K`: false if S is not positive definite, K then unchanged |
| [`joseph_row_residual`](inc/damp/estimation/joseph.hpp#L82) | d(m) = (K R)(i, m) − row m of H times row i of A P, for each reading M |
| [`joseph_update`](inc/damp/estimation/joseph.hpp#L112) | P ← (I − K H) P (I − K H)ᵀ + K R Kᵀ with K = P Hᵀ S⁻¹ and S = H P Hᵀ + R, for an H whose zeros and ones are known at compile time (+1 more overload) |
| [`kalman`](inc/damp/estimation/kalman.hpp#L917) | Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE for the process noise Q and the measurement noise R (+1 more overload) |
| [`madgwick`](inc/damp/estimation/sensor_fusion.hpp#L282) | Designs a Madgwick filter from the gain β you choose (+1 more overload) |
| [`mahony`](inc/damp/estimation/sensor_fusion.hpp#L406) | Designs a Mahony filter from its proportional and integral gains |
| [`margins_from_frf`](inc/damp/estimation/frequency_response.hpp#L876) | Finds the gain crossover and the phase crossover of the table, and the margin at each |
| [`mechanize_step`](inc/damp/estimation/ins_mechanization.hpp#L210) | Integrates one raw IMU sample into the navigation state, less the state's biases |
| [`mechanize_step_from_corrected`](inc/damp/estimation/ins_mechanization.hpp#L175) | Integrates one bias-corrected IMU sample into the navigation state (strapdown mechanization) |
| [`mhe`](inc/damp/estimation/mhe.hpp#L1337) | Designs a moving-horizon estimator on a discrete plant, a window QP over the last NH + 1 states with Q per step (+1 more overload) |
| [`multi_sine`](inc/damp/estimation/excitation/multi_sine.hpp#L148) | Designs a multi-sine from its table of tones, at the sample period Ts |
| [`ned_from_enu`](inc/damp/estimation/ins_mechanization.hpp#L106) | Converts an ENU vector to NED |
| [`observer`](inc/damp/estimation/observer.hpp#L468) | Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise, placed at z-plane error poles, or given (+1 more overload) |
| [`parameter_drift_monitor`](inc/damp/estimation/parameter_estimation.hpp#L583) | Designs a drift monitor on a model's residual, which compares a fast average of it with a slow one, updated every Ts |
| [`pattern_row_times_factor_column`](inc/damp/estimation/sqrt_covariance.hpp#L435) | Row R of F times column J of the lower-triangular `S`: a term for each nonzero of the row at or below the diagonal of that column, and nothing else (+1 more overload) |
| [`perfect_row_scale`](inc/damp/estimation/sqrt_covariance.hpp#L698) | The scale of row m of a reading that has no noise of its own: 1/√(eps·‖f‖²), its noise taken at the rounding of its own prior variance ‖f‖² = c̃ P c̃ᵀ |
| [`perfect_rows_end`](inc/damp/estimation/sqrt_covariance.hpp#L590) | One past the last zero on the diagonal of a noise factor `L`: ReadingNoiseScale::perfect_end |
| [`prbs`](inc/damp/estimation/excitation/prbs.hpp#L187) | Designs a PRBS from its level, its order, and its chip period, at the sample period Ts |
| [`process_noise_factor`](inc/damp/estimation/sqrt_covariance.hpp#L396) | A factor Γ of the process noise on the state, Γ Γᵀ = G Q Gᵀ, for sqrt_time_update() |
| [`ramp`](inc/damp/estimation/excitation/ramp.hpp#L107) | Designs a ramp from its target, its rate, and its hold time, at the sample period Ts |
| [`reading_noise_factor`](inc/damp/estimation/sqrt_covariance.hpp#L638) | The factor of a reading's noise covariance R (positive semidefinite; only its lower triangle is read), or an invalid one when R is indefinite or not finite |
| [`reading_noise_scale`](inc/damp/estimation/sqrt_covariance.hpp#L602) | The scale of a noise factor L (lower triangular, a non-negative diagonal): ReadingNoiseScale |
| [`reading_row_reach`](inc/damp/estimation/sqrt_covariance.hpp#L652) | The size of the terms row m of C S is summed from, ‖\|C_m\|·\|S\|‖: what a perfect row's ‖f‖ is measured against, so that "zero" is the rounding of those terms and not a literal |
| [`reading_row_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L472) | Row M of C S into CS, its entries K |
| [`reading_rows_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L478) | Rows M of C S into CS |
| [`reading_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L559) | CS = C S for a lower-triangular S and a dense C (+1 more overload) |
| [`reading_variance`](inc/damp/estimation/kalman_filter.hpp#L79) | Computes the variance of one reading from its sensor's noise density, for the diagonal of KalmanNoise::R |
| [`reflect_rows_below`](inc/damp/estimation/sqrt_covariance.hpp#L242) | Apply row i's reflection of triangularize() to the rows below it: row k ← row k − s·v, with column i's sign turned when flip |
| [`relay_test`](inc/damp/estimation/relay_autotune.hpp#L334) | Designs a relay-feedback test that measures a plant's ultimate gain and period, and checks its relay, operating point, limit cycle, timeout, and actuator limits |
| [`rls`](inc/damp/estimation/rls.hpp#L345) | Designs a recursive least-squares estimator for NP parameters, updated every Ts |
| [`runnable_covariance`](inc/damp/estimation/sqrt_covariance.hpp#L226) | Whether a filter runs on P (a P₀, a process, or a reading noise): factorable_covariance, refused with bad_weights when it is not and the filter is constant-evaluated |
| [`scale_whitened_row`](inc/damp/estimation/sqrt_covariance.hpp#L738) | Row m scaled to unit noise by scale, ν(m) = v·scale: false if its 1 + ‖f‖² is not finite |
| [`schroeder_multi_sine`](inc/damp/estimation/excitation/multi_sine.hpp#L234) | Designs a multi-sine from its table of tones with Schroeder's phases, at the sample period Ts |
| [`semidefinite_factor`](inc/damp/estimation/sqrt_covariance.hpp#L122) | The lower-triangular factor S of a positive semidefinite P, P = S Sᵀ, with a zero column where a pivot vanishes (+1 more overload) |
| [`specific_force_at_rest`](inc/damp/estimation/ins_mechanization.hpp#L227) | Returns the specific force [m/s²] that an IMU at rest reads in a given orientation |
| [`sqrt_add_noise`](inc/damp/estimation/sqrt_covariance.hpp#L552) | S ← the lower-triangular factor of S Sᵀ + Γ Γᵀ, for a lower-triangular S and Γ: the time update with A = I, [S, Γ] triangularized in place with no product |
| [`sqrt_measurement_update`](inc/damp/estimation/sqrt_covariance.hpp#L964) | Measurement update of the factor and the estimate with a reading of innovation ν, output matrix C and noise covariance R = L Lᵀ (+1 more overload) |
| [`sqrt_measurement_update_on_factor`](inc/damp/estimation/sqrt_covariance.hpp#L891) | Measurement update of the factor and the estimate with a reading already on the factor: its innovation ν, CS = C S, and the factor L of its noise covariance |
| [`sqrt_time_update`](inc/damp/estimation/sqrt_covariance.hpp#L533) | Time update of the factor: S ← the lower-triangular factor of A S Sᵀ Aᵀ + Γ Γᵀ |
| [`start_factor`](inc/damp/estimation/sqrt_covariance.hpp#L203) | Start a filter's factor from `P0`: S its factor and true when P₀ is a covariance; otherwise S the identity and false at run time, refused under constant evaluation |
| [`state_variable_filter`](inc/damp/estimation/state_variable_filter.hpp#L174) | Designs a third-order state-variable filter with its triple pole at a given frequency, deployed at Ts |
| [`step`](inc/damp/estimation/excitation/step.hpp#L126) | Designs a step from its level, its hold times, and its settling tolerance, at the sample period Ts |
| [`step_train`](inc/damp/estimation/excitation/step_train.hpp#L105) | Designs a step train from its level, its hold time, and its number of cycles, at the sample period Ts |
| [`stepped_sine`](inc/damp/estimation/excitation/stepped_sine.hpp#L127) | Designs a stepped sine from its table of frequencies, its amplitude, and its cycles per frequency, at the sample period Ts |
| [`subtract_earlier_rows`](inc/damp/estimation/sqrt_covariance.hpp#L721) | Row m of CS and of ν less the rows before it through L: the returned ν(m) − Σ L(m, j) ν(j), and CS(m, ·) − Σ L(m, j) CS(j, ·) in place |
| [`times_factor_column_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L456) | Column J of A S into S, its rows `I`: the column computed whole first, since every row reads it |
| [`times_factor_columns_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L466) | Columns J of A S into S |
| [`times_factor_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L489) | S ← A S in place for a lower-triangular S: column j of the product reads column j of S only, so one column of scratch is all it takes (+1 more overload) |
| [`triangularize`](inc/damp/estimation/sqrt_covariance.hpp#L304) | [W E] Θ = [S 0] for an orthogonal Θ: W becomes the lower-triangular S with S Sᵀ = W Wᵀ + E Eᵀ, by Householder reflections, in place (+1 more overload) |
| [`whiten_reading`](inc/damp/estimation/sqrt_covariance.hpp#L770) | Whiten a reading in place with the factor L of its noise: each row of CS and of ν less the rows before it through L, then scaled to unit noise |
| [`with_schroeder_phases`](inc/damp/estimation/excitation/multi_sine.hpp#L188) | Returns a multi-sine's configuration with the phase of each tone set by Schroeder's rule |

## Filters & signal conditioning

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`Biquad`](inc/damp/filters/biquad.hpp#L237) | Runs a second-order IIR section, such as a notch or a band-pass |
| [`BiquadCascade`](inc/damp/filters/biquad.hpp#L419) | Runs an IIR filter of any order as second-order sections in series |
| [`BiquadResult`](inc/damp/filters/biquad.hpp#L41) | Holds the coefficients of a second-order section, which Biquad runs |
| [`CutoffSpec`](inc/damp/filters/iir_design.hpp#L52) | Sets the cutoff of a first-order filter or a Butterworth filter |
| [`Delay`](inc/damp/filters/delay.hpp#L42) | Delays a signal by a whole number of samples |
| [`DelaySpec`](inc/damp/filters/pade.hpp#L29) | Sets the time delay that a Padé approximation models |
| [`DSOGIPLL`](inc/damp/filters/pll.hpp#L926) | Locks to the phase and the frequency of an unbalanced or distorted three-phase signal's positive sequence |
| [`EqualizerSpec`](inc/damp/filters/iir_design.hpp#L118) | Sets the frequency, the gain, and the quality factor of a peaking or shelving section |
| [`ExactDifferentiatorResult`](inc/damp/filters/differentiator.hpp#L84) | Design result for an exact differentiator: its spec, its period, and whether and why it failed. RobustExactDifferentiator runs it |
| [`ExactDifferentiatorSpec`](inc/damp/filters/differentiator.hpp#L70) | Sets an exact differentiator from a bound L on its signal's second derivative |
| [`FirBandSpec`](inc/damp/filters/fir.hpp#L83) | Sets the length, the band, and the window of a band-pass or band-stop FIR |
| [`FirFilter`](inc/damp/filters/fir.hpp#L559) | Runs a FIR filter, such as a low-pass with linear phase |
| [`FirResult`](inc/damp/filters/fir.hpp#L101) | Holds the taps of a FIR filter, which FirFilter runs |
| [`FirSpec`](inc/damp/filters/fir.hpp#L68) | Sets the length, the cutoff, and the window of a low-pass or high-pass FIR |
| [`FirstOrderSection`](inc/damp/filters/first_order_section.hpp#L167) | Runs a first-order IIR section, such as a high-pass (washout) or a low-pass |
| [`FirstOrderSectionResult`](inc/damp/filters/first_order_section.hpp#L64) | Holds the coefficients of a first-order section, which FirstOrderSection runs |
| [`FirType`](inc/damp/filters/fir.hpp#L29) | Names the band a FIR design passes, for design::fir and matlab::fir1 |
| [`FirWindow`](inc/damp/filters/fir.hpp#L43) | Names the window that shapes the truncated impulse response of a FIR design |
| [`FrequencyLimits`](inc/damp/filters/sogi.hpp#L469) | Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz |
| [`Goertzel`](inc/damp/filters/spectral.hpp#L52) | Measures a signal's amplitude and phase at one known frequency, over blocks of samples |
| [`HarmonicAnalyzer`](inc/damp/filters/spectral.hpp#L213) | Measures a signal's fundamental and its harmonics, with their total harmonic distortion, over blocks of samples |
| [`LowPass`](inc/damp/filters/lowpass.hpp#L189) | Runs a low-pass of order N as one difference equation |
| [`LowPassResult`](inc/damp/filters/lowpass.hpp#L63) | Holds the coefficients of a low-pass of order N as one difference equation, which LowPass runs |
| [`MedianFilter`](inc/damp/filters/median.hpp#L43) | Removes spikes from a signal by taking the median of its last N samples |
| [`MovingAverage`](inc/damp/filters/moving_average.hpp#L77) | Averages the last N samples, which smooths a signal and removes a ripple with its harmonics |
| [`MSTOGI`](inc/damp/filters/sogi.hpp#L435) | Generates a signal's in-phase and quadrature pair about one frequency, the quadrature free of the input's DC offset |
| [`NlmsFilter`](inc/damp/filters/fir.hpp#L714) | Runs a FIR filter that learns its weights from a desired signal (normalized LMS) |
| [`NlmsSpec`](inc/damp/filters/fir.hpp#L665) | Sets the length and the adaptation rate of an NlmsFilter |
| [`PLL`](inc/damp/filters/pll.hpp#L1094) | Runs the phase-locked loop of a `design::pll`, its type deduced from the input the design locks to |
| [`PLLResult`](inc/damp/filters/pll.hpp#L179) | Design result for a phase-locked loop: its spec, its period, its frequency band, its loop filter's PI design, the input it locks to, and whether and why it failed |
| [`PLLSpec`](inc/damp/filters/pll.hpp#L58) | Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio |
| [`PositiveSequence`](inc/damp/filters/pll.hpp#L150) | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input |
| [`ResonanceSpec`](inc/damp/filters/iir_design.hpp#L92) | Sets the center and the quality factor of a notch, a band-pass, or an all-pass |
| [`RobustExactDifferentiator`](inc/damp/filters/differentiator.hpp#L226) | Runs an exact differentiator, which estimates a signal's derivative without differencing its noise |
| [`SecondOrderSectionsResult`](inc/damp/filters/biquad.hpp#L95) | Holds an IIR filter as a cascade of second-order sections, which BiquadCascade runs |
| [`SecondOrderSpec`](inc/damp/filters/iir_design.hpp#L69) | Sets the cutoff and the quality factor of a second-order low-pass or high-pass |
| [`SinglePhase`](inc/damp/filters/pll.hpp#L118) | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis |
| [`SinglePhasePLL`](inc/damp/filters/pll.hpp#L660) | Locks to the phase and the frequency of a single-phase signal |
| [`SOGI`](inc/damp/filters/sogi.hpp#L402) | Generates a signal's in-phase and quadrature pair about one frequency, which each tick sets |
| [`SOGIFLL`](inc/damp/filters/sogi.hpp#L672) | Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone |
| [`SOGIFLLResult`](inc/damp/filters/sogi.hpp#L484) | Design result for a SOGI-FLL: its spec, its period, its frequency limits, and whether and why it failed. SOGIFLL runs it |
| [`SOGIFLLSpec`](inc/damp/filters/sogi.hpp#L446) | Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks |
| [`SOGISpec`](inc/damp/filters/sogi.hpp#L68) | Sets a generalized integrator's center frequency and damping gain |
| [`ThreePhase`](inc/damp/filters/pll.hpp#L95) | Locks a PLL to a balanced three-phase input, given as the phases [a, b, c] |
| [`ThreePhasePLL`](inc/damp/filters/pll.hpp#L774) | Locks to the phase and the frequency of a balanced three-phase signal |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`allpass`](inc/damp/filters/iir_design.hpp#L1029) | Designs the continuous second-order all-pass, for an analysis in s (+1 more overload) |
| [`bandpass`](inc/damp/filters/iir_design.hpp#L857) | Designs the continuous second-order band-pass, for an analysis in s (+1 more overload) |
| [`comb_notch_window`](inc/damp/filters/moving_average.hpp#L37) | Returns the MovingAverage window that removes a ripple and all its harmonics |
| [`continuous_lpf_exact_step`](inc/damp/filters/lowpass.hpp#L43) | Steps a continuous first-order low-pass exactly over a segment with its input held |
| [`exact_differentiator`](inc/damp/filters/differentiator.hpp#L181) | Designs an exact differentiator, which estimates a signal's derivative without differencing its noise |
| [`fir`](inc/damp/filters/fir.hpp#L424) | Designs a low-pass or a high-pass FIR from its cutoff (+1 more overload) |
| [`highpass_1st`](inc/damp/filters/iir_design.hpp#L553) | Designs the continuous first-order high-pass, for an analysis in s (+1 more overload) |
| [`highpass_2nd`](inc/damp/filters/iir_design.hpp#L765) | Designs the continuous second-order high-pass, for an analysis in s (+1 more overload) |
| [`highpass_sections`](inc/damp/filters/iir_design.hpp#L1211) | Designs a Butterworth high-pass of order N as a cascade of sections, which BiquadCascade runs |
| [`highshelf`](inc/damp/filters/iir_design.hpp#L1514) | Designs a high shelf from its corner, its gain, and its Q, which `Biquad` runs |
| [`lowpass`](inc/damp/filters/iir_design.hpp#L1274) | Designs the continuous Butterworth low-pass of order N, for an analysis in s (+1 more overload) |
| [`lowpass_1st`](inc/damp/filters/iir_design.hpp#L459) | Designs the continuous first-order low-pass, for an analysis in s (+1 more overload) |
| [`lowpass_2nd`](inc/damp/filters/iir_design.hpp#L641) | Designs the continuous second-order low-pass, for an analysis in s (+1 more overload) |
| [`lowpass_sections`](inc/damp/filters/iir_design.hpp#L1151) | Designs a Butterworth low-pass of order N as a cascade of sections, which BiquadCascade runs |
| [`lowshelf`](inc/damp/filters/iir_design.hpp#L1452) | Designs a low shelf from its corner, its gain, and its Q, which `Biquad` runs |
| [`mstogi`](inc/damp/filters/sogi.hpp#L197) | Designs the generator as a continuous-time state-space model (+1 more overload) |
| [`negative_sequence_ab`](inc/damp/filters/pll.hpp#L878) | Computes the negative-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| [`notch`](inc/damp/filters/iir_design.hpp#L943) | Designs the continuous notch, for an analysis in s (+1 more overload) |
| [`pade_delay_1st`](inc/damp/filters/pade.hpp#L68) | Approximates a time delay by a first-order transfer function in s (+1 more overload) |
| [`pade_delay_2nd`](inc/damp/filters/pade.hpp#L148) | Approximates a time delay by a second-order transfer function in s (+1 more overload) |
| [`peaking`](inc/damp/filters/iir_design.hpp#L1397) | Designs a peaking section from its center, its gain, and its Q, which `Biquad` runs |
| [`pll`](inc/damp/filters/pll.hpp#L371) | Designs a phase-locked loop about a nominal frequency, its PI loop filter computed from the phase loop's natural frequency and damping ratio |
| [`positive_sequence_ab`](inc/damp/filters/pll.hpp#L857) | Computes the positive-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| [`second_order_sections`](inc/damp/filters/second_order_sections.hpp#L347) | Factors a transfer function in z into sections, which BiquadCascade runs (+1 more overload) |
| [`sogi`](inc/damp/filters/sogi.hpp#L109) | Designs the generator as a continuous-time state-space model (+1 more overload) |
| [`sogi_fll`](inc/damp/filters/sogi.hpp#L620) | Designs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone from a starting guess |
| [`to_coeffs`](inc/damp/filters/iir_design.hpp#L178) | Converts a model with one state to the coefficients of a first-order section (+4 more overloads) |

> **Pose / trajectory helpers (core)**

## Trajectory value types

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`Jet`](inc/damp/trajectory/trajectory_types.hpp#L94) | Holds the position and its first N − 1 time derivatives of a scalar motion sample, d[k] = s⁽ᵏ⁾ |
| [`TrajectoryBoundary`](inc/damp/trajectory/trajectory_types.hpp#L179) | Holds the position and its time derivatives through jerk at one endpoint of a polynomial trajectory |
| [`TrajectoryLimits`](inc/damp/trajectory/trajectory_types.hpp#L44) | Holds the velocity, acceleration, deceleration, and jerk limits of a trapezoidal or S-curve motion profile |
| [`TrajectoryState`](inc/damp/trajectory/trajectory_types.hpp#L75) | Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`factorial`](inc/damp/trajectory/trajectory_types.hpp#L207) | k! (exact for modest k in float/double; used up through nonic BVP / jets) |
| [`falling_factorial`](inc/damp/trajectory/trajectory_types.hpp#L220) | Falling factorial i·(i−1)···(i−k+1) = i! / (i−k)! — the k-th derivative coefficient of tⁱ. Zero when i < k |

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
| [`AdaptiveLut1D`](inc/damp/toolbox/lookup.hpp#L431) | Updates the values of a 1-D lookup table online from measurements, with the breakpoints fixed |
| [`AdaptiveLut2D`](inc/damp/toolbox/lookup.hpp#L511) | Updates the values of a 2-D lookup table online from measurements, with the grid fixed |
| [`AdaptOutOfRange`](inc/damp/toolbox/lookup.hpp#L46) | Selects what AdaptiveLut1D and AdaptiveLut2D do with a sample outside the breakpoint span |
| [`AffineCal`](inc/damp/toolbox/scaling.hpp#L77) | Converts a raw reading to an engineering value with `y = gain·x + offset` |
| [`AnalogCrossMode`](inc/damp/toolbox/conditioning.hpp#L474) | Names how two redundant analog channels relate in engineering units |
| [`AnalogCrossResult`](inc/damp/toolbox/conditioning.hpp#L496) | Holds the value and the status that cross_check_analog returns |
| [`AnalogCrossStatus`](inc/damp/toolbox/conditioning.hpp#L482) | Names the outcome of comparing two redundant analog channels |
| [`AnalogInput`](inc/damp/toolbox/io.hpp#L46) | Reads one analog sensor: checks the raw reading against its range and fault bands, then calibrates it to engineering units |
| [`AxisInput`](inc/damp/toolbox/io.hpp#L163) | Shapes a joystick or RC stick reading into a command |
| [`AxisPosition`](inc/damp/encoder/axis_position.hpp#L48) | Holds the position of a rotary or linear axis as an exact count together with its scale |
| [`BLINK`](inc/damp/toolbox/iec61131.hpp#L528) | Generates a square wave while enabled, with separate on and off times (the BLINK flasher) |
| [`Bounds`](inc/damp/toolbox/bounds.hpp#L89) | Limits each channel of a vector to a closed interval |
| [`Button`](inc/damp/toolbox/io.hpp#L229) | Debounces a momentary push-button and reports its press and release edges and a long press |
| [`ConstantInertiaFeedforward`](inc/damp/toolbox/actuator.hpp#L193) | Computes the torque feedforward of each axis of a decoupled drivetrain from its motion state |
| [`Counter`](inc/damp/toolbox/logic.hpp#L302) | Counts rising edges up on one input and down on another |
| [`CTD`](inc/damp/toolbox/iec61131.hpp#L343) | Counts rising edges down from a preset and signals when the count reaches 0 (the CTD down-counter) |
| [`CTU`](inc/damp/toolbox/iec61131.hpp#L305) | Counts rising edges up from 0 and signals when the count reaches a preset (the CTU up-counter) |
| [`CTUD`](inc/damp/toolbox/iec61131.hpp#L382) | Counts rising edges up and down and signals at the preset and at 0 (the CTUD up-down counter) |
| [`Debounce`](inc/damp/toolbox/logic.hpp#L231) | Rejects contact bounce and brief glitches: the output adopts the input only after the input has differed from the output for the stable time |
| [`DemandLimit`](inc/damp/toolbox/bounds.hpp#L282) | Caps what the outer terms of a state-feedback law may ask of one of its states, as an outer loop's limit does in a cascade |
| [`DFF`](inc/damp/toolbox/iec61131.hpp#L436) | Captures a data bit on each rising edge of a clock and holds it (a D flip-flop) |
| [`DLATCH`](inc/damp/toolbox/iec61131.hpp#L468) | Passes a data bit through while enabled and holds it otherwise (a transparent D latch) |
| [`DrivePair`](inc/damp/toolbox/io.hpp#L275) | Holds the left and right commands of a two-track drive |
| [`EncoderGate`](inc/damp/encoder/gate.hpp#L113) | Checks encoder readings before they reach the tracker, and drops the bad ones |
| [`EncoderGateConfig`](inc/damp/encoder/gate.hpp#L46) | Sets how far a reading may be from the prediction, and when an EncoderGate reports a fault or locks onto a new position |
| [`EncoderTracker`](inc/damp/encoder/tracker.hpp#L274) | Tracks an encoder's position and smoothed speed from absolute counts |
| [`EncoderTrackerResult`](inc/damp/encoder/tracker.hpp#L76) | Design result for an encoder tracking loop: its bandwidth, its gains kₚ and kᵢ, its period, its starting state, whether it interpolates position, and whether and why it failed |
| [`EncoderTrackerSpec`](inc/damp/encoder/tracker.hpp#L47) | Sets an encoder tracking loop by its bandwidth |
| [`EncoderVerdict`](inc/damp/encoder/gate.hpp#L31) | Says what an EncoderGate did with a reading |
| [`Extrapolation`](inc/damp/toolbox/lookup.hpp#L34) | Selects what a Lut1D, Lut2D, or Lut3D query beyond its breakpoints returns |
| [`F_TRIG`](inc/damp/toolbox/iec61131.hpp#L152) | Detects a falling edge on its input (the F_TRIG block) |
| [`FallingEdge`](inc/damp/toolbox/logic.hpp#L48) | Detects a falling edge: returns true on the tick x goes from true to false |
| [`HolonomicOutput`](inc/damp/toolbox/io.hpp#L393) | Holds the four wheel commands of a mecanum or omni drive in the X configuration |
| [`Hysteresis`](inc/damp/toolbox/conditioning.hpp#L280) | Compares a signal with separate on and off thresholds, so noise on a crossing does not chatter the output (a Schmitt trigger) |
| [`InterpolatePosition`](inc/damp/encoder/tracker.hpp#L67) | Makes an encoder tracker's position() return the loop's sub-count estimate, in place of the last reading extrapolated by the speed |
| [`Interpolation`](inc/damp/toolbox/lookup.hpp#L40) | Selects how Lut1D interpolates between breakpoints (a 2-D table stays bilinear; SplineSurface gives a C¹ grid) |
| [`Latch`](inc/damp/toolbox/logic.hpp#L69) | Holds a bit that is set by one input and cleared by another |
| [`Lut1D`](inc/damp/toolbox/lookup.hpp#L107) | Interpolates a value from a table of increasing breakpoints in one dimension |
| [`Lut2D`](inc/damp/toolbox/lookup.hpp#L199) | Interpolates a value bilinearly from a grid of breakpoints in two dimensions |
| [`Lut3D`](inc/damp/toolbox/lookup.hpp#L272) | Interpolates a value trilinearly from a grid of breakpoints in three dimensions |
| [`OffDelayTimer`](inc/damp/toolbox/logic.hpp#L146) | Delays the falling edge of a signal: the output goes true as soon as the input is true and stays true until the input has been false for the delay |
| [`OnDelayTimer`](inc/damp/toolbox/logic.hpp#L105) | Delays the rising edge of a signal: the output goes true once the input has been true for the delay, and false as soon as the input is false |
| [`Periodic`](inc/damp/toolbox/timing.hpp#L180) | Fires once per elapsed period |
| [`PhaseUnwrapper`](inc/damp/encoder/unwrap.hpp#L52) | Counts whole periods from successive phase readings, without a hardware counter |
| [`PulseTimer`](inc/damp/toolbox/logic.hpp#L186) | Emits an output pulse of fixed width on each rising edge of its input, ignoring edges during the pulse (not retriggerable) |
| [`QuadMode`](inc/damp/encoder/quadrature.hpp#L44) | Selects how many edges of the A and B channels a decoder counts per cycle |
| [`QuadratureDecoder`](inc/damp/encoder/quadrature.hpp#L72) | Decodes the A and B channels of an incremental encoder into a signed position, in software |
| [`R_TRIG`](inc/damp/toolbox/iec61131.hpp#L119) | Detects a rising edge on its input (the R_TRIG block) |
| [`RangeMonitor`](inc/damp/toolbox/conditioning.hpp#L405) | Classifies an analog reading as valid, out of range, or a wire fault (NAMUR NE43 pattern) |
| [`RedundantAnalogPair`](inc/damp/toolbox/io.hpp#L96) | Reads two redundant analog sensors and cross-checks them, with the same slope or an opposite slope |
| [`RisingEdge`](inc/damp/toolbox/logic.hpp#L32) | Detects a rising edge: returns true on the tick x goes from false to true |
| [`RS`](inc/damp/toolbox/iec61131.hpp#L91) | Holds a bit that is set by S and cleared by R, with reset dominant (the RS latch) |
| [`ServoAxis`](inc/damp/toolbox/actuator.hpp#L100) | Converts between one axis's joint units and its drive (motor) units |
| [`ServoBank`](inc/damp/toolbox/actuator.hpp#L224) | Maps a synchronized multi-axis TrajectoryState array to drive commands in one call |
| [`ServoCommand`](inc/damp/toolbox/actuator.hpp#L77) | Holds the position, velocity, and torque setpoints of one servo drive axis |
| [`SignalRange`](inc/damp/toolbox/conditioning.hpp#L354) | Holds the measuring span and the wire-fault limits of an analog input (NAMUR NE43 pattern) |
| [`SignalStatus`](inc/damp/toolbox/conditioning.hpp#L322) | Names the band of an analog input: in span, saturated, or a wire fault |
| [`SinCosCalibration`](inc/damp/encoder/sincos.hpp#L66) | Holds the gain and offset trims of a sine and cosine channel pair |
| [`SinCosSample`](inc/damp/encoder/sincos.hpp#L79) | Holds one decoded sine and cosine sample: the phase in the period and the signal's amplitude |
| [`SlewLimiter`](inc/damp/toolbox/conditioning.hpp#L215) | Limits how fast a value may follow its target |
| [`SplineSurface`](inc/damp/toolbox/lookup.hpp#L395) | Interpolates a smooth surface through a grid of values with a Catmull-Rom spline |
| [`SR`](inc/damp/toolbox/iec61131.hpp#L59) | Holds a bit that is set by S and cleared by R, with set dominant (the SR latch) |
| [`Stopwatch`](inc/damp/toolbox/timing.hpp#L95) | Accumulates elapsed time and reports the total since the last reset |
| [`TFF`](inc/damp/toolbox/iec61131.hpp#L493) | Toggles its output on each rising edge of its input (a T flip-flop) |
| [`Thermistor`](inc/damp/toolbox/thermistor.hpp#L197) | Converts the measured resistance of an NTC thermistor to a temperature |
| [`ThermistorResult`](inc/damp/toolbox/thermistor.hpp#L42) | Holds the Steinhart-Hart coefficients of an NTC thermistor and whether the fit succeeded |
| [`Timeout`](inc/damp/toolbox/timing.hpp#L133) | Expires once a duration of time has elapsed |
| [`TOF`](inc/damp/toolbox/iec61131.hpp#L219) | Delays the falling edge of a signal by a preset time (the TOF off-delay timer) |
| [`Toggle`](inc/damp/toolbox/logic.hpp#L268) | Flips its output on each rising edge of the input (a T flip-flop) |
| [`TON`](inc/damp/toolbox/iec61131.hpp#L181) | Delays the rising edge of a signal by a preset time (the TON on-delay timer) |
| [`TP`](inc/damp/toolbox/iec61131.hpp#L255) | Generates a pulse of a preset duration on a rising edge of its input (the TP pulse timer) |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`catmull_1d`](inc/damp/toolbox/lookup.hpp#L337) | Evaluates a non-uniform Catmull-Rom (cubic Hermite) curve through values at increasing breakpoints |
| [`classify_range`](inc/damp/toolbox/conditioning.hpp#L372) | Classifies x against the valid span and the wire-fault limits of range |
| [`combine_quadrature`](inc/damp/encoder/sincos.hpp#L132) | Combines a quadrature counter with the phase inside the period into an absolute position |
| [`cross_check_analog`](inc/damp/toolbox/conditioning.hpp#L552) | Compares two calibrated readings of redundant sensors and returns their agreed value, or why there is none |
| [`deadband`](inc/damp/toolbox/conditioning.hpp#L43) | Applies a dead zone over `[lower, upper]`, as Simulink®'s Dead Zone block does (+1 more overload) |
| [`decode_sincos`](inc/damp/encoder/sincos.hpp#L105) | Decodes a sine and cosine pair into its phase and its amplitude |
| [`differential_drive`](inc/damp/toolbox/io.hpp#L302) | Mixes a throttle and a turn command into left and right track commands, as a differential (tank) drive does |
| [`encoder_tracker`](inc/damp/encoder/tracker.hpp#L204) | Designs an encoder PLL's gains from its bandwidth, and certifies the loop stable at the period between readings |
| [`expo`](inc/damp/toolbox/conditioning.hpp#L199) | Applies the response curve `y = (1−k)·x + k·x³` (RC "expo") |
| [`h_pattern`](inc/damp/toolbox/io.hpp#L323) | Passes each lever of a two-lever (H-pattern) drive to its own track, with no mixing |
| [`holonomic_drive`](inc/damp/toolbox/io.hpp#L424) | Mixes a body-frame velocity command into the four wheel commands of a mecanum or omni drive |
| [`inverse_deadband`](inc/damp/toolbox/conditioning.hpp#L74) | Adds an offset to a command to overcome a physical dead zone, with separate offsets for negative and positive commands (+1 more overload) |
| [`inverse_deadband_sine`](inc/damp/toolbox/conditioning.hpp#L158) | Adds a sine-shaped boost to a command to overcome a dead zone, reaching full boost once the command's magnitude is at least the width |
| [`inverse_deadband_soft`](inc/damp/toolbox/conditioning.hpp#L134) | Adds a smooth boost to a command to overcome a dead zone, shaped by soft_sign (a tanh-like Coulomb boost) |
| [`inverse_lerp`](inc/damp/toolbox/scaling.hpp#L44) | Returns the fraction t such that `lerp(a, b, t) == x` |
| [`is_fault`](inc/damp/toolbox/conditioning.hpp#L336) | Returns true for a wire fault (FaultLow or FaultHigh), which is not a real reading |
| [`is_usable`](inc/damp/toolbox/conditioning.hpp#L517) | Returns true if a channel reading may still be used, in span or saturated |
| [`is_valid`](inc/damp/toolbox/conditioning.hpp#L331) | Returns true only for the in-span status |
| [`iso_c_drive`](inc/damp/toolbox/io.hpp#L342) | Mixes a throttle and a curvature command into left and right track commands, as the ISO-C single-stick travel control does |
| [`lerp`](inc/damp/toolbox/scaling.hpp#L32) | Interpolates linearly between a and b by the fraction t |
| [`LIMIT`](inc/damp/toolbox/iec61131.hpp#L585) | Clamps in to [mn, mx] (the LIMIT selection function) |
| [`linear_screw`](inc/damp/toolbox/actuator.hpp#L165) | Builds a ServoAxis for a linear axis driven by a leadscrew or belt |
| [`lut_segment`](inc/damp/toolbox/lookup.hpp#L61) | Returns the index of the interpolation segment that contains x |
| [`MUX`](inc/damp/toolbox/iec61131.hpp#L603) | Selects input k of N, counting from 0 (the MUX multiplexer function) |
| [`poly_horner`](inc/damp/toolbox/scaling.hpp#L131) | Evaluates a polynomial at x by Horner's method |
| [`rescale`](inc/damp/toolbox/scaling.hpp#L65) | Maps x linearly from the input range onto the output range |
| [`rotary_gearbox`](inc/damp/toolbox/actuator.hpp#L148) | Builds a ServoAxis for a rotary joint behind a gearbox |
| [`scaled_deadband`](inc/damp/toolbox/conditioning.hpp#L180) | Applies a center dead zone and rescales the remaining range back to full span |
| [`SEL`](inc/damp/toolbox/iec61131.hpp#L593) | Selects in1 if g is true, else in0 (the SEL binary selection function) |
| [`soft_sign`](inc/damp/toolbox/conditioning.hpp#L101) | Returns a smooth sign of x, x / √(x²+ε²), in (−1, 1) |
| [`steer_map`](inc/damp/toolbox/io.hpp#L382) | Mixes a throttle and a turn command into track commands through a steering curve you supply |
| [`steinhart_hart`](inc/damp/toolbox/thermistor.hpp#L143) | Fits the Steinhart-Hart equation of an NTC thermistor to three calibration points |
| [`thermistor_beta`](inc/damp/toolbox/thermistor.hpp#L88) | Fits the Beta model of an NTC thermistor from one calibration point and the material constant β |
| [`two_point_cal`](inc/damp/toolbox/scaling.hpp#L106) | Builds the AffineCal that passes through two `(raw, engineering)` points |
| [`wrapped_delta`](inc/damp/encoder/quadrature.hpp#L38) | Computes the signed difference between two readings of an unsigned counter, correct when the counter wraps between them |

> **Host — analysis, sim, MATLAB® aliases**

## Frequency-domain analysis (host)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`BodeResult`](inc/damp/analysis/frequency.hpp#L59) | Bode plot data for a SISO system |
| [`CommandInfo`](inc/damp/analysis/run_metrics.hpp#L53) | What an actuator sees of a command over a window |
| [`DiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L36) | Disk margin of a SISO loop: the disk size α and the gain and phase margins it guarantees |
| [`ErrorInfo`](inc/damp/analysis/run_metrics.hpp#L41) | A response's error against a constant reference over a window, e = y − r |
| [`FrequencyPoint`](inc/damp/analysis/frequency.hpp#L37) | Single-point frequency response result |
| [`GangOfFourResult`](inc/damp/analysis/sensitivity.hpp#L29) | Gang of four of a loop u = C(r − y): S, T, PS, and CS, each a state-space model on the closed loop's states |
| [`GangOfSevenResult`](inc/damp/analysis/sensitivity.hpp#L45) | Gang of seven of a two-degree-of-freedom loop u = K[r; y]: the gang of four of its feedback path plus the reference responses |
| [`HinfNormResult`](inc/damp/analysis/norms.hpp#L125) | H∞ norm of a stable system and the frequency of its peak |
| [`ImpedanceResult`](inc/damp/analysis/frequency.hpp#L915) | Result of impedance frequency response evaluation |
| [`LoopDiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L55) | Loop-at-a-time disk margins of a square MIMO loop: one SISO disk margin per channel |
| [`LoopResponseResult`](inc/damp/analysis/frequency.hpp#L420) | Open-loop and closed-loop frequency response package |
| [`LoopSummary`](inc/damp/analysis/frequency.hpp#L453) | Compact loop summary metrics for quick stability/robustness checks |
| [`LsimResult`](inc/damp/analysis/time_response.hpp#L66) | Result of a single-trajectory simulation: time, output, and state history |
| [`MiddlebrookResult`](inc/damp/analysis/frequency.hpp#L939) | Result of Middlebrook minor loop gain analysis |
| [`NicholsPoint`](inc/damp/analysis/frequency.hpp#L694) | Single-point Nichols chart sample (open-loop phase vs magnitude) |
| [`NicholsResult`](inc/damp/analysis/frequency.hpp#L706) | Nichols chart locus across a frequency sweep |
| [`NyquistPoint`](inc/damp/analysis/frequency.hpp#L374) | Single-point Nyquist response data |
| [`NyquistResult`](inc/damp/analysis/frequency.hpp#L386) | Nyquist response data across a frequency sweep |
| [`PoleInfo`](inc/damp/analysis/poles.hpp#L52) | Natural frequency and damping ratio for each pole |
| [`PoleZeroMap`](inc/damp/analysis/poles.hpp#L98) | Poles and zeros of a system, for pole-zero plotting |
| [`RecoveryBand`](inc/damp/analysis/run_metrics.hpp#L35) | The error a response counts as recovered within, in error_info: `{.error = 0.5}` |
| [`ResponseInfo`](inc/damp/analysis/time_response.hpp#L558) | Transient characteristics of an arbitrary response signal |
| [`RootLocusResult`](inc/damp/analysis/poles.hpp#L230) | Root-locus data: closed-loop poles along a gain grid |
| [`SettlingBand`](inc/damp/analysis/time_response.hpp#L389) | The band a response settles into, about its final value, in the measures that take one: `{.fraction = 0.05}` |
| [`SigmaPoint`](inc/damp/analysis/frequency.hpp#L779) | Singular values of G(jω) at one frequency |
| [`SigmaResult`](inc/damp/analysis/frequency.hpp#L793) | Singular-value frequency response over a grid |
| [`StateIndex`](inc/damp/analysis/run_metrics.hpp#L29) | State index of a run, in place of an output's index in the measures of a run |
| [`StepInfo`](inc/damp/analysis/time_response.hpp#L400) | Step-response characteristics of a single output signal |
| [`TimeResponse`](inc/damp/analysis/time_response.hpp#L51) | Multi-channel time-domain response sampled on a time grid |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`arange`](inc/damp/analysis/linspace.hpp#L115) | Half-open arithmetic range [start, stop) with step step (+2 more overloads) |
| [`bode`](inc/damp/analysis/frequency.hpp#L267) | Compute Bode plot data for a SISO state-space system (+2 more overloads) |
| [`canonical_phase_margin`](inc/damp/analysis/frequency.hpp#L150) | Normalize phase margin to (-180, 180] |
| [`command_info`](inc/damp/analysis/run_metrics.hpp#L260) | What the actuator sees of a run's command over a window: its peak, travel, reversals, and time on its limits |
| [`damp`](inc/damp/analysis/poles.hpp#L70) | Compute natural frequency and damping for each pole |
| [`dcgain`](inc/damp/analysis/norms.hpp#L42) | Compute DC gain of a continuous-time system |
| [`disk_margin`](inc/damp/analysis/disk_margin.hpp#L158) | Disk margin of a SISO loop L under unity negative feedback |
| [`error_info`](inc/damp/analysis/run_metrics.hpp#L204) | How far a run's channel strays from r over a window, and when it is back: a disturbance's rejection |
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
| [`middlebrook`](inc/damp/analysis/frequency.hpp#L1133) | Middlebrook stability analysis of a cascaded source and load from their impedances |
| [`nichols`](inc/damp/analysis/frequency.hpp#L723) | Build Nichols points from existing Bode data (+2 more overloads) |
| [`norm_h2`](inc/damp/analysis/norms.hpp#L81) | H2 norm of a state-space system |
| [`norm_hinf`](inc/damp/analysis/norms.hpp#L343) | H∞ norm of a stable state-space system, sup σ̄(G) over the imaginary axis or the unit circle, and its frequency |
| [`nyquist`](inc/damp/analysis/frequency.hpp#L502) | Compute Nyquist data for a SISO state-space system (+1 more overload) |
| [`phase_margin_unwrapped`](inc/damp/analysis/frequency.hpp#L169) | Find the phase margin using the unwrapped phase trajectory |
| [`poles`](inc/damp/analysis/poles.hpp#L40) | Compute open-loop poles (eigenvalues of A matrix) |
| [`poly_roots`](inc/damp/analysis/poles.hpp#L146) | Roots of a polynomial given highest power first (MATLAB® `roots`) |
| [`pzmap`](inc/damp/analysis/poles.hpp#L169) | Pole-zero map of a SISO transfer function (MATLAB® `pzmap(tf)`) (+2 more overloads) |
| [`response_info`](inc/damp/analysis/run_metrics.hpp#L179) | Transient characteristics of a run's channel over a window: its extremes and its settling to y_final (+1 more overload) |
| [`rlocus`](inc/damp/analysis/poles.hpp#L289) | Root locus of a SISO state-space plant over an explicit gain grid (+1 more overload) |
| [`sigma`](inc/damp/analysis/frequency.hpp#L836) | Singular-value frequency response of a (possibly MIMO) state-space system (+1 more overload) |
| [`step`](inc/damp/analysis/time_response.hpp#L164) | Step response of a (MIMO) state-space system (+1 more overload) |
| [`step_info`](inc/damp/analysis/run_metrics.hpp#L160) | Step-response characteristics of a run's channel over a window, the step at its start (+2 more overloads) |
| [`summarize_loop_response`](inc/damp/analysis/frequency.hpp#L465) | Summarize loop_response() results into one compact metrics struct |
| [`unwrap_phase_deg`](inc/damp/analysis/frequency.hpp#L127) | Unwrap phase data in degrees to avoid +/-180 discontinuities |

## Simulation / SIL harness (host)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`AdaptiveOptions`](inc/damp/simulation/solver.hpp#L357) | Options for adaptive-step ODE integration |
| [`AdaptiveStepIntegrator`](inc/damp/simulation/integrator.hpp#L134) | Integrator that reports a genuine embedded local-error estimate |
| [`AdaptiveStepSolver`](inc/damp/simulation/solver.hpp#L412) | Adaptive-step ODE solver |
| [`BackwardEuler`](inc/damp/simulation/integrator.hpp#L362) | Backward Euler integrator |
| [`BDF2`](inc/damp/simulation/integrator.hpp#L421) | Backward Differentiation Formula 2 (BDF2) integrator |
| [`CachedZoh`](inc/damp/simulation/cached_zoh.hpp#L62) | Cached discrete ZOH maps Ad, Bd for step size h |
| [`Case`](inc/damp/simulation/sweep.hpp#L49) | A value with a name: a plant of a sweep, its measures, or a run on a figure |
| [`Discrete`](inc/damp/simulation/integrator.hpp#L152) | Discrete-time integrator (no integration, just one step) |
| [`DP45`](inc/damp/simulation/integrator.hpp#L796) | Dormand-Prince 5(4) adaptive integrator — the ode45 pair |
| [`ErrorTolerance`](inc/damp/simulation/solver.hpp#L304) | Scalar-or-vector local-error tolerance for adaptive ODE control |
| [`EventSimConfig`](inc/damp/simulation/hybrid.hpp#L67) | Configuration for event-driven hybrid / multi-rate style runs |
| [`Exact`](inc/damp/simulation/integrator.hpp#L186) | Exact integrator for LTI systems |
| [`FixedStepSolver`](inc/damp/simulation/solver.hpp#L147) | Fixed-step ODE solver |
| [`ForwardEuler`](inc/damp/simulation/integrator.hpp#L242) | Forward Euler integrator |
| [`Heun`](inc/damp/simulation/integrator.hpp#L879) | Heun's method (Improved Euler, RK2) integrator |
| [`HybridEventAction`](inc/damp/simulation/hybrid.hpp#L104) | Action applied when an event fires (after Exact advance to the event time) |
| [`HybridSimulationResult`](inc/damp/simulation/hybrid.hpp#L79) | Result of a piecewise-LTI hybrid simulation |
| [`IntegrationResult`](inc/damp/simulation/integrator.hpp#L62) | Result of an integration step |
| [`LogPolicy`](inc/damp/simulation/hybrid.hpp#L58) | How often to record samples along a hybrid trajectory |
| [`LogStride`](inc/damp/simulation/sampled_options.hpp#L34) | Records every n-th integration step of a sampled simulation, and the last of each control period |
| [`NoisyOutput`](inc/damp/simulation/noise.hpp#L105) | An output map whose readings carry Gaussian noise: what noisy returns |
| [`PiecewiseLTI`](inc/damp/simulation/hybrid.hpp#L93) | Plant: NModes continuous LTI pieces (same state/input/output dimensions) |
| [`RandomSource`](inc/damp/simulation/noise.hpp#L46) | A seeded source of uniform and Gaussian numbers, the same stream on every toolchain |
| [`Recorder`](inc/damp/simulation/recorder.hpp#L47) | Records a tick's internal signals by name: a sampled simulation hands it to a tick that takes one |
| [`RK23`](inc/damp/simulation/integrator.hpp#L934) | Bogacki-Shampine 2(3) adaptive integrator |
| [`RK3`](inc/damp/simulation/integrator.hpp#L1001) | Classical 3rd-order Runge-Kutta (RK3) integrator |
| [`RK4`](inc/damp/simulation/integrator.hpp#L726) | Classical 4th-order Runge-Kutta (RK4) integrator |
| [`Signal`](inc/damp/simulation/recorder.hpp#L25) | A signal recorded from inside a tick: a value each time the tick wrote it |
| [`SignalNames`](inc/damp/simulation/recorder.hpp#L83) | The names of a run's states, outputs, and inputs, for a CSV's header and a figure's legend |
| [`SimulationPlotOpts`](inc/damp/simulation/plot_plotly.hpp#L340) | What plot_simulation names and draws beside the runs' own traces |
| [`SimulationResult`](inc/damp/simulation/simulate.hpp#L372) | Result of a closed-loop simulation |
| [`SisoReferenceAdapter`](inc/damp/simulation/simulate.hpp#L338) | Adapt a SISO `step(r, y)` controller for callables that want `u = f(y)` or `u = f(t, y)` (the older simulate contracts) |
| [`SolveResult`](inc/damp/simulation/solver.hpp#L88) | Result of an ODE solve operation |
| [`Sweep`](inc/damp/simulation/sweep.hpp#L133) | The measures of each case of a sweep, named as the cases are |
| [`SymplecticEuler`](inc/damp/simulation/integrator.hpp#L297) | Semi-implicit (symplectic) Euler for mechanical systems |
| [`TickJitter`](inc/damp/simulation/sampled_options.hpp#L49) | Fires each tick of a sampled simulation late, by a seeded random time up to a peak |
| [`Tolerance`](inc/damp/simulation/sweep.hpp#L56) | A parameter of a plant that varies about its nominal value, its ends relative to it |
| [`Trapezoidal`](inc/damp/simulation/integrator.hpp#L668) | Trapezoidal (Tustin) integrator |
| [`TRBDF2`](inc/damp/simulation/integrator.hpp#L543) | TR-BDF2 composite integrator with an embedded error estimate (the ode23tb scheme) |
| [`TwoRateSimulationResult`](inc/damp/simulation/multirate.hpp#L87) | Result of a two-rate cascade simulation |
| [`XyPlotOpts`](inc/damp/simulation/plot_plotly.hpp#L675) | Optional axis framing for plot_xy |
| [`XySeries`](inc/damp/simulation/plot_plotly.hpp#L655) | One series for a planar (x, y) scatter / path plot |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`adaptive_solve`](inc/damp/simulation/solver.hpp#L836) | Adaptive-step solve in one call |
| [`apply_wet_plotly_shell`](inc/damp/simulation/plot_plotly.hpp#L71) | Apply damp's full-window HTML shell to plotlypp-generated markup |
| [`bodemag`](inc/damp/simulation/plot_plotly.hpp#L939) | Plot a magnitude-only Bode diagram (log frequency, dB magnitude) |
| [`bodeplot`](inc/damp/simulation/plot_plotly.hpp#L925) | Plot magnitude and phase Bode subplots |
| [`corners`](inc/damp/simulation/sweep.hpp#L100) | The 2ⁿ corner plants of a table of n tolerances: every parameter at one end or the other |
| [`exact_lti_step`](inc/damp/simulation/hybrid.hpp#L308) | Exact open-loop step of a single continuous LTI system |
| [`extract_channel`](inc/damp/simulation/plot_plotly.hpp#L230) | Extract the i-th element from each vector entry into a std::vector<double> |
| [`fires_at`](inc/damp/simulation/multirate.hpp#L76) | True when base tick tick is a firing instant for divisor |
| [`fixed_solve`](inc/damp/simulation/solver.hpp#L288) | Fixed-step solve in one call |
| [`impulseplot`](inc/damp/simulation/plot_plotly.hpp#L876) | Plot an impulse response, one trace per input/output pair |
| [`locate_zero_crossing_exact`](inc/damp/simulation/hybrid.hpp#L338) | Locate a state zero-crossing of g(x) on an Exact LTI segment |
| [`lsimplot`](inc/damp/simulation/plot_plotly.hpp#L892) | Plot a forced (lsim) simulation, one trace per output |
| [`nicholsplot`](inc/damp/simulation/plot_plotly.hpp#L1085) | Plot a Nichols chart (open-loop phase vs magnitude) with M-circle grid |
| [`noisy`](inc/damp/simulation/noise.hpp#L155) | An output map read with Gaussian noise of standard deviation sigma per reading |
| [`nyquistplot`](inc/damp/simulation/plot_plotly.hpp#L964) | Plot a Nyquist locus with the -1 critical point marked |
| [`panel_color`](inc/damp/simulation/plot_plotly.hpp#L321) | Plotly default colorway entry for index i within a single subplot |
| [`panel_legend`](inc/damp/simulation/plot_plotly.hpp#L304) | Per-panel legend box just right of a stacked subplot band |
| [`panel_legend_id`](inc/damp/simulation/plot_plotly.hpp#L290) | Legend id for subplot row (1-based): "legend", "legend2", … |
| [`panel_x_domain`](inc/damp/simulation/plot_plotly.hpp#L280) | Horizontal domain for stacked multi-panel x-axes |
| [`plot_bode`](inc/damp/simulation/plot_plotly.hpp#L560) | Plot Bode magnitude and phase as subplots |
| [`plot_line`](inc/damp/simulation/plot_plotly.hpp#L629) | Simple line plot of time vs value |
| [`plot_simulation`](inc/damp/simulation/plot_plotly.hpp#L460) | Plot simulation runs, overlaid, with subplots for states, outputs, inputs, and recorded signals (+2 more overloads) |
| [`plot_step`](inc/damp/simulation/plot_plotly.hpp#L764) | Plot step response data |
| [`plot_xy`](inc/damp/simulation/plot_plotly.hpp#L696) | Multi-series planar scatter (true 2-D path / locus) (+1 more overload) |
| [`plots_root_for`](inc/damp/simulation/plot_plotly.hpp#L125) | Walk up from dir until a directory named "plots" is found |
| [`pzplot`](inc/damp/simulation/plot_plotly.hpp#L991) | Plot a pole-zero map on the complex plane (poles as ×, zeros as ○) |
| [`quantize`](inc/damp/simulation/quantize.hpp#L66) | ADC reading of x: x rounded to the nearest multiple of lsb, then clamped to [lo, hi] |
| [`rlocusplot`](inc/damp/simulation/plot_plotly.hpp#L1183) | Plot a root locus (closed-loop poles vs gain) on the complex plane |
| [`samples`](inc/damp/simulation/sweep.hpp#L120) | Seeded samples of a table of tolerances: each parameter uniform between its ends, independent of the others |
| [`sigmaplot`](inc/damp/simulation/plot_plotly.hpp#L1140) | Plot singular-value frequency response (log frequency, dB) |
| [`simulate`](inc/damp/simulation/simulate.hpp#L523) | Simulate a nonlinear plant with a controller in closed loop |
| [`simulate_cached_zoh`](inc/damp/simulation/cached_zoh.hpp#L177) | Simulate a continuous LTI plant with fixed ZOH step and held input (+1 more overload) |
| [`simulate_cached_zoh_multirate`](inc/damp/simulation/cached_zoh.hpp#L258) | Multi-rate ZOH: held control samples, dense plant samples for plotting |
| [`simulate_discrete`](inc/damp/simulation/simulate.hpp#L884) | Simulate a discrete-time system with a controller |
| [`simulate_discrete_nonlinear`](inc/damp/simulation/simulate.hpp#L833) | Simulate a discrete-time nonlinear plant with a controller |
| [`simulate_lti`](inc/damp/simulation/simulate.hpp#L708) | Simulate a continuous LTI system with a controller |
| [`simulate_lti_siso`](inc/damp/simulation/simulate.hpp#L774) | SIL: continuous SISO LTI plant under a sampled SISO controller with constant reference |
| [`simulate_multirate`](inc/damp/simulation/multirate.hpp#L119) | Multi-rate closed-loop simulation: one control step per base tick, which schedules its own laws |
| [`simulate_piecewise_lti`](inc/damp/simulation/hybrid.hpp#L185) | Simulate a piecewise-LTI plant with Exact integration between events |
| [`simulate_sampled`](inc/damp/simulation/simulate.hpp#L613) | Simulate a continuous plant under a discrete (sampled) controller — multi-rate |
| [`simulate_state_feedback`](inc/damp/simulation/simulate.hpp#L652) | Simulate a nonlinear plant with state-feedback controller |
| [`simulate_two_rate`](inc/damp/simulation/multirate.hpp#L214) | Two-rate cascade: outer reference law + inner plant-input law |
| [`simulate_two_rate_lti`](inc/damp/simulation/multirate.hpp#L241) | Two-rate cascade on a continuous LTI plant (A, B, C, D) |
| [`siso_ref`](inc/damp/simulation/simulate.hpp#L359) | Build a SisoReferenceAdapter for a SISO `step(r, y)` controller |
| [`stepplot`](inc/damp/simulation/plot_plotly.hpp#L860) | Plot a step response, one trace per input/output pair |
| [`sweep`](inc/damp/simulation/sweep.hpp#L164) | Runs run on every case and keeps what it returns, named |
| [`to_double_vector`](inc/damp/simulation/plot_plotly.hpp#L243) | Convert std::vector\<T\> to std::vector<double> |
| [`to_std_vector`](inc/damp/simulation/plot_plotly.hpp#L218) | Convert a ColVec<N,T> to std::vector<double> for plotlypp |
| [`write_csv`](inc/damp/simulation/trace_export.hpp#L149) | Writes a run as a CSV: a header row with the signals' names, then a row per recorded sample |
| [`write_html`](inc/damp/simulation/plot_plotly.hpp#L152) | Write a plotlypp figure to HTML with damp's shell (prefer over writeHtml) |
| [`write_npy`](inc/damp/simulation/trace_export.hpp#L181) | Writes a run as one (samples, signals) float64 array, its columns those of write_csv without their names |
| [`write_npy_f64`](inc/damp/simulation/npy_export.hpp#L40) | Write a C-order float64 array as a .npy file |

## MATLAB®-style aliases (host)

**Blocks (structs, classes, enums, concepts)**

| Name | Description |
| ---- | ----------- |
| [`AllMarginResult`](inc/damp/matlab.hpp#L1604) | All classical margins including delay margin (superset of margin) |
| [`MarginResult`](inc/damp/matlab.hpp#L1556) | Gain/phase margins and their crossover frequencies |

**Functions**

| Name | Description |
| ---- | ----------- |
| [`acker`](inc/damp/matlab.hpp#L986) | Single-input pole placement (MATLAB®'s acker) |
| [`allmargin`](inc/damp/matlab.hpp#L1625) | Gain, phase, and delay margins of a SISO loop over a frequency grid |
| [`balreal`](inc/damp/matlab.hpp#L396) | MATLAB® short alias for design::balanced_realization |
| [`balred`](inc/damp/matlab.hpp#L415) | MATLAB® short alias for design::balanced_reduction to NR states |
| [`bandwidth`](inc/damp/matlab.hpp#L1713) | -3 dB bandwidth of a SISO system over a frequency grid |
| [`c2d`](inc/damp/matlab.hpp#L478) | MATLAB® interface function c2d to discretize a continuous-time state-space system (+2 more overloads) |
| [`canon`](inc/damp/matlab.hpp#L553) | MATLAB® canon(sys) / canon(sys, 'modal'): real modal canonical form and its transform (+1 more overload) |
| [`ctrb`](inc/damp/matlab.hpp#L439) | MATLAB® short alias for controllability_matrix (+1 more overload) |
| [`ctrbf`](inc/damp/matlab.hpp#L594) | MATLAB® ctrbf(A, B, C): controllability staircase form, its orthogonal transform, and rank |
| [`d2d`](inc/damp/matlab.hpp#L511) | MATLAB® d2d: resample a ZOH-discrete model to a new sample time |
| [`diskmargin`](inc/damp/matlab.hpp#L1642) | Disk margin of a SISO loop (+1 more overload) |
| [`dlqe`](inc/damp/matlab.hpp#L1111) | Discrete linear-quadratic estimator from matrices (MATLAB®'s dlqe) |
| [`dlqr`](inc/damp/matlab.hpp#L1059) | Discrete-time Linear-Quadratic Regulator design (MATLAB®'s dlqr) |
| [`dlyap`](inc/damp/matlab.hpp#L1733) | MATLAB® alias for the discrete Lyapunov solve AXAᵀ−X+Q=0 |
| [`dlyapchol`](inc/damp/matlab.hpp#L1753) | MATLAB® alias for the Cholesky factor of the discrete Lyapunov solution (X = RᵀR) |
| [`eig`](inc/damp/matlab.hpp#L722) | MATLAB® short alias for the eigenvalues of a square matrix |
| [`estim`](inc/damp/matlab.hpp#L784) | Form the state estimator from a plant and an estimator gain |
| [`expm`](inc/damp/matlab.hpp#L734) | MATLAB® short alias for the matrix exponential (mat::expm) |
| [`eye`](inc/damp/matlab.hpp#L662) | Create an identity matrix of size n x n |
| [`fir1`](inc/damp/matlab.hpp#L239) | MATLAB®'s fir1(n, Wn): a window-method FIR of order n, n + 1 taps, at the cutoff (+1 more overload) |
| [`gram`](inc/damp/matlab.hpp#L1809) | MATLAB® alias for the controllability/observability Gramian of a system |
| [`hankelsv`](inc/damp/matlab.hpp#L405) | MATLAB® short alias for design::hankel_singular_values |
| [`hinfnorm`](inc/damp/matlab.hpp#L1835) | MATLAB® alias for the H∞ system norm [ninf, fpeak] = hinfnorm(sys, tol) |
| [`isstable`](inc/damp/matlab.hpp#L1666) | Stability predicate for a state-space model (+1 more overload) |
| [`kalmd`](inc/damp/matlab.hpp#L1135) | Discrete Kalman estimator for a continuous plant and continuous noise (MATLAB®'s kalmd) |
| [`linmod`](inc/damp/matlab.hpp#L643) | MATLAB®-style nonlinear linearization about an operating point |
| [`logm`](inc/damp/matlab.hpp#L760) | MATLAB® short alias for the principal matrix logarithm (mat::log) |
| [`logspace`](inc/damp/matlab.hpp#L1528) | n points from 10ᵃ to 10ᵇ, logarithmically spaced (decade exponents, as MATLAB®'s) |
| [`lqg`](inc/damp/matlab.hpp#L1255) | Linear-Quadratic-Gaussian regulator design |
| [`lqgreg`](inc/damp/matlab.hpp#L1283) | Combine separate Kalman filter and LQR designs into an LQG controller (+1 more overload) |
| [`lqgtrack`](inc/damp/matlab.hpp#L1332) | Linear-Quadratic-Gaussian design with integral action for tracking (+2 more overloads) |
| [`lqi`](inc/damp/matlab.hpp#L1215) | Linear-Quadratic Integral design for tracking (+2 more overloads) |
| [`lqr`](inc/damp/matlab.hpp#L1039) | Continuous-time LQR design (MATLAB®'s lqr) |
| [`lqrd`](inc/damp/matlab.hpp#L1074) | Sampled-data LQR from a continuous plant: ZOH dynamics + Van Loan cost (MATLAB®'s lqrd) (+1 more overload) |
| [`lqry`](inc/damp/matlab.hpp#L1161) | Output-weighted continuous LQR (state cost Q = Cᵀ Q_y C) (+1 more overload) |
| [`lsiminfo`](inc/damp/matlab.hpp#L1510) | Transient characteristics of a signal: analysis::response_info |
| [`lyap`](inc/damp/matlab.hpp#L1723) | MATLAB® alias for the continuous Lyapunov solve AX+XAᵀ+Q=0 |
| [`lyapchol`](inc/damp/matlab.hpp#L1743) | MATLAB® alias for the Cholesky factor of the continuous Lyapunov solution (X = RᵀR) |
| [`make1DOF`](inc/damp/matlab.hpp#L357) | Force 1-DOF setpoint weights on a PID design result (b=c=1) |
| [`make2DOF`](inc/damp/matlab.hpp#L373) | Apply 2-DOF setpoint weights on a PID design result |
| [`margin`](inc/damp/matlab.hpp#L1577) | Gain and phase margins of a SISO loop over a frequency grid |
| [`minreal`](inc/damp/matlab.hpp#L387) | MATLAB® short alias for design::minreal, with its default tolerance √ε |
| [`modred`](inc/damp/matlab.hpp#L428) | MATLAB® short alias for design::eliminate_states (0-based indices) |
| [`norm`](inc/damp/matlab.hpp#L1825) | MATLAB® alias for the H2 system norm norm(sys,2) |
| [`null`](inc/damp/matlab.hpp#L707) | MATLAB® short alias for an orthonormal null-space basis: an optional, empty when the SVD fails |
| [`obsv`](inc/damp/matlab.hpp#L455) | MATLAB® short alias for observability_matrix (+1 more overload) |
| [`obsvf`](inc/damp/matlab.hpp#L604) | MATLAB® obsvf(A, B, C): observability staircase form, its orthogonal transform, and rank |
| [`ones`](inc/damp/matlab.hpp#L671) | N×N matrix of ones |
| [`pade`](inc/damp/matlab.hpp#L1695) | Padé approximation of order N (1 or 2) of the pure delay e^{−sT} |
| [`pid`](inc/damp/matlab.hpp#L302) | MATLAB®-style parallel-form continuous PID constructor |
| [`pidstd`](inc/damp/matlab.hpp#L325) | Standard-form continuous PID constructor (1-DOF) |
| [`pidstd2`](inc/damp/matlab.hpp#L344) | Standard-form continuous 2-DOF PID constructor |
| [`pidtune`](inc/damp/matlab.hpp#L1383) | Plant-aware PID tune at crossover ωc (MATLAB® pidtune spelling): a 60° PID, the continuous gains |
| [`pinv`](inc/damp/matlab.hpp#L694) | MATLAB® short alias for the Moore–Penrose pseudoinverse: an optional, empty when the SVD fails |
| [`place`](inc/damp/matlab.hpp#L1014) | Robust multi-input pole placement (MATLAB®'s place) |
| [`pole`](inc/damp/matlab.hpp#L1540) | MATLAB® short alias for the open-loop poles of a system |
| [`prescale`](inc/damp/matlab.hpp#L534) | MATLAB® prescale: diagonal state scaling that balances A, B, and C |
| [`quadprog`](inc/damp/matlab.hpp#L1764) | MATLAB® alias for the dense inequality-constrained QP solve (+1 more overload) |
| [`reg`](inc/damp/matlab.hpp#L815) | Form the observer-based compensator y → u from a plant, K, and L |
| [`sqrtm`](inc/damp/matlab.hpp#L747) | MATLAB® short alias for the principal matrix square root (mat::sqrt) |
| [`ss`](inc/damp/matlab.hpp#L134) | MATLAB®-style state-space model constructor |
| [`ss2ss`](inc/damp/matlab.hpp#L584) | MATLAB® ss2ss(sys, T): the model in the state z = T·x |
| [`ss2zpk`](inc/damp/matlab.hpp#L279) | MATLAB® short alias for SISO to_zpk (state space → zero-pole-gain) |
| [`ssbal`](inc/damp/matlab.hpp#L543) | MATLAB® ssbal: diagonal state balancing of [A B; C 0] |
| [`stepinfo`](inc/damp/matlab.hpp#L1452) | Step-response characteristics of a signal, by MATLAB®'s definitions (+1 more overload) |
| [`svd`](inc/damp/matlab.hpp#L685) | MATLAB® short alias for the singular value decomposition |
| [`tf`](inc/damp/matlab.hpp#L98) | MATLAB®-style transfer function constructor (+1 more overload) |
| [`tf2sos`](inc/damp/matlab.hpp#L195) | MATLAB®-style transfer function → second-order sections, from MATLAB®'s z⁻¹ vectors (+1 more overload) |
| [`tf2zpk`](inc/damp/matlab.hpp#L170) | MATLAB® short alias for to_zpk (transfer function → zero-pole-gain) |
| [`thiran`](inc/damp/matlab.hpp#L625) | MATLAB® thiran: fractional-delay all-pass of order N for a delay tau at Ts |
| [`tzero`](inc/damp/matlab.hpp#L614) | MATLAB® tzero(sys): the finite invariant zeros of a model with any number of inputs and outputs |
| [`upsample`](inc/damp/matlab.hpp#L524) | MATLAB® upsample: sys(z) → sys(zᴸ) at Ts / L |
| [`zp2sos`](inc/damp/matlab.hpp#L270) | MATLAB®-style zero-pole-gain → second-order sections, H(z) = k·Π(z − zᵢ)/Π(z − pⱼ), at a Ts of 1 as tf2sos |
| [`zpk`](inc/damp/matlab.hpp#L157) | MATLAB®-style zero-pole-gain model constructor |
| [`zpk2tf`](inc/damp/matlab.hpp#L179) | MATLAB® short alias for ZPK::to_transfer_function |

## Math backends

Internal, compile-time-selected implementations of the `damp::` scalar-math surface (`sin`/`cos`/`sqrt`/`exp`/…), chosen via `damp/config.hpp`. Every backend exposes the same functions, so they're listed once here as files rather than repeated in the tables above. The public dispatcher is [`damp/math/math.hpp`](inc/damp/math/math.hpp).

| File | Role |
| ---- | ---- |
| [`damp/math/math_backend.hpp`](inc/damp/math/math_backend.hpp) | Pluggable runtime math backend selection (freestanding-safe) |
| [`damp/math/std_fallback.hpp`](inc/damp/math/std_fallback.hpp) | Composable std:: (\<cmath\>) base for the hosted math backends |
| [`damp/math/damp_backend.hpp`](inc/damp/math/damp_backend.hpp) | Fast float and double math backend (trig.hpp) over the std:: fallback |
| [`damp/math/fast_backend.hpp`](inc/damp/math/fast_backend.hpp) | The fast kernels of trig.hpp as a MathBackend base, over the std:: fallback |
| [`damp/math/c29_backend.hpp`](inc/damp/math/c29_backend.hpp) | Math backend on the TMU and fast-math instructions of TI's C29 (F29H85x), through c29clang's intrinsics |
| [`damp/math/series_backend.hpp`](inc/damp/math/series_backend.hpp) | Freestanding runtime math backend: routes scalar math to the constexpr series in constexpr_math.hpp, pulling no hosted headers (no \<cmath\>) |
| [`damp/math/constexpr_math.hpp`](inc/damp/math/constexpr_math.hpp) | Compile-time scalar math for the damp:: dispatch layer |
| [`damp/math/trig.hpp`](inc/damp/math/trig.hpp) | Fast float and double sine, cosine, and inverse trig, with Cody–Waite reduction |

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
| [`pid_sil.cpp`](examples/control/pid/pid_sil.cpp) | Motor speed PI — host SIL: the FOPDT the design tuned, its tolerance corners and each hardware variant, under the flashed laws |
| [`pid_sketch.cpp`](examples/control/pid/pid_sketch.cpp) | Motor speed PI — flashable sketch (Design Is Deploy) |
| [`reaction_wheel_sil.cpp`](examples/control/reaction_wheel/reaction_wheel_sil.cpp) | Reaction-wheel gallery — host SIL: every law balances the body through a push and a payload |
| [`reaction_wheel_sketch.cpp`](examples/control/reaction_wheel/reaction_wheel_sketch.cpp) | Reaction-wheel cascade PI — flashable sketch (Design Is Deploy) |
| [`workflow_end_to_end_sil.cpp`](examples/control/workflow_end_to_end/workflow_end_to_end_sil.cpp) | Linearize → LQGI → deploy — host SIL: the loop's margins, then the model under the sketch's law |
| [`workflow_end_to_end_sketch.cpp`](examples/control/workflow_end_to_end/workflow_end_to_end_sketch.cpp) | Linearize → LQGI → deploy — flashable sketch (Design Is Deploy) |
