# Reference

Every public name of the library, by domain. The reference index has the same names from A to Z.

## Core, configuration & backend vocabulary

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AnalyticDynamics` | Dynamics that provide their own Jacobians: f.jacobian(x, u) → DynamicsJacobian |
| `AnalyticMeasurement` | A Measurement that provides its own Jacobians: h.jacobian(x, u) → MeasurementJacobian |
| `Clamped` | A value clamped to an interval and the end it was clamped to (damp::clamp_with_side) |
| `ClampSide` | The end of an interval a clamp took a value to (damp::clamp_with_side): none, the lower end (the value came up to lo), or the upper end (it came down to hi). Its value is the side's sign: lower −1, upper +1 |
| `Dynamics` | Continuous-time nonlinear dynamics ẋ = f(x, u): a callable returning ẋ as a ColVec<NX, T> |
| `DynamicsJacobian` | Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u) |
| `FeedbackLaw` | An LQ or MPC law that holds outputs at y_ref: control(y_ref), step(y_ref, m), and track(u, y_ref, m) in place of step while another source drives the plant (u the input applied) |
| `FeedbackRuntime` | Shared lifecycle of an LQ or MPC runtime: measurement, time update, applied input |
| `HoldsLimits` | A law whose run-time limits are read with limits() and set with set_limits(lim) |
| `Measurement` | Nonlinear measurement y = h(x, u): a callable returning y as a ColVec<NY, T> |
| `MeasurementJacobian` | Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u) |
| `optional` | The optional of a toolchain with no C++ standard headers (ETL_NO_STL) |
| `ParameterEstimator` | Online grey-box parameter estimator: physical parameters + gating |
| `PatternMeasurement` | A Measurement whose jacobian(x, u) returns C = ∂h/∂x as an NY × NX PatternMatrix: zeros and ones known at compile time, the other entries computed at (x, u) |
| `ReadsLimits` | A law whose limits are read with limits(): every law's, a `constexpr` design's Law<kRes, T>'s too, whose limits are constants of the type |
| `RecursiveEstimator` | The recursive filter contract: KalmanFilter's surface |
| `ReportsCommand` | A law that reports the command its last tick returned: last_command() |
| `ReportsUpdateStatus` | An estimator that reports what its last measurement update did: last_status() |
| `ReportsValidity` | A law that says whether it runs: valid() is false when it was built from a design it refuses |
| `ResetsEstimate` | An estimator restarted from an estimate and its covariance: reset(x0, P0), the covariance checked as at construction (valid() false until one that is a covariance) |
| `SignalSource` | Self-clocked signal source: u = step(), finished when done() |
| `SisoController` | Scalar output-feedback controller: u = step(r, y), fixed rate |
| `SisoLaw` | The whole SISO runtime contract: a SisoController that reads its limits, tracks, reports its command, and says whether it runs |
| `SisoTracking` | A SISO law that hands over without a bump: track(u, r, y) in place of step(r, y) while another source drives the plant, u the input it applies |
| `StateEstimator` | State estimator: x̂ = step(y, u) — the fused per-tick form |

Functions

| Name | Description |
| --- | --- |
| `array_as` | Element-wise static_cast of a damp::array to scalar type U (precision rebind) |
| `bit_cast` | Reinterpret the bits of from as To, usable in constant evaluation (etl::bit_cast is not, without the STL) |
| `bit_width` | Bits needed to represent value, as int like std::bit_width (etl::bit_width returns T) |
| `clamp` | x clamped to [lo, hi], by value: min(max(lo, x), hi) |
| `clamp_side` | The side clamps took x to, read off what they made of it, `v`: upper where v is below x (it came down to an upper end), lower where above, none where they are equal (v is x itself where nothing bound). One comparison of the operands, the rule damp::clamp_with_side reads one clamp's side by and a law a chain of clamps' (detail::SisoCommand::emit_with_side). A NaN gives one of the three, whichever the comparison gave |
| `clamp_with_side` | x clamped to [lo, hi] as damp::clamp clamps it, and the end it was clamped to |
| `is_constant_evaluated` | True during constant evaluation; the builtin needs no header |
| `max` | The larger of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| `min` | The smaller of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| `minmax` | Ordered {min, max} pair returned by value (+1 more overload) |

## Scalar math, complex & frames

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AlphaBeta` | Alpha-beta (stationary-frame) component pair |
| `complex` | Constexpr complex number class for compile-time computations |
| `Convention` | Scaling convention for the Clarke/Park family |
| `DCM` | Rotation matrix, active body→parent (SO(3) wrapper over Mat3) |
| `DirectQuadrature` | Direct-quadrature (rotor-frame) component pair |
| `Euler` | Intrinsic Euler angles for sequence Order (default ZYX aerospace YPR) |
| `EulerOrder` | Intrinsic Euler angle sequence (axis order of successive principal rotations) |
| `InstantaneousPower` | Instantaneous active and reactive power |
| `MultiTurn` | An angle over many turns as an int64 count of 2⁻³² turn: exact over ±2³¹ turns |
| `Quaternion` | Unit quaternion rotation (w, x, y, z) (Hamilton product) |
| `SequenceComponents` | Symmetrical (sequence) components of a three-phase phasor set |
| `SplitReal` | A real number split into an exact integer part and a floating-point remainder |
| `Transform4` | 4×4 homogeneous transform (SE(3) interop / DH export) |
| `TurnPhase` | An angle on one turn as a uint32 count of 2⁻³² turn, wrapping by overflow |
| `TurnStep` | An angle increment as an integer count of 2⁻³² turn, the step TurnPhase and MultiTurn take |

Functions

| Name | Description |
| --- | --- |
| `abs` | Compute magnitude (absolute value) of a complex number (+1 more overload) |
| `acos` | Arccosine ∈ [0, π]. Input is clamped to [−1, 1] in both paths |
| `arg` | Compute argument (phase angle) of a complex number |
| `asin` | Arcsine ∈ [−π/2, π/2]. Input is clamped to [−1, 1] in both paths so behavior matches at compile and run time (std::asin would return NaN for \|x\| > 1) |
| `atan` | Single-argument arctangent ∈ (−π/2, π/2) |
| `atan2` | Two-argument arctangent, atan2(y, x) ∈ [−π, π] |
| `cbrt` | Cube root (preserves sign for negative x) |
| `ceil` | Ceiling — smallest integer ≥ x |
| `clarke_park_transform` | Fused Clarke-Park transform (abc → dq) |
| `clarke_transform` | Clarke transform (abc → αβ) |
| `copysign` | Copy sign — magnitude of mag with the sign of sgn_src |
| `cos` | Cosine |
| `db2mag` | Decibels to magnitude, 10^(db/20) |
| `deg2rad` | Degrees to radians, deg·π/180 |
| `exp` | Exponential function |
| `finite_non_negative` | True if x is finite and non-negative (x ≥ 0) |
| `finite_positive` | True if x is finite and strictly greater than zero |
| `floor` | Floor — largest integer ≤ x |
| `fmod` | Floating-point remainder, x − y·trunc(x/y) (sign of x), matching std::fmod's truncated-quotient convention |
| `hypot` | Euclidean distance hypot(x, y) = √(x² + y²), without overflow |
| `instantaneous_power` | Instantaneous active and reactive power from dq quantities (+1 more overload) |
| `inverse_clarke_transform` | Inverse Clarke transform (αβ → abc) |
| `inverse_park_clarke_transform` | Fused inverse Park-Clarke transform (dq → abc) |
| `inverse_park_transform` | Inverse Park transform (dq → αβ) |
| `inverse_symmetrical_components` | Inverse symmetrical-component transform (012 → abc) |
| `isfinite` | Finiteness test — false for NaN and ±∞ |
| `log` | Natural logarithm |
| `log10` | Base-10 logarithm, log10(x) = ln(x) / ln(10) |
| `mag2db` | Magnitude to decibels, 20·log10(mag) |
| `nearbyint` | Round to nearest integer; ties to even (IEEE default / `FE_TONEAREST`) |
| `park_transform` | Park transform (αβ → dq) |
| `pow` | Power function with a real exponent, base^exponent (+1 more overload) |
| `rad2deg` | Radians to degrees, rad·180/π |
| `sgn` | Sign function — −1 if val < 0, 1 if val > 0, 0 if val == 0 |
| `sin` | Sine |
| `sincos` | Combined sine and cosine, {sin(x), cos(x)} |
| `sincos_turns` | Sine and cosine of an angle in turns, {sin(2πt), cos(2πt)} (+1 more overload) |
| `smooth_sign` | Smoothed sign: an odd quintic through ±width, exactly ±1 outside it |
| `sqrt` | Compute complex square root (constexpr) (+1 more overload) |
| `symmetrical_components` | Forward symmetrical-component (Fortescue) transform (abc → 012) |
| `tan` | Tangent |
| `wrap` | Wrap x into the half-open interval [min, max) (period max − min) |
| `wrap_pi` | Wrap an angle to [−π, π) |
| `wrap_two_pi` | Wrap an angle to [0, 2π) |
| `zero_sequence` | Zero-sequence (common-mode) scalar of a three-phase set |

## Linear algebra

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `Block` | Block view (non-owning) into a parent matrix |
| `ColVec` | Concrete Column vector specialization of Matrix<N, 1, T> |
| `ColView` | Non-owning column view of a matrix |
| `ConstMatrix` | A matrix that is a constant of its type: no storage, and a product with a vector that has no term for an entry that is exactly 0 |
| `ConvertsExactly` | Matrix elements of type From convert to To without rounding: the same type, or a real into the complex of its own precision |
| `Diagonal` | Diagonal view of a square matrix |
| `EigenResult` | Eigenvalue computation result |
| `FullQR` | Result of a full (complete) QR factorization |
| `GeneralizedEigenResult` | Generalized eigenvalues of A − λB: the finite ones, and how many there are |
| `is_matrix_element` | True if T may be a Matrix element type |
| `LDLT` | LDLᴴ factors with symmetric pivoting: P·A·Pᵀ = L·D·Lᴴ, D block diagonal with 1×1 and 2×2 blocks |
| `LowerTriangle` | Lower triangular view of a square matrix |
| `Matrix` | Fixed-size, stack-allocated matrix for linear algebra operations |
| `MatrixLike` | Concept for any type that provides 2D matrix-like element access |
| `MatrixLikeOf` | Concept for a MatrixLike type with specific dimensions |
| `NullSpace` | Orthonormal basis for the null space (kernel) of a matrix |
| `PatternEntry` | What an entry of a sparsity pattern is known to be at compile time |
| `PatternMatrix` | A matrix on a sparsity pattern: an entry the pattern knows has no storage, and in a product it has no term (a 0) or no multiply (a 1); the other entries are its values |
| `QRDecomposition` | Thin QR factorization A = QR (Householder) |
| `RowVec` | Row vector specialization of Matrix<1, N, T> |
| `RowView` | Non-owning row view of a matrix |
| `SamePrecision` | Two matrix element types mix in one operator without rounding: equal, or a real and the complex of its own precision |
| `SingularValuesResult` | Result of a values-only singular value computation |
| `SparsityPattern` | Which entries of an R × C matrix are exactly 0, exactly 1, or known only at run time |
| `SVDResult` | Result of a full singular value decomposition A = U·Σ·Vᴴ |
| `SymmetricEigenResult` | Eigenvalues and eigenvectors of a symmetric (Hermitian) matrix: A = V·diag(λ)·Vᴴ |
| `SymmetricEigenvaluesResult` | Eigenvalues of a symmetric (Hermitian) matrix, without the eigenvectors |
| `TransposeView` | Non-owning transpose view of a matrix (zero-copy) |
| `UpperTriangle` | Upper triangular view of a square matrix |

Functions

| Name | Description |
| --- | --- |
| `all_of` | Whether p holds for every entry of `A`: the matrix counterpart of std::all_of |
| `any_of` | Whether p holds for some entry of `A`: the matrix counterpart of std::any_of |
| `backward_substitute_transpose` | Backward substitution for Lᴴx = b (Lᵀx = b for real T) |
| `blkdiag` | Block-diagonal assembly of MatrixLike arguments |
| `cholesky` | Cholesky decomposition for positive-definite matrices |
| `cholesky_solve` | Solve AX = B via Cholesky (A = LLᴴ) |
| `compute_eigenvalues` | Compute the eigenvalues (and Schur vectors) of a real square matrix |
| `cos` | Matrix cosine via scaling and double-angle reconstruction |
| `cosh` | Matrix hyperbolic cosine cosh(A) = (exp(A) + exp(−A))/2 |
| `default_tol` | Type-appropriate default tolerance for floating-point comparisons. float ~7 decimal digits → 1e-6 double ~15 decimal digits → 1e-12 |
| `det` | Matrix determinant det(A) |
| `diag` | Square diagonal matrix from scalars: diag(10.0, 0.1, 100.0, 10.0) (+4 more overloads) |
| `eps` | Machine epsilon of T's real scalar (MATLAB® eps). Scale it by problem size and magnitude to build a relative tolerance |
| `expm` | Matrix exponential by scaling and squaring (Al-Mohy & Higham 2009) |
| `forward_substitute` | Forward substitution for Lx = b |
| `full_qr` | Full QR factorization via Householder reflections (real or complex T) |
| `generalized_eigenvalues` | Generalized eigenvalues of the real pencil A − λB: the λ with det(A − λB) = 0 |
| `hcat` | Horizontal concatenation (same row count) |
| `infinity_norm` | Infinity norm ‖A‖∞: maximum absolute row sum |
| `inverse` | Inverse A⁻¹ of a square matrix, by mat::solve(A, I) |
| `is_symmetric_or_hermitian` | True if A equals its transpose (real) or conjugate transpose (complex) |
| `ldlt` | Symmetric indefinite LDLᴴ with rook pivoting: P·A·Pᵀ = L·D·Lᴴ, D block diagonal (1×1 and 2×2) |
| `ldlt_solve` | Solve AX = B via pivoted LDLᴴ (P·A·Pᵀ = L·D·Lᴴ, symmetric indefinite) |
| `log` | Principal matrix logarithm via inverse scaling and squaring |
| `lu_decomposition` | LU decomposition with partial pivoting |
| `lu_solve` | Solve AX = B via LU with partial pivoting |
| `null_space` | Orthonormal basis for the null space {x : A·x = 0} via SVD |
| `null_space_from_svd` | Orthonormal basis for the null space of a matrix from a precomputed SVD result of it: as null_space(A), for a caller that reads the same SVD for more (the pseudoinverse) |
| `one_norm` | One-norm ‖A‖₁: maximum absolute column sum |
| `pow` | Integer matrix power via binary exponentiation (+1 more overload) |
| `pseudo_inverse` | Moore–Penrose pseudoinverse A⁺ via SVD |
| `pseudo_inverse_from_svd` | Moore–Penrose pseudoinverse A⁺ from a precomputed SVD result of A: as pseudo_inverse(A), for a caller that reads the same SVD for more (the rank, the null space) |
| `qr_decompose` | Thin QR via Householder reflections |
| `quadratic_form` | Symmetric congruence (quadratic) form S = M X Mᵀ (+1 more overload) |
| `quadratic_form_in_place` | S ← F S Fᵀ in place, for a symmetric S: every multiply the pattern can skip, skipped |
| `rank` | Numerical rank: the number of singular values above rel_tol·σₘₐₓ |
| `rank_from_svd` | Numerical rank from a precomputed SVD result |
| `scale_by_pow2` | Multiply x by 2^exp (+1 more overload) |
| `sin` | Matrix sine via scaling and double-angle reconstruction |
| `sincos` | Compute sin(A) and cos(A) together via scaling and double-angle reconstruction |
| `singular_values` | Singular values of a matrix without forming the singular vectors U and V |
| `sinh` | Matrix hyperbolic sine sinh(A) = (exp(A) − exp(−A))/2 |
| `solve` | Solve AX = B — Cholesky when Hermitian, else LU (+2 more overloads) |
| `sqrt` | Principal matrix square root by the real Schur method |
| `svd` | Full singular value decomposition A = U·Σ·Vᴴ (one-sided Jacobi) |
| `symmetric_eigen` | Eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix |
| `symmetric_eigenvalues` | Eigenvalues of a symmetric (Hermitian) matrix, ascending, without the eigenvectors |
| `symmetric_product` | A·B where the product is known to be symmetric: its lower triangle, mirrored |
| `times_transpose` | A dense matrix times Hᵀ for a sparse H: A Hᵀ |
| `transform` | Apply f to every entry, B(i, j) = f(A(i, j)): the matrix counterpart of std::transform |
| `two_norm` | Spectral norm ‖A‖₂ = σₘₐₓ(A) |
| `vcat` | Vertical concatenation (same column count) |

## LTI systems (SS / TF / ZPK / discretize)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `DiscretizationMethod` | Discretization methods for continuous-time state-space systems |
| `DiscretizationResult` | A discretized or resampled model with its success / status, read like an optional |
| `FrictionParams` | Sets the parameters of a friction model, shared by stribeck_force and LuGre |
| `InputDelay` | Models an actuator transport delay of θ seconds between issuing a command and the plant receiving it, using N delay states per input (0 ≤ θ ≤ N·Ts) |
| `LuGre` | Runs the LuGre friction model, which covers presliding and breakaway as well as steady sliding |
| `OperatingPoint` | Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about |
| `OutputDelay` | Models a measurement transport delay of θ seconds using N delay states per output (0 ≤ θ ≤ N·Ts), so the reading arriving at sample k is y(t_k − θ) |
| `PolyRootsResult` | Roots of a real polynomial given highest power first |
| `SsFeed` | One term of a linear output mix: k · y_iy |
| `StaircaseFormResult` | A model in staircase coordinates, the orthogonal transform that took it there, and its rank |
| `StateScaling` | A model in balanced state coordinates, and the diagonal scaling that took it there |
| `StateSpace` | State-space representation for linear time-invariant systems (discrete or continuous) |
| `StateSpaceZPKResult` | SISO state-space → ZPK conversion result with runtime zero count |
| `StateTransformResult` | A model in new state coordinates z = transform·x, and the transform that took it there |
| `TransferFunction` | SISO polynomial transfer function G(s) = num(s)/den(s) |
| `TransmissionZerosResult` | The finite invariant zeros of a state-space model and their count |
| `ZPK` | Zero-pole-gain (ZPK) representation of a SISO LTI system |
| `ZPKResult` | Result of converting a transfer function to zero-pole-gain form |

Functions

| Name | Description |
| --- | --- |
| `balance_states` | Balance a model by a diagonal state scaling, so A, B, and C have comparable magnitudes |
| `companion_form` | Companion form of a SISO model, MATLAB®'s canon(sys, 'companion'): B = e₁, −α in A's last column |
| `controllability_staircase` | Controllability staircase form: the controllable part split off by an orthogonal transform |
| `controllable_canonical_form` | Controllable canonical form of a SISO model: ones on A's superdiagonal, −α in its last row, B = eₙ |
| `discretize` | Discretize a continuous-time state-space system (+3 more overloads) |
| `eval_frf` | Evaluate frequency response of a state-space system |
| `feedback` | Negative feedback: y = sys1(u − sys2(y)) (+1 more overload) |
| `feedback_read` | Unity (or weighted) negative feedback around G_loop, read G_out |
| `fractional_delay` | Fractional-delay all-pass filter of order N (Thiran): z⁻ᴰ for a real D = delay / Ts |
| `lft` | Lower linear fractional transformation: K closes the loop from P's last outputs to its last inputs |
| `minreal_zpk` | Cancels the matching pole-zero pairs of a zero-pole-gain model |
| `mix` | Fold plant outputs into one input: v = g u + Σ kᵢ yᵢ (+1 more overload) |
| `mix_outputs` | Linear combination of outputs: y = Σ αⱼ yⱼ |
| `modal_form` | Real modal canonical form: A block diagonal, one block per mode |
| `observability_staircase` | Observability staircase form: the observable part split off by an orthogonal transform |
| `observable_canonical_form` | Observable canonical form of a SISO model: ones on A's subdiagonal, −α in its last column, C = eₙᵀ |
| `parallel` | Parallel connection (shared input, summed outputs) |
| `poly_roots` | Compute roots of a real polynomial given highest power first |
| `resample` | Resample a ZOH-discrete model to a new sample time |
| `select` | SISO channel slice y_iy / u_iu |
| `series` | Series connection: sys2 follows sys1 (u → sys1 → sys2 → y) |
| `similarity_transform` | Change the state basis to z = T·x: (T·A·T⁻¹, T·B, C·T⁻¹, D), and T·G for the noise input |
| `ss2tf` | MATLAB®-style alias for SISO to_transfer_function |
| `ss_gain` | Static gain y = k u (no states) |
| `stribeck_force` | Steady sliding friction at speed v: g(v)·sign(v) + Fv·v |
| `stribeck_level` | Stribeck level g(v) = Fc + (Fs − Fc)·e^{−(v/vs)²}: the sliding friction magnitude at speed v |
| `subtract` | Differencing connection: outputs y = y₁ − y₂ |
| `to_transfer_function` | SISO state-space → transfer function, size NX+1 / NX+1 |
| `to_zpk` | Convert a SISO transfer function to zero-pole-gain form (+1 more overload) |
| `transmission_zeros` | The finite invariant zeros of a state-space model with any number of inputs and outputs |
| `upsample` | Upsample a discrete model by an integer factor: sys(z) → sys(zᴸ) at Ts / L |

## Design-time synthesis (not PWM-rate)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `ActiveSetResult` | Result of an active-set QP solve that hands back its active set, not a multiplier per row |
| `ActuatorLimits` | Bounds the command u, per input |
| `ActuatorRateLimits` | Bounds how fast the command moves, per input, in the input's units per second |
| `ADRCResult` | Holds an ADRC design deployed at a sample period: the bandwidths, the PD gains, the ESO's matrices, the limits the law starts with, and Ts |
| `AMIGO` | Tunes a robust PI (M_s ≈ 1.4) by Åström and Hägglund's AMIGO rule, on an FOPDT or on a relay test's ultimate point and static gain |
| `AntiWindup` | Sets how fast a PID's integral term or a PR's resonant terms unwind after a clamp, and bounds them |
| `BalancedRealizationResult` | Holds a balanced realization: the model, its Hankel singular values, and the transform |
| `BalancedReductionResult` | Holds a reduced-order model from balanced truncation or residualization, and its error bound |
| `ClosedLoopModel` | Holds a closed inner loop as the plant of an outer design: a discrete model from the driven inner references to the outputs the outer law reads |
| `CommandProjectionResult` | Holds a projected command, whether it was changed, and how the projection ended |
| `CustomDisturbance` | Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements) (+1 more overload) |
| `DareMethod` | DARE solver selection for dare() |
| `DerivativeFilter` | Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s) |
| `DesignStatus` | Why a design failed, one value per cause class (not per code branch) |
| `DisturbanceLimits` | Bounds the disturbance estimate d̂, per disturbance state, in d's units |
| `DisturbanceModel` | A disturbance model with states: InputDisturbance, OutputDisturbance, PlantDisturbance, or CustomDisturbance (every one but Absent) |
| `DisturbanceModelFor` | A disturbance model on a plant of NX states and NY outputs in T: a CustomDisturbance of those sizes and scalar, or one that takes the plant's own |
| `DrivenReferences` | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}` |
| `ESCResult` | Holds an extremum-seeking design: the gains, the direction and demodulation phase, the initial operating point, the limits, and the Ts the runtime starts from |
| `FixedInputs` | Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}` (+1 more overload) |
| `FixedStates` | Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}` (+1 more overload) |
| `FOPDT` | Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and SIMC and AMIGO tune |
| `InitialEstimate` | Starts a recursive estimator from the estimate given, one entry per state or parameter |
| `InnerTicks` | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}` |
| `InputDisturbance` | Models an unmeasured load or actuator bias on each input as a random-walk state added to u (B_d = B, C_d = D) (+1 more overload) |
| `InvariantSetResult` | Holds the polytope G x ≤ h that `design::maximal_invariant_set` computed, and its status |
| `JacobianStep` | Sets the relative perturbation step for central-difference Jacobians in `design::linearize` and `design::trim`: hᵢ = ε·max(\|pᵢ\|, 1) |
| `JordanBlock` | Specifies a closed-loop eigenvalue and the length of the Jordan chain placed at it |
| `JordanObjective` | Sets what a placement with several inputs optimizes with its free eigenvectors (JordanPoles) |
| `JordanPoles` | Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective |
| `LeadLagResult` | Holds a lead-lag design deployed at a sample period: its sections in series, the limits the law starts with, and Ts |
| `LinearizationResult` | Result of nonlinear operating-point linearization: Jacobians A, B, C, D, operating point, drift ẋ = f(x_op, u_op), and status |
| `LinearizedModel` | A model linearized about a point: its StateSpace from to_state_space(), the point as operating_point (an OperatingPoint{.x, .u, .y}), whether the model rests there as at_rest(), and success and status, as design::linearize's LinearizationResult has them |
| `LoopShape` | Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin |
| `LQRCost` | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant |
| `LQRResult` | The bare LQR gain [K, S, e]: what matlab::lqr, dlqr, and lqry return |
| `MeasuredDisturbance` | Feeds forward an input you measure but don't command, such as a load torque, a feed rate , or the ambient temperature, read each tick |
| `MeasuredOutputs` | Selects the plant outputs that the outer law reads, as in `MeasuredOutputs{1}` |
| `MinimalRealizationResult` | Holds a minimal realization: the reduced model, its order, and the number of states removed |
| `ModelReductionMethod` | Selects how a reduction eliminates states: drop them, or hold them at their steady state |
| `MPCResult` | An MPC design: the condensed QP, the estimator when there is one, the steady-state target the runtime poses the QP about, and the limits the law starts with; consumed by damp::MPC |
| `OptionOf` | An option of the kind `Kind`: a type that names it, `using option_kind = Kind;` |
| `OutputDisturbance` | Models an unmeasured additive offset on each measurement as a random-walk state added to y (B_d = 0, C_d = I) (+1 more overload) |
| `OutputInverse` | Runs a stable inverse of a model: the state and the input that make its outputs follow a reference over a preview |
| `OutputInverseResult` | Holds the stable inverse of a discrete model over a preview of NP output samples |
| `Parallel` | Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule |
| `PIDResult` | Holds a PID design deployed at a sample period: the continuous gains, the limits the law starts with, and Ts |
| `PlaceResult` | Pole-placement design result: the gain K, the achieved closed-loop poles e, and Ts |
| `PlantDisturbance` | Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H (+1 more overload) |
| `PlantModel` | The plant of a design on a linear model: a StateSpace, whose point is given as an OperatingPoint option (zero without one), or a LinearizedModel, which carries its own |
| `PolePlacement` | Places the closed-loop poles of a first- or second-order plant in closed form: a pair s² + 2ζω·s + ω² and, with ωᵢ > 0, the integrator's pole at −ωᵢ |
| `Poles` | Places the closed-loop poles, in place of an LQ cost or a PID tuning rule |
| `PRResult` | Holds a proportional-resonant design deployed at a sample period: the gains, the harmonics it resonates at, the limits the law starts with, and Ts |
| `QPIterations` | Caps the number of QP solver iterations per tick |
| `QPResult` | Holds the answer of a QP solve: the minimizer, the multipliers, the cost, and how it ended |
| `QPStatus` | Says how a QP solve ended, or that there was no solve (Refused) |
| `RepetitiveResult` | Holds a repetitive controller's design: its configuration and its status |
| `RestTolerance` | Widens what a design accepts as rest: the drift \|ẋᵢ\| allowed per state, and the error allowed per output from 0 or from a trim's target |
| `SetpointWeights` | Weights the setpoint in a 2-DOF PID's proportional and derivative terms, u = Kp(b·r − y) + I + K_d·d/dt(c·r − y) |
| `SIMC` | Tunes a PID on an FOPDT model using Skogestad's SIMC rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)) |
| `SMCResult` | Holds a sliding-mode design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| `SmithPredictorResult` | Holds a Smith predictor design: the primary PID at Ts, the discretized first-order plant model, and the input delay |
| `Softness` | Sets how readily each end of an OutputLimits or a StateLimits gives way |
| `Standard` | Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d |
| `StateDerivative` | Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0) |
| `StateFeedbackLimits` | Runtime limits for a state-feedback controller (command, command rate, integrators, outer-state demand, and disturbance estimate) in physical units |
| `StateFeedbackResult` | A state-feedback design: the gain, and the parts the law's options add |
| `StateFeedforward` | Runs a plant-inversion feedforward: the input that moves the model from one state reference to the next |
| `StateFeedforwardResult` | Holds the plant-inversion feedforward of a discrete model: the maps B⁺ and B⁺(A − I) that give the input u from a state reference |
| `StateLimits` | Bounds the listed states over an MPC's horizon or an MHE's window, soft by default |
| `StateSpaceResult` | Holds a designed state-space model and the status of its design |
| `STSMCResult` | Holds a super-twisting design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| `TargetPoint` | Holds one point of a reference trajectory, a state and the input at it, as `OutputInverse::step` returns it |
| `TrackedOutputs` | Gives a law a y_ref without integral action or a disturbance model, or picks which outputs y_ref covers (+1 more overload) |
| `TransferFunctionResult` | Holds a designed transfer function and the status of its design |
| `TrimResult` | Result of `design::trim`: the operating point it reached, iteration count, and status |
| `TwoSidedRows` | The constraint rows of a QP with two-sided limits, l ≤ A·z ≤ u, each side with its own softness on the last variable |
| `Ultimate` | Specifies a relay test's ultimate point, the gain K_u and period T_u at which the loop oscillates, and the plant's static gain K |

Functions

| Name | Description |
| --- | --- |
| `adrc` | Designs a linear ADRC law from controller and observer bandwidths and the plant gain, deployed at Ts |
| `balanced_norm` | ‖D⁻¹·A_cl·D‖_F, D the scaling of mat::detail::balance_exponents: the scale of the roundoff of A_cl's poles, in no unit of the states' |
| `balanced_realization` | Transforms a stable model to balanced coordinates, its states in order of their Hankel singular values |
| `balanced_reduction` | Reduces a stable model to `NR` balanced states |
| `care` | Solve the Continuous-time Algebraic Riccati Equation (CARE): a math tool, X and no gain |
| `cbf_relative_degree_1` | Builds the inequality on the command that keeps a system in its safe set |
| `checked_status` | The status of a design whose checks are its sample time and its parameters: invalid_sample_time when the sample time fails, else invalid_parameter when a parameter does, else ok |
| `close_loop` | Closes a designed inner controller around its plant to form a discrete plant model for outer-loop design |
| `closed_loop_poles` | Compute closed-loop poles (eigenvalues) with state feedback |
| `controllability_gramian` | Continuous/discrete controllability Gramian W_c |
| `controllability_matrix` | Compute the controllability matrix [B, AB, A²B, ..., A^(N-1)B] |
| `damping_ratio_from_overshoot_percent` | Converts a percent overshoot to the damping ratio of the second-order response that has it |
| `dare` | Solve the Discrete Algebraic Riccati Equation (DARE): a math tool, X and no gain |
| `discrete_lyapunov_cholesky` | Cholesky factor of the discrete Lyapunov solution: A X Aᵀ − X + B Bᵀ = 0, X = RᵀR |
| `discretize_lqr_cost` | Converts a continuous LQ cost to the exact weights per step of its sampled form |
| `dlyap` | Solve the discrete-time Lyapunov (Stein) equation A X Aᵀ − X + Q = 0 |
| `eliminate_states` | Eliminates the listed states of a model and keeps the others as they are |
| `esc` | Designs an extremum-seeking controller from its dither, adaptation gain, and filter corners, deployed at Ts |
| `esc_mppt` | Designs an extremum-seeking controller that maximizes a measured power by perturbing the operating point (a converter's duty cycle or reference voltage), deployed at Ts |
| `hankel_singular_values` | Computes the Hankel singular values of a stable model |
| `is_controllable` | Check if a system is controllable |
| `is_observable` | Check if a system is observable |
| `is_stabilizable` | Check if (A, B) of sys is a stabilizable pair, in the domain of sys |
| `is_stable` | Stability of a state-space model, in the domain of sys |
| `lag` | Designs a lag compensator that raises the DC gain below a crossover, deployed at Ts |
| `lead` | Designs a lead compensator that adds phase boost at crossover, deployed at Ts |
| `lead_lag` | Designs a lead and a lag in series at one crossover frequency, deployed at Ts |
| `lead_lag_direct` | Builds a first-order lead or lag section from the gain, zero, and pole you have, deployed at Ts |
| `linearize` | Linearizes a nonlinear `Dynamics` and `Measurement` model about an operating point to obtain continuous Jacobians A, B, C, and D (+1 more overload) |
| `lyap` | Solve the continuous-time Lyapunov equation A X + X Aᵀ + Q = 0 |
| `lyapunov_cholesky` | Cholesky factor of the continuous Lyapunov solution: A X + X Aᵀ + B Bᵀ = 0, X = RᵀR |
| `maximal_invariant_set` | Computes the largest set of states from which x⁺ = A x stays inside G₀ x ≤ h₀ |
| `minreal` | Removes the uncontrollable and unobservable modes of a model |
| `mpc` | Designs a constrained linear MPC on a discrete plant, its cost weights per prediction step (+1 more overload) |
| `observability_gramian` | Continuous/discrete observability Gramian W_o |
| `observability_matrix` | Compute the observability matrix [C; CA; CA²; ...; CA^(N-1)] |
| `on_boundary_band` | The distance inside the stability boundary (1 − \|λ\|, or −Re λ) within which a pole of a loop of NX states whose balanced norm is bal_norm is on the boundary to within the roundoff of computing it: n·ε·max(1, ‖D⁻¹·A_cl·D‖_F) discrete, n·ε·‖D⁻¹·A_cl·D‖_F continuous |
| `output_inverse` | Designs a stable preview-based inverse of a discrete model, computing the state and input trajectory that tracks output reference y over a preview of NP samples (+1 more overload) |
| `phase_margin_from_damping_ratio` | Converts a damping ratio to the phase margin of the second-order loop that has it |
| `pid` | Tunes a PID by SIMC or AMIGO on a first-order-plus-dead-time model, deployed at Ts (+6 more overloads) |
| `pr` | Designs a proportional-resonant controller from its gains and resonant frequency, deployed at Ts |
| `project_affine` | Finds the command nearest a desired one that meets a set of linear inequalities |
| `project_box` | Clamps each channel of a command into its interval of a `Bounds` box |
| `rank` | Numerical rank of a matrix (forwards to mat::rank) (+1 more overload) |
| `repetitive` | Designs a plug-in repetitive controller with a scalar robustness filter Q = q, deployed at Ts |
| `repetitive_binomial` | Designs a plug-in repetitive controller with a binomial zero-phase FIR robustness filter, deployed at Ts |
| `smc` | Designs a first-order sliding-mode controller from the gains you choose, deployed at Ts |
| `smith_predictor` | Designs a Smith predictor for a first-order plant with input dead time, its primary a PID tuned on the delay-free model or given by its gains (+1 more overload) |
| `solve_miqp` | Solves a quadratic program whose marked variables must be integers |
| `solve_qp` | Solves a quadratic program under inequality constraints (+1 more overload) |
| `solve_qp_admm` | Solves a convex quadratic program to a set tolerance by ADMM |
| `solve_qp_interior_point` | Solves a quadratic program by an interior-point method |
| `stability_margin` | Distance from the poles of sys to its domain's stability boundary |
| `state_feedback` | Designs a state-feedback law in the plant's own time domain, its gain from an LQ cost, placed at poles, or given (+1 more overload) |
| `state_feedforward` | Designs plant-inversion feedforward for a discrete model, computing the input that drives x⁺ = A·x + B·u along a state trajectory (+1 more overload) |
| `stsmc` | Designs a super-twisting controller from a bound on the matched disturbance's rate, deployed at Ts (+1 more overload) |
| `suggest_mpc_horizon` | Suggests an MPC's horizons from the settling time you want of the closed loop (+1 more overload) |
| `trim` | Finds an operating point `(x, u)` of a nonlinear model where `ẋ = f(x, u)` equals 0 (or a given `StateDerivative`) while holding fixed states, fixed inputs, and output targets (+1 more overload) |
| `unbounded_bound` | Returns the sentinel to write in a bound vector where a row has no limit |

## Runtime controllers

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `ActionGovernor` | Projects a controller's command onto linear limits, and holds the last safe command when it cannot |
| `ActiveSetSolver` | Solves a tick's QP by the active set from the beginning, and keeps nothing between ticks |
| `AdmmSettings` | Sets the penalty, the tolerances, and the relaxation of an ADMM solve (+1 more overload) |
| `AdmmSolver` | Solves a tick's QP by ADMM to a set tolerance, starting from the last tick's solution (+1 more overload) |
| `ADRCController` | Runs an active disturbance rejection controller (ADRC), which estimates the total disturbance on a first- or second-order plant and cancels it |
| `ADRCGains` | Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀ |
| `ADRCLimits` | Holds the limits of an ADRC law: on its command and on the command's move |
| `Cascade` | Runs two SISO controllers in cascade: the outer one's command is the inner one's reference |
| `CBFConstraint` | Holds one linear inequality A u ≤ b on the command, from a control barrier function |
| `DareCost` | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default) |
| `ESCGains` | Holds an extremum-seeking law's dither, adaptation gain, and filter corners, which `ExtremumSeekingController` retunes at run time |
| `ESCLimits` | Holds the limits of an extremum-seeking law: on the input it applies, û plus the dither, and on its operating point û |
| `ESCSpec` | Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies; Ts is passed beside it |
| `ExtremumSeekingController` | Runs an extremum-seeking controller, which moves an input toward the maximum or the minimum of a measured objective without a model |
| `ExtremumType` | Selects whether an extremum-seeking law climbs to a maximum or descends to a minimum of the objective |
| `FilterSpec` | The spec of a law's filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, an ObserverGain for one given |
| `Gain` | Gives the state-feedback gain K directly, in place of an LQ cost or poles |
| `GainSpec` | The spec of a law's gain: LQRCost for the LQ gain, Poles for a placed one, a Gain for one given. The spec is an argument, never an option |
| `Handover` | Makes the return from track() bumpless: the command starts at the tracked input and fades to the law's own with time constant fade_time |
| `Harmonics` | Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}` |
| `IntegralAction` | Adds integral action on y_ref − y, with its own cost, limits, and anti-windup (+1 more overload) |
| `IntegralDesign` | The integral action of a design: the integrated outputs, their maps of the state and the input, the per-sample step, and the maps the anti-windup moves the integrators through |
| `InteriorPointSolver` | Solves a tick's QP by an interior-point method, in about as many steps however many limits bind |
| `InvariantSet` | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to NT_max hard rows |
| `LagSpec` | Specifies a lag compensator by its DC gain boost and how far below the crossover it sits |
| `Law` | Gives the runtime a design deploys as, from the design's result: `Law<kRes, float> law;` (+3 more overloads) |
| `LeadLagController` | Runs a lead-lag compensator, first-order sections in series, on the tracking error |
| `LeadLagGains` | Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p) |
| `LeadLagLimits` | Holds the limits of a lead-lag law: on its output and on the output's move |
| `LeadLagSpec` | Specifies a lead and a lag in series at one crossover frequency |
| `LeadSpec` | Specifies a lead compensator by its peak phase boost and target crossover frequency |
| `MPC` | Runs a model-predictive controller on the measured state, or on an estimator's estimate of it |
| `MPCArtifacts` | Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC |
| `MPCCost` | Weights an MPC's output error, its moves, and each input's distance from its target, and sets the penalty on the soft limits' slack |
| `MPCHorizonSuggestion` | Holds the horizons `suggest_mpc_horizon` suggests for an MPC |
| `MPCLimits` | Holds the limits an MPC takes at run time (MATLAB®'s online constraints), in physical units: on u, on Δu, on the outputs its `OutputLimits` lists, on the states its `StateLimits` lists, and on the disturbance estimate d̂ |
| `NoEstimator` | The estimator of a law that measures its state: none, an empty type, so a `[[no_unique_address]]` member of it takes no storage |
| `OperatingPointLimits` | Bounds an extremum-seeking controller's operating point û |
| `OutputLimits` | Bounds the listed plant outputs over the whole prediction horizon, soft by default |
| `PIDController` | Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it |
| `PIDGains` | Holds a PID's continuous-time gains, its setpoint weights, its derivative filter, and its tracking time |
| `PIDLimits` | Holds the limits of a PID law: on its command, on the command's move, and on its integral term |
| `PIDMode` | Picks the terms a `PIDController` computes |
| `PRController` | Runs a proportional-resonant (PR) controller, which tracks a sine at its resonance without steady-state error |
| `PRGains` | Holds a proportional-resonant law's gains, frequency, and tracking time, which `PRController` retunes at run time |
| `PRLimits` | Holds the limits of a PR law: on its command, on the command's move, and on its resonant terms |
| `PRSpec` | Sets a proportional-resonant controller's proportional gain, resonant gain, resonant frequency, and bandwidth |
| `RepetitiveConfig` | Holds a repetitive controller's configuration: its period, its learning gain, its robustness filter, and its phase lead |
| `RepetitiveController` | Runs a repetitive controller beside a base controller, and learns the correction that cancels a periodic error |
| `RepetitiveSpec` | Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter DC gain, and phase lead; Ts is passed beside it |
| `SMCController` | Runs a first-order sliding-mode controller, which drives the tracking error onto a line in the error and error-rate plane and holds it there |
| `SMCGains` | Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant input gain b₀, and boundary-layer thickness φ |
| `SMCLimits` | Holds the limits of an SMC law: on its command and on the command's move |
| `SmithPredictor` | Runs a Smith predictor: a primary controller on the plant's output with the dead time taken out of the feedback |
| `StateFeedback` | Runs a state-feedback law, `u = u − K·(x̂ − x )`, on the measured state or on an estimator's estimate of it |
| `STSMCController` | Runs a super-twisting controller, a sliding mode with a continuous command |
| `STSMCGains` | Specifies a super-twisting controller's gains k₁ and k₂, surface slope λ, linear gain k_lin, and smoothed-sign half-width φ |
| `STSMCLimits` | Holds the limits of a super-twisting law: on its command and on the command's move |
| `STSMCSpec` | Specifies a super-twisting controller by the bound L on the matched disturbance's rate, \|ḋ\| ≤ L |
| `SwitchedController` | Switches one command between three SISO controllers, a normal one, an experiment, and a backup, without a bump |
| `SwitchedLimits` | Holds the limits of a `SwitchedController`, on its command and on the command's move |
| `SwitchMode` | Names the law of a `SwitchedController` that drives the plant |
| `TerminalCost` | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it |
| `WarmStartActiveSetSolver` | Solves a tick's QP by the active set, starting from the last tick's: the default of `MPC` and `MHE` (+1 more overload) |

## Observers & estimators

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AdaptationGate` | Decides whether a new set of parameter estimates is safe to apply, from its confidence and its change |
| `AttitudeNoise` | Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its initial uncertainty |
| `Chirp` | Generates a chirp, a sine whose frequency sweeps from one value to another over a set time |
| `ChirpConfig` | Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law |
| `ChirpMode` | Selects how a chirp's frequency moves from its start to its end |
| `ChirpResult` | Design result for a chirp: its configuration, its period, and whether and why it failed. Chirp runs it |
| `ClassicalDOB` | Runs a classical disturbance observer, which estimates the disturbance at the plant's input and subtracts it from your controller's command |
| `ClassicalDOBResult` | Design result for the classical Pₙ⁻¹·Q disturbance observer |
| `ClassicalDOBSpec` | Sets the Q filter of a classical disturbance observer, as in `ClassicalDOBSpec{.q_bandwidth = 200.0}` |
| `ColumnsFrom` | Column i of a lower-trapezoidal E, its rows i…, from Γ: what triangularize() reads first at its step i, loaded there, so E is never copied whole |
| `ColumnsInPlace` | E as it is: triangularize() on an E whose every column is in place |
| `ComplementaryFilter` | Fuses a gyroscope's rates with an accelerometer's tilt to estimate an orientation (+1 more overload) |
| `ComplementaryResult` | Design result for a complementary filter: crossover time constant τ and status |
| `ComplementarySpec` | Sets a complementary filter's crossover by its time constant τ, where the rate hands over to the reading |
| `DOB` | Runs a first-order disturbance observer, which estimates a disturbance from the error of your model's prediction and subtracts it from the command |
| `DOBLimits` | Runtime limits of a disturbance observer: the box it clamps d̂ into |
| `DOBResult` | First-order disturbance observer design: its tuning, the per-sample innovation weight and leak it runs at Ts, its deadband and limits, and the status |
| `DOBSpec` | Tunes a first-order disturbance observer in physical units, by its bandwidth and its leak time |
| `DOBState` | Holds a DOB's memory between ticks: the estimate, the last innovation, and whether it has run |
| `ErrorStateJacobian` | Holds the transition F and the noise input G of one step of an error state |
| `ErrorStateKalmanFilter` | Runs an error-state Kalman filter, which estimates the small error of a state you integrate yourself |
| `ErrorStateKalmanFilterConfig` | Gives an ErrorStateKalmanFilter its process-noise density and its initial covariance |
| `ESKFOrientationFilter` | Runs an error-state Kalman filter that estimates an orientation and the gyroscope's bias from an IMU, with or without a magnetometer |
| `ESKFPredictFn` | Callable that returns one predict step's transition F, or F and G in an |
| `ESKFResult` | Error-state Kalman filter design: the process-noise density, the readings' covariance, the initial covariance, and whether and why it failed |
| `ESO` | Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped disturbance on it |
| `ESOGains` | Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀ |
| `ESOResult` | Extended-state observer design: the continuous gains β and the discrete ESO at Ts |
| `ExtendedKalmanFilter` | Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it at the estimate |
| `FactorRowReach` | reading_row_reach() of a C and a factor S, row by row: what a perfect row's test reads, as a function object |
| `FilteredSignal` | Holds one signal after a state-variable filter: its filtered value and first two derivatives |
| `FirstOrderPlantEstimator` | Estimates a first-order plant's gain K and time constant τ online, from its output and input samples |
| `FirstOrderPlantEstimatorConfig` | Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator; Ts is passed separately |
| `FirstOrderPlantEstimatorResult` | Design result for a first-order plant estimator: its RLS on y[k] = a·y[k−1] + b·u[k−1], its confidence scale, and whether and why it failed |
| `FixedGainObserver` | Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give |
| `FrequencyResponseEstimator` | Measures a plant's frequency response at a table of frequencies, from its input and output samples |
| `FrfFeatureKind` | Tells a peak of \|G\| (a resonance) from a valley (an anti-resonance) |
| `FrfFeatureResult` | The peaks and the valleys of a measured frequency response |
| `FrfMargins` | The stability margins of a measured open loop |
| `FrfPoint` | Holds one measured point G(j2πf) of a frequency response: its magnitude, phase, and coherence |
| `FrictionFitResult` | Result of a friction fit: the curve's parameters, the offset in the data, the residual, and whether and why the fit failed |
| `GivenRowReach` | Row sizes given as a vector, reach[m]: the UnscentedKalmanFilter's, from its sigma points |
| `Impulse` | Generates an impulse, a rectangular pulse of a set height and width, then 0 |
| `ImpulseConfig` | Sets an impulse's height and its width |
| `ImpulseResult` | Design result for an impulse: its configuration, the samples the pulse lasts at Ts, and whether and why it failed. Impulse runs it |
| `ImuSample` | Holds one IMU sample in the body frame |
| `InnovationDeadband` | Makes a disturbance observer ignore an innovation smaller than the threshold |
| `InsNavigator` | Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings |
| `InsNoise` | Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty |
| `InsState` | Holds a strapdown navigation state: orientation, velocity, position, and the IMU's biases |
| `KalmanFilter` | Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick |
| `KalmanNoise` | Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts |
| `LimitCycle` | Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled |
| `MadgwickFilter` | Runs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer by gradient descent |
| `MadgwickGains` | Gives the gain β of a Madgwick filter directly |
| `MadgwickResult` | Madgwick filter design: its gain β, and whether and why it failed |
| `MadgwickSpec` | Sets a Madgwick filter's gain from its gyroscope's measurement error |
| `MahonyFilter` | Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer |
| `MahonyGains` | Sets the proportional and integral gains of a Mahony filter, which act on the orientation error |
| `MahonyResult` | Mahony filter design: its gains Kp and Ki, and whether and why it failed |
| `MHE` | Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and holds the estimate inside limits |
| `MHELimits` | Runtime limits of a moving-horizon estimator: bounds on the states its StateLimits lists, in physical units and in the order of StateLimits::states, and with a disturbance model bounds on the disturbance estimate d̂, in d's units |
| `MHEResult` | Moving-horizon estimator design: the window QP's data, which `design::mhe` forms and `damp::MHE` runs on |
| `ModeExtractorConfig` | Sets which peaks and valleys the extraction keeps from a measured frequency response |
| `ModeExtractorResult` | The peaks or the valleys of a measured frequency response, at most MaxModes of them |
| `MultiSine` | Generates a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose |
| `MultiSineConfig` | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each |
| `MultiSineResult` | Design result for a multi-sine: its configuration, its period, and whether and why it failed. MultiSine runs it |
| `NavFrame` | Selects the local level navigation frame: NED or ENU |
| `ObserverGain` | Gives a filter's innovation gain M directly, in place of a noise or poles |
| `ObserverJordanPoles` | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective |
| `ObserverPoles` | Places a filter's error poles, in place of a KalmanNoise's Kalman gain |
| `ObserverResult` | A filter design: its discrete model, the innovation gain M, the predictor gain L = A·M, the error poles, and for a Kalman gain the noise and the steady-state covariance P |
| `OrientationEstimate` | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope |
| `ParameterDriftMonitor` | Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one |
| `ParameterDriftMonitorResult` | Design result for a residual drift monitor: its tuning, the per-sample weights of its two averages at Ts, its warm-up sample count, and whether and why it failed |
| `ParameterDriftMonitorSpec` | Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor |
| `ParameterLimits` | Projects a recursive least-squares parameter estimate θ into element-wise bounds after each update |
| `PRBS` | Generates a pseudo-random binary sequence, which switches a command between two opposite levels in a fixed, repeatable pattern |
| `PRBSConfig` | Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed |
| `PRBSResult` | Design result for a PRBS: its configuration, its length in chips, its period, and whether and why it failed. PRBS runs it |
| `Ramp` | Generates a ramp, which moves a command from 0 to a target at a constant rate and holds it there |
| `RampConfig` | Sets a ramp's target, its rate and how long the target is held |
| `RampResult` | Design result for a ramp: its configuration, its period, and whether and why it failed. Ramp runs it |
| `ReadingNoiseFactor` | A reading's noise covariance R factored for sqrt_measurement_update(): R = L Lᵀ, the reciprocals of L's pivots, and whether R is a covariance at all |
| `ReadingNoiseScale` | What whiten_reading() reads of a reading's noise factor L besides L: the reciprocal of each pivot and where the perfect rows end, taken once where L is set and not on every update |
| `RecursiveArrival` | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹ |
| `RelayAutotuneOutput` | What one tick of a RelayAutotuner returns: the command to apply, and the result once there is one |
| `RelayAutotuner` | Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives |
| `RelayAutotuneStatus` | The state of a relay test |
| `RelayLimits` | The limits a relay test takes at run time: the box its command is clamped into |
| `RelayTestResult` | A relay test's design: the relay, the experiment around it, and whether and why it failed |
| `RelayTestSpec` | Specifies the relay amplitudes and hysteresis for a relay-feedback experiment |
| `ResonantMode` | Holds one resonance or anti-resonance of a measured frequency response |
| `RLS` | Runs a recursive least-squares estimator, which fits a linear regression's NP parameters to one sample at a time |
| `RLSGains` | Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀ |
| `RLSLimits` | Runtime limits of a recursive least-squares estimator: the projection box applied to θ |
| `RLSResult` | Recursive least-squares design for NP parameters: its tuning, the forgetting factor at its period, the estimate it starts from, its box, and whether and why it failed |
| `RLSState` | An RLS runtime's state: the estimate, its covariance, and the last update's prediction, residual, and gain |
| `ScalarEstimate` | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope |
| `StateVariableFilter` | Runs a state-variable filter on several signals at once, for their filtered values and first two derivatives |
| `StateVariableFilterResult` | State-variable filter design: the filter's discrete model at Ts, which every signal shares, and whether and why the design failed |
| `StateVariableFilterSpec` | Sets a state-variable filter by the frequency of its triple pole |
| `Step` | Generates a single step of a command, held for a set time or until the plant's output settles |
| `StepConfig` | Sets a step's level, how long it is held, and when the plant's output counts as settled |
| `SteppedSine` | Generates a stepped sine, which runs a sine at one frequency after another from a table |
| `SteppedSineConfig` | Sets a stepped sine's table of frequencies, its amplitude, and how many cycles of each it runs |
| `SteppedSineResult` | Design result for a stepped sine: its configuration, its period, and whether and why it failed. SteppedSine runs it |
| `StepResult` | Design result for a step: its configuration, its period, and whether and why it failed. Step runs it |
| `StepTrain` | Generates a step train, which alternates a command between two opposite levels for a set number of cycles |
| `StepTrainConfig` | Sets a step train's two levels, how long each is held, and how many cycles it runs |
| `StepTrainResult` | Design result for a step train: its configuration, its period, and whether and why it failed. StepTrain runs it |
| `Timeout` | Sets the maximum duration a relay-feedback experiment may run before failing |
| `Tone` | Sets the amplitude, frequency, and phase of one sine in a multi-sine |
| `UnscentedKalmanFilter` | Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian |
| `UnscentedParams` | Sets where an UnscentedKalmanFilter's sigma points lie, and how they are weighted |
| `UpdateStatus` | What an estimator's last update did, its last_status(): taken, or refused with the estimate (and a filter's covariance) unchanged |

Functions

| Name | Description |
| --- | --- |
| `carlson_update` | Carlson's triangular update for row m of a whitened reading: S ← S T with T Tᵀ = I − f fᵀ/α, f = Sᵀc̃ᵀ the row of CS and α = 1 + fᵀf |
| `chirp` | Designs a chirp from its amplitude, its two frequencies, and its duration, at the sample period Ts |
| `cholesky_downdate` | Rank-one downdate of a factor: S ← the lower-triangular factor of S Sᵀ − v vᵀ, refused when that is not positive definite along every column v moves |
| `classical_dob` | Designs the classical disturbance observer of a continuous nominal plant sampled at Ts, with a Q filter of NQ first-order sections (+1 more overload) |
| `complementary` | Designs a complementary filter from its crossover time constant τ |
| `covariance_factor_or_identity` | The factor a filter starts from: of P when it is a covariance; otherwise refused under constant evaluation, and the identity at run time |
| `covariance_of_factor` | The covariance P = S Sᵀ of a lower-triangular factor S, exactly symmetric |
| `discretize_process_noise` | Computes the covariance that a continuous process noise adds to a sampled model over one period |
| `dob` | Designs a first-order disturbance observer updated every Ts, tuned in physical units by a bandwidth and a leak time |
| `enu_from_ned` | Converts a NED vector to ENU |
| `eskf_imu` | Designs an attitude filter for a gyroscope and an accelerometer, from the noise of the two sensors |
| `eskf_marg` | Designs an attitude filter for a gyroscope, an accelerometer, and a magnetometer, from their noise |
| `eso` | Designs an extended-state observer of a first- or second-order chain, every pole at −ωo, deployed at Ts |
| `extract_frf_features` | Finds at most MaxPeaks local maxima and MaxValleys local minima of \|G\| in the table |
| `extract_modes` | Finds at most MaxModes local maxima of \|G\| in the table, the highest first |
| `extract_valleys` | Finds at most MaxModes local minima of \|G\| in the table, the deepest first |
| `factorable_covariance` | Whether P is a covariance a filter can factor: positive semidefinite and finite, as semidefinite_factor() takes it |
| `first_order_plant_estimator` | Designs an online estimator of a first-order plant's gain K and time constant τ from (y, u) sampled every Ts |
| `fit_friction` | Fits Fc, Fs, vs, Fv, and an offset to the forces measured at a set of steady speeds |
| `gravity_nav` | Returns the gravity vector in the local level frame [m/s²] |
| `heading_from_baseline_nav` | Computes the heading [rad] of a baseline between two antennas, from north toward east |
| `impulse` | Designs an impulse from its height and its width, at the sample period Ts |
| `ins_aid_position` | Predicts the position of an antenna or a marker at a lever arm in the body frame |
| `ins_apply_correction` | Adds the filter's correction to x and resets the error state |
| `ins_error_jacobian` | Computes the transition of the 15-state error over one IMU step, on its sparsity pattern |
| `ins_eskf` | Designs the filter of a strapdown inertial navigator from the noise of its IMU and of a position reading |
| `ins_heading` | Computes the horizontal heading [rad] of a body axis, from north toward east |
| `ins_inject` | Adds the error state δx to the nominal INS state (right-multiplicative q) |
| `ins_predict` | Integrates one IMU sample into the nominal state and propagates the error covariance |
| `ins_update_heading` | Corrects the state with a heading reading, such as a dual-antenna baseline's or a compass's |
| `ins_update_orientation` | Corrects the state with an orientation reading, a body→nav quaternion |
| `ins_update_pose` | Corrects the state with a pose reading: the position, then the orientation |
| `ins_update_pose_heading` | Corrects the state with a position, then a heading. A refused position stops the update |
| `ins_update_position` | Corrects the state with a position reading, y = p + R·ℓ with the lever arm ℓ |
| `ins_update_velocity` | Corrects the state with a velocity reading at the IMU's origin (no lever arm) |
| `ins_update_zupt` | Corrects the state with a velocity of zero, while the IMU is known to be at rest (ZUPT) |
| `joseph_ap_entry` | Entry (i, l) of A P with A = I − K H: P(i, l) − Σₘ K(i, m) (H P)(m, l) |
| `joseph_ap_read_columns` | Row i of A P past its diagonal, in the columns H reads (the I-th of them each): the only ones the result reads there |
| `joseph_gain` | K = (S⁻¹ H P)ᵀ from S and H P by Cholesky on its pivots' reciprocals, into `K`: false if S is not positive definite, K then unchanged |
| `joseph_row_residual` | d(m) = (K R)(i, m) − row m of H times row i of A P, for each reading M |
| `joseph_update` | P ← (I − K H) P (I − K H)ᵀ + K R Kᵀ with K = P Hᵀ S⁻¹ and S = H P Hᵀ + R, for an H whose zeros and ones are known at compile time (+1 more overload) |
| `kalman` | Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE for the process noise Q and the measurement noise R (+1 more overload) |
| `madgwick` | Designs a Madgwick filter from the gain β you choose (+1 more overload) |
| `mahony` | Designs a Mahony filter from its proportional and integral gains |
| `margins_from_frf` | Finds the gain crossover and the phase crossover of the table, and the margin at each |
| `mechanize_step` | Integrates one raw IMU sample into the navigation state, less the state's biases |
| `mechanize_step_from_corrected` | Integrates one bias-corrected IMU sample into the navigation state (strapdown mechanization) |
| `mhe` | Designs a moving-horizon estimator on a discrete plant, a window QP over the last NH + 1 states with Q per step (+1 more overload) |
| `multi_sine` | Designs a multi-sine from its table of tones, at the sample period Ts |
| `ned_from_enu` | Converts an ENU vector to NED |
| `observer` | Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise, placed at z-plane error poles, or given (+1 more overload) |
| `parameter_drift_monitor` | Designs a drift monitor on a model's residual, which compares a fast average of it with a slow one, updated every Ts |
| `pattern_row_times_factor_column` | Row R of F times column J of the lower-triangular `S`: a term for each nonzero of the row at or below the diagonal of that column, and nothing else (+1 more overload) |
| `perfect_row_scale` | The scale of row m of a reading that has no noise of its own: 1/√(eps·‖f‖²), its noise taken at the rounding of its own prior variance ‖f‖² = c̃ P c̃ᵀ |
| `perfect_rows_end` | One past the last zero on the diagonal of a noise factor `L`: ReadingNoiseScale::perfect_end |
| `prbs` | Designs a PRBS from its level, its order, and its chip period, at the sample period Ts |
| `process_noise_factor` | A factor Γ of the process noise on the state, Γ Γᵀ = G Q Gᵀ, for sqrt_time_update() |
| `ramp` | Designs a ramp from its target, its rate, and its hold time, at the sample period Ts |
| `reading_noise_factor` | The factor of a reading's noise covariance R (positive semidefinite; only its lower triangle is read), or an invalid one when R is indefinite or not finite |
| `reading_noise_scale` | The scale of a noise factor L (lower triangular, a non-negative diagonal): ReadingNoiseScale |
| `reading_row_reach` | The size of the terms row m of C S is summed from, ‖\|C_m\|·\|S\|‖: what a perfect row's ‖f‖ is measured against, so that "zero" is the rounding of those terms and not a literal |
| `reading_row_times_factor` | Row M of C S into CS, its entries K |
| `reading_rows_times_factor` | Rows M of C S into CS |
| `reading_times_factor` | CS = C S for a lower-triangular S and a dense C (+1 more overload) |
| `reading_variance` | Computes the variance of one reading from its sensor's noise density, for the diagonal of KalmanNoise::R |
| `reflect_rows_below` | Apply row i's reflection of triangularize() to the rows below it: row k ← row k − s·v, with column i's sign turned when flip |
| `relay_test` | Designs a relay-feedback test that measures a plant's ultimate gain and period, and checks its relay, operating point, limit cycle, timeout, and actuator limits |
| `rls` | Designs a recursive least-squares estimator for NP parameters, updated every Ts |
| `runnable_covariance` | Whether a filter runs on P (a P₀, a process, or a reading noise): factorable_covariance, refused with bad_weights when it is not and the filter is constant-evaluated |
| `scale_whitened_row` | Row m scaled to unit noise by scale, ν(m) = v·scale: false if its 1 + ‖f‖² is not finite |
| `schroeder_multi_sine` | Designs a multi-sine from its table of tones with Schroeder's phases, at the sample period Ts |
| `semidefinite_factor` | The lower-triangular factor S of a positive semidefinite P, P = S Sᵀ, with a zero column where a pivot vanishes (+1 more overload) |
| `specific_force_at_rest` | Returns the specific force [m/s²] that an IMU at rest reads in a given orientation |
| `sqrt_add_noise` | S ← the lower-triangular factor of S Sᵀ + Γ Γᵀ, for a lower-triangular S and Γ: the time update with A = I, [S, Γ] triangularized in place with no product |
| `sqrt_measurement_update` | Measurement update of the factor and the estimate with a reading of innovation ν, output matrix C and noise covariance R = L Lᵀ (+1 more overload) |
| `sqrt_measurement_update_on_factor` | Measurement update of the factor and the estimate with a reading already on the factor: its innovation ν, CS = C S, and the factor L of its noise covariance |
| `sqrt_time_update` | Time update of the factor: S ← the lower-triangular factor of A S Sᵀ Aᵀ + Γ Γᵀ |
| `start_factor` | Start a filter's factor from `P0`: S its factor and true when P₀ is a covariance; otherwise S the identity and false at run time, refused under constant evaluation |
| `state_variable_filter` | Designs a third-order state-variable filter with its triple pole at a given frequency, deployed at Ts |
| `step` | Designs a step from its level, its hold times, and its settling tolerance, at the sample period Ts |
| `step_train` | Designs a step train from its level, its hold time, and its number of cycles, at the sample period Ts |
| `stepped_sine` | Designs a stepped sine from its table of frequencies, its amplitude, and its cycles per frequency, at the sample period Ts |
| `subtract_earlier_rows` | Row m of CS and of ν less the rows before it through L: the returned ν(m) − Σ L(m, j) ν(j), and CS(m, ·) − Σ L(m, j) CS(j, ·) in place |
| `times_factor_column_in_place` | Column J of A S into S, its rows `I`: the column computed whole first, since every row reads it |
| `times_factor_columns_in_place` | Columns J of A S into S |
| `times_factor_in_place` | S ← A S in place for a lower-triangular S: column j of the product reads column j of S only, so one column of scratch is all it takes (+1 more overload) |
| `triangularize` | [W E] Θ = [S 0] for an orthogonal Θ: W becomes the lower-triangular S with S Sᵀ = W Wᵀ + E Eᵀ, by Householder reflections, in place (+1 more overload) |
| `whiten_reading` | Whiten a reading in place with the factor L of its noise: each row of CS and of ν less the rows before it through L, then scaled to unit noise |
| `with_schroeder_phases` | Returns a multi-sine's configuration with the phase of each tone set by Schroeder's rule |

## Filters & signal conditioning

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `Biquad` | Runs a second-order IIR section, such as a notch or a band-pass |
| `BiquadCascade` | Runs an IIR filter of any order as second-order sections in series |
| `BiquadResult` | Holds the coefficients of a second-order section, which Biquad runs |
| `CutoffSpec` | Sets the cutoff of a first-order filter or a Butterworth filter |
| `Delay` | Delays a signal by a whole number of samples |
| `DelaySpec` | Sets the time delay that a Padé approximation models |
| `DSOGIPLL` | Locks to the phase and the frequency of an unbalanced or distorted three-phase signal's positive sequence |
| `EqualizerSpec` | Sets the frequency, the gain, and the quality factor of a peaking or shelving section |
| `ExactDifferentiatorResult` | Design result for an exact differentiator: its spec, its period, and whether and why it failed. RobustExactDifferentiator runs it |
| `ExactDifferentiatorSpec` | Sets an exact differentiator from a bound L on its signal's second derivative |
| `FirBandSpec` | Sets the length, the band, and the window of a band-pass or band-stop FIR |
| `FirFilter` | Runs a FIR filter, such as a low-pass with linear phase |
| `FirResult` | Holds the taps of a FIR filter, which FirFilter runs |
| `FirSpec` | Sets the length, the cutoff, and the window of a low-pass or high-pass FIR |
| `FirstOrderSection` | Runs a first-order IIR section, such as a high-pass (washout) or a low-pass |
| `FirstOrderSectionResult` | Holds the coefficients of a first-order section, which FirstOrderSection runs |
| `FirType` | Names the band a FIR design passes, for design::fir and matlab::fir1 |
| `FirWindow` | Names the window that shapes the truncated impulse response of a FIR design |
| `FrequencyLimits` | Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz |
| `Goertzel` | Measures a signal's amplitude and phase at one known frequency, over blocks of samples |
| `HarmonicAnalyzer` | Measures a signal's fundamental and its harmonics, with their total harmonic distortion, over blocks of samples |
| `LowPass` | Runs a low-pass of order N as one difference equation |
| `LowPassResult` | Holds the coefficients of a low-pass of order N as one difference equation, which LowPass runs |
| `MedianFilter` | Removes spikes from a signal by taking the median of its last N samples |
| `MovingAverage` | Averages the last N samples, which smooths a signal and removes a ripple with its harmonics |
| `MSTOGI` | Generates a signal's in-phase and quadrature pair about one frequency, the quadrature free of the input's DC offset |
| `NlmsFilter` | Runs a FIR filter that learns its weights from a desired signal (normalized LMS) |
| `NlmsSpec` | Sets the length and the adaptation rate of an NlmsFilter |
| `PLL` | Runs the phase-locked loop of a `design::pll`, its type deduced from the input the design locks to |
| `PLLResult` | Design result for a phase-locked loop: its spec, its period, its frequency band, its loop filter's PI design, the input it locks to, and whether and why it failed |
| `PLLSpec` | Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio |
| `PositiveSequence` | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input |
| `ResonanceSpec` | Sets the center and the quality factor of a notch, a band-pass, or an all-pass |
| `RobustExactDifferentiator` | Runs an exact differentiator, which estimates a signal's derivative without differencing its noise |
| `SecondOrderSectionsResult` | Holds an IIR filter as a cascade of second-order sections, which BiquadCascade runs |
| `SecondOrderSpec` | Sets the cutoff and the quality factor of a second-order low-pass or high-pass |
| `SinglePhase` | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis |
| `SinglePhasePLL` | Locks to the phase and the frequency of a single-phase signal |
| `SOGI` | Generates a signal's in-phase and quadrature pair about one frequency, which each tick sets |
| `SOGIFLL` | Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone |
| `SOGIFLLResult` | Design result for a SOGI-FLL: its spec, its period, its frequency limits, and whether and why it failed. SOGIFLL runs it |
| `SOGIFLLSpec` | Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks |
| `SOGISpec` | Sets a generalized integrator's center frequency and damping gain |
| `ThreePhase` | Locks a PLL to a balanced three-phase input, given as the phases [a, b, c] |
| `ThreePhasePLL` | Locks to the phase and the frequency of a balanced three-phase signal |

Functions

| Name | Description |
| --- | --- |
| `allpass` | Designs the continuous second-order all-pass, for an analysis in s (+1 more overload) |
| `bandpass` | Designs the continuous second-order band-pass, for an analysis in s (+1 more overload) |
| `comb_notch_window` | Returns the MovingAverage window that removes a ripple and all its harmonics |
| `continuous_lpf_exact_step` | Steps a continuous first-order low-pass exactly over a segment with its input held |
| `exact_differentiator` | Designs an exact differentiator, which estimates a signal's derivative without differencing its noise |
| `fir` | Designs a low-pass or a high-pass FIR from its cutoff (+1 more overload) |
| `highpass_1st` | Designs the continuous first-order high-pass, for an analysis in s (+1 more overload) |
| `highpass_2nd` | Designs the continuous second-order high-pass, for an analysis in s (+1 more overload) |
| `highpass_sections` | Designs a Butterworth high-pass of order N as a cascade of sections, which BiquadCascade runs |
| `highshelf` | Designs a high shelf from its corner, its gain, and its Q, which `Biquad` runs |
| `lowpass` | Designs the continuous Butterworth low-pass of order N, for an analysis in s (+1 more overload) |
| `lowpass_1st` | Designs the continuous first-order low-pass, for an analysis in s (+1 more overload) |
| `lowpass_2nd` | Designs the continuous second-order low-pass, for an analysis in s (+1 more overload) |
| `lowpass_sections` | Designs a Butterworth low-pass of order N as a cascade of sections, which BiquadCascade runs |
| `lowshelf` | Designs a low shelf from its corner, its gain, and its Q, which `Biquad` runs |
| `mstogi` | Designs the generator as a continuous-time state-space model (+1 more overload) |
| `negative_sequence_ab` | Computes the negative-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| `notch` | Designs the continuous notch, for an analysis in s (+1 more overload) |
| `pade_delay_1st` | Approximates a time delay by a first-order transfer function in s (+1 more overload) |
| `pade_delay_2nd` | Approximates a time delay by a second-order transfer function in s (+1 more overload) |
| `peaking` | Designs a peaking section from its center, its gain, and its Q, which `Biquad` runs |
| `pll` | Designs a phase-locked loop about a nominal frequency, its PI loop filter computed from the phase loop's natural frequency and damping ratio |
| `positive_sequence_ab` | Computes the positive-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| `second_order_sections` | Factors a transfer function in z into sections, which BiquadCascade runs (+1 more overload) |
| `sogi` | Designs the generator as a continuous-time state-space model (+1 more overload) |
| `sogi_fll` | Designs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone from a starting guess |
| `to_coeffs` | Converts a model with one state to the coefficients of a first-order section (+4 more overloads) |

## Trajectory value types

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `Jet` | Holds the position and its first N − 1 time derivatives of a scalar motion sample, d[k] = s⁽ᵏ⁾ |
| `TrajectoryBoundary` | Holds the position and its time derivatives through jerk at one endpoint of a polynomial trajectory |
| `TrajectoryLimits` | Holds the velocity, acceleration, deceleration, and jerk limits of a trapezoidal or S-curve motion profile |
| `TrajectoryState` | Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time |

Functions

| Name | Description |
| --- | --- |
| `factorial` | k! (exact for modest k in float/double; used up through nonic BVP / jets) |
| `falling_factorial` | Falling factorial i·(i−1)···(i−k+1) = i! / (i−k)! — the k-th derivative coefficient of tⁱ. Zero when i < k |

## Kinematics / pose

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `Pose` | Rigid-body pose: a translation and an orientation (unit quaternion) |
| `Translation3` | A 3-D translation — a thin Vec3 with domain-named conveniences |

## Motor control pack (if present)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `DqCommand` | Clamped dq voltage command from FOController::step |
| `FOController` | dq current regulator: PI + decoupling FF → clamped Vdq |
| `Modulator` | Thin scheme-holding wrapper for FOC / deploy paths |
| `PwmScheme` | Carrier-based three-phase VSI modulation scheme |
| `SvmDuties` | Result of a duty-map: half-bridge duties plus an over-modulation flag |
| `TorqueSpeedPoint` | One sample of the SPM torque–speed envelope (MTPA i_d=0 branch) |

Functions

| Name | Description |
| --- | --- |
| `constant_power_torque_limit` | Constant-power torque ceiling Tₘₐₓ = P_rated / \|ω\| |
| `current_loop_pi` | The PI of an R–L current loop 1/(L s + R) at the bandwidth ω_c, deployed at `Ts`: design::pid of the gains Kp = ω_c·L, Kᵢ = ω_c·R |
| `decoupling_feedforward` | Decoupling + back-EMF feedforward at R = 0 (reference currents) |
| `dpwm_zero_sequence` | DPWM zero-sequence for a chosen discontinuous scheme |
| `duties_from_phase_voltages` | Map phase voltages + zero-sequence to clamped half-bridge duties |
| `flux_from_Kv` | λ from Kᵥ via torque_constant_from_Kv |
| `flux_from_torque_constant` | λ from datasheet Kₜ (amplitude / peak-per-phase convention) |
| `iq_from_torque` | i_q = T_e / Kₜ for id = 0 |
| `linear_modulation_voltage` | Peak phase voltage at the linear SVPWM hexagon limit |
| `max_iq` | Max positive i_q for an SPM (i_d = 0) at electrical speed |
| `max_torque_at_speed` | SPM max-torque point at a mechanical speed (i_d = 0 only) |
| `modulation_duty_cycles` | Carrier-based VSI duty cycles from an αβ voltage command |
| `modulation_index` | Modulation index relative to the linear SVPWM circle |
| `modulation_zero_sequence` | Zero-sequence for any PwmScheme |
| `motor_constant` | Motor constant Kₘ = Kₜ / √R [Nm/√W] |
| `six_step_duty_cycles` | Classical six-step (full-wave) duty pattern from the αβ angle |
| `six_step_fundamental_voltage` | Six-step (square-wave) fundamental peak phase voltage |
| `steady_state_vdq` | Steady-state Vdq (rotor frame) |
| `steady_state_voltage_magnitude` | \|Vdq\| at a steady-state operating point |
| `svm_duty_cycles` | Space-vector PWM duty cycles from an αβ voltage command |
| `svpwm_zero_sequence` | Min-max zero-sequence injection for space-vector PWM |
| `thipwm_zero_sequence` | Third-harmonic injection (THIPWM) zero-sequence — 1/6 of fundamental |
| `torque` | Electromagnetic torque of an SPM (i_d = 0): T_e = Kₜ i_q |
| `torque_constant_from_flux` | Kₜ = 1½ p λ [Nm/A] (amplitude-invariant) |
| `torque_constant_from_Kv` | Kₜ from hobby Kᵥ [RPM/V] (peak line-to-line / bus-volt sense) |
| `torque_speed_envelope` | Fixed table of SPM torque–speed envelope samples (host / LUT bake) |
| `voltage_circle_radius` | SVPWM voltage-circle radius Vₘₐₓ = m · Vdc / √3 |

## Embedded helpers (controls-adjacent utilities)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AdaptiveLut1D` | Updates the values of a 1-D lookup table online from measurements, with the breakpoints fixed |
| `AdaptiveLut2D` | Updates the values of a 2-D lookup table online from measurements, with the grid fixed |
| `AdaptOutOfRange` | Selects what AdaptiveLut1D and AdaptiveLut2D do with a sample outside the breakpoint span |
| `AffineCal` | Converts a raw reading to an engineering value with `y = gain·x + offset` |
| `AnalogCrossMode` | Names how two redundant analog channels relate in engineering units |
| `AnalogCrossResult` | Holds the value and the status that cross_check_analog returns |
| `AnalogCrossStatus` | Names the outcome of comparing two redundant analog channels |
| `AnalogInput` | Reads one analog sensor: checks the raw reading against its range and fault bands, then calibrates it to engineering units |
| `AxisInput` | Shapes a joystick or RC stick reading into a command |
| `AxisPosition` | Holds the position of a rotary or linear axis as an exact count together with its scale |
| `BLINK` | Generates a square wave while enabled, with separate on and off times (the BLINK flasher) |
| `Bounds` | Limits each channel of a vector to a closed interval |
| `Button` | Debounces a momentary push-button and reports its press and release edges and a long press |
| `ConstantInertiaFeedforward` | Computes the torque feedforward of each axis of a decoupled drivetrain from its motion state |
| `Counter` | Counts rising edges up on one input and down on another |
| `CTD` | Counts rising edges down from a preset and signals when the count reaches 0 (the CTD down-counter) |
| `CTU` | Counts rising edges up from 0 and signals when the count reaches a preset (the CTU up-counter) |
| `CTUD` | Counts rising edges up and down and signals at the preset and at 0 (the CTUD up-down counter) |
| `Debounce` | Rejects contact bounce and brief glitches: the output adopts the input only after the input has differed from the output for the stable time |
| `DemandLimit` | Caps what the outer terms of a state-feedback law may ask of one of its states, as an outer loop's limit does in a cascade |
| `DFF` | Captures a data bit on each rising edge of a clock and holds it (a D flip-flop) |
| `DLATCH` | Passes a data bit through while enabled and holds it otherwise (a transparent D latch) |
| `DrivePair` | Holds the left and right commands of a two-track drive |
| `EncoderGate` | Checks encoder readings before they reach the tracker, and drops the bad ones |
| `EncoderGateConfig` | Sets how far a reading may be from the prediction, and when an EncoderGate reports a fault or locks onto a new position |
| `EncoderTracker` | Tracks an encoder's position and smoothed speed from absolute counts |
| `EncoderTrackerResult` | Design result for an encoder tracking loop: its bandwidth, its gains kₚ and kᵢ, its period, its starting state, whether it interpolates position, and whether and why it failed |
| `EncoderTrackerSpec` | Sets an encoder tracking loop by its bandwidth |
| `EncoderVerdict` | Says what an EncoderGate did with a reading |
| `Extrapolation` | Selects what a Lut1D, Lut2D, or Lut3D query beyond its breakpoints returns |
| `F_TRIG` | Detects a falling edge on its input (the F_TRIG block) |
| `FallingEdge` | Detects a falling edge: returns true on the tick x goes from true to false |
| `HolonomicOutput` | Holds the four wheel commands of a mecanum or omni drive in the X configuration |
| `Hysteresis` | Compares a signal with separate on and off thresholds, so noise on a crossing does not chatter the output (a Schmitt trigger) |
| `InterpolatePosition` | Makes an encoder tracker's position() return the loop's sub-count estimate, in place of the last reading extrapolated by the speed |
| `Interpolation` | Selects how Lut1D interpolates between breakpoints (a 2-D table stays bilinear; SplineSurface gives a C¹ grid) |
| `Latch` | Holds a bit that is set by one input and cleared by another |
| `Lut1D` | Interpolates a value from a table of increasing breakpoints in one dimension |
| `Lut2D` | Interpolates a value bilinearly from a grid of breakpoints in two dimensions |
| `Lut3D` | Interpolates a value trilinearly from a grid of breakpoints in three dimensions |
| `OffDelayTimer` | Delays the falling edge of a signal: the output goes true as soon as the input is true and stays true until the input has been false for the delay |
| `OnDelayTimer` | Delays the rising edge of a signal: the output goes true once the input has been true for the delay, and false as soon as the input is false |
| `Periodic` | Fires once per elapsed period |
| `PhaseUnwrapper` | Counts whole periods from successive phase readings, without a hardware counter |
| `PulseTimer` | Emits an output pulse of fixed width on each rising edge of its input, ignoring edges during the pulse (not retriggerable) |
| `QuadMode` | Selects how many edges of the A and B channels a decoder counts per cycle |
| `QuadratureDecoder` | Decodes the A and B channels of an incremental encoder into a signed position, in software |
| `R_TRIG` | Detects a rising edge on its input (the R_TRIG block) |
| `RangeMonitor` | Classifies an analog reading as valid, out of range, or a wire fault (NAMUR NE43 pattern) |
| `RedundantAnalogPair` | Reads two redundant analog sensors and cross-checks them, with the same slope or an opposite slope |
| `RisingEdge` | Detects a rising edge: returns true on the tick x goes from false to true |
| `RS` | Holds a bit that is set by S and cleared by R, with reset dominant (the RS latch) |
| `ServoAxis` | Converts between one axis's joint units and its drive (motor) units |
| `ServoBank` | Maps a synchronized multi-axis TrajectoryState array to drive commands in one call |
| `ServoCommand` | Holds the position, velocity, and torque setpoints of one servo drive axis |
| `SignalRange` | Holds the measuring span and the wire-fault limits of an analog input (NAMUR NE43 pattern) |
| `SignalStatus` | Names the band of an analog input: in span, saturated, or a wire fault |
| `SinCosCalibration` | Holds the gain and offset trims of a sine and cosine channel pair |
| `SinCosSample` | Holds one decoded sine and cosine sample: the phase in the period and the signal's amplitude |
| `SlewLimiter` | Limits how fast a value may follow its target |
| `SplineSurface` | Interpolates a smooth surface through a grid of values with a Catmull-Rom spline |
| `SR` | Holds a bit that is set by S and cleared by R, with set dominant (the SR latch) |
| `Stopwatch` | Accumulates elapsed time and reports the total since the last reset |
| `TFF` | Toggles its output on each rising edge of its input (a T flip-flop) |
| `Thermistor` | Converts the measured resistance of an NTC thermistor to a temperature |
| `ThermistorResult` | Holds the Steinhart-Hart coefficients of an NTC thermistor and whether the fit succeeded |
| `Timeout` | Expires once a duration of time has elapsed |
| `TOF` | Delays the falling edge of a signal by a preset time (the TOF off-delay timer) |
| `Toggle` | Flips its output on each rising edge of the input (a T flip-flop) |
| `TON` | Delays the rising edge of a signal by a preset time (the TON on-delay timer) |
| `TP` | Generates a pulse of a preset duration on a rising edge of its input (the TP pulse timer) |

Functions

| Name | Description |
| --- | --- |
| `catmull_1d` | Evaluates a non-uniform Catmull-Rom (cubic Hermite) curve through values at increasing breakpoints |
| `classify_range` | Classifies x against the valid span and the wire-fault limits of range |
| `combine_quadrature` | Combines a quadrature counter with the phase inside the period into an absolute position |
| `cross_check_analog` | Compares two calibrated readings of redundant sensors and returns their agreed value, or why there is none |
| `deadband` | Applies a dead zone over `[lower, upper]`, as Simulink®'s Dead Zone block does (+1 more overload) |
| `decode_sincos` | Decodes a sine and cosine pair into its phase and its amplitude |
| `differential_drive` | Mixes a throttle and a turn command into left and right track commands, as a differential (tank) drive does |
| `encoder_tracker` | Designs an encoder PLL's gains from its bandwidth, and certifies the loop stable at the period between readings |
| `expo` | Applies the response curve `y = (1−k)·x + k·x³` (RC "expo") |
| `h_pattern` | Passes each lever of a two-lever (H-pattern) drive to its own track, with no mixing |
| `holonomic_drive` | Mixes a body-frame velocity command into the four wheel commands of a mecanum or omni drive |
| `inverse_deadband` | Adds an offset to a command to overcome a physical dead zone, with separate offsets for negative and positive commands (+1 more overload) |
| `inverse_deadband_sine` | Adds a sine-shaped boost to a command to overcome a dead zone, reaching full boost once the command's magnitude is at least the width |
| `inverse_deadband_soft` | Adds a smooth boost to a command to overcome a dead zone, shaped by soft_sign (a tanh-like Coulomb boost) |
| `inverse_lerp` | Returns the fraction t such that `lerp(a, b, t) == x` |
| `is_fault` | Returns true for a wire fault (FaultLow or FaultHigh), which is not a real reading |
| `is_usable` | Returns true if a channel reading may still be used, in span or saturated |
| `is_valid` | Returns true only for the in-span status |
| `iso_c_drive` | Mixes a throttle and a curvature command into left and right track commands, as the ISO-C single-stick travel control does |
| `lerp` | Interpolates linearly between a and b by the fraction t |
| `LIMIT` | Clamps in to [mn, mx] (the LIMIT selection function) |
| `linear_screw` | Builds a ServoAxis for a linear axis driven by a leadscrew or belt |
| `lut_segment` | Returns the index of the interpolation segment that contains x |
| `MUX` | Selects input k of N, counting from 0 (the MUX multiplexer function) |
| `poly_horner` | Evaluates a polynomial at x by Horner's method |
| `rescale` | Maps x linearly from the input range onto the output range |
| `rotary_gearbox` | Builds a ServoAxis for a rotary joint behind a gearbox |
| `scaled_deadband` | Applies a center dead zone and rescales the remaining range back to full span |
| `SEL` | Selects in1 if g is true, else in0 (the SEL binary selection function) |
| `soft_sign` | Returns a smooth sign of x, x / √(x²+ε²), in (−1, 1) |
| `steer_map` | Mixes a throttle and a turn command into track commands through a steering curve you supply |
| `steinhart_hart` | Fits the Steinhart-Hart equation of an NTC thermistor to three calibration points |
| `thermistor_beta` | Fits the Beta model of an NTC thermistor from one calibration point and the material constant β |
| `two_point_cal` | Builds the AffineCal that passes through two `(raw, engineering)` points |
| `wrapped_delta` | Computes the signed difference between two readings of an unsigned counter, correct when the counter wraps between them |

## Frequency-domain analysis (host)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `BodeResult` | Bode plot data for a SISO system |
| `CommandInfo` | What an actuator sees of a command over a window |
| `DiskMarginResult` | Disk margin of a SISO loop: the disk size α and the gain and phase margins it guarantees |
| `ErrorInfo` | A response's error against a constant reference over a window, e = y − r |
| `FrequencyPoint` | Single-point frequency response result |
| `GangOfFourResult` | Gang of four of a loop u = C(r − y): S, T, PS, and CS, each a state-space model on the closed loop's states |
| `GangOfSevenResult` | Gang of seven of a two-degree-of-freedom loop u = K[r; y]: the gang of four of its feedback path plus the reference responses |
| `HinfNormResult` | H∞ norm of a stable system and the frequency of its peak |
| `ImpedanceResult` | Result of impedance frequency response evaluation |
| `LoopDiskMarginResult` | Loop-at-a-time disk margins of a square MIMO loop: one SISO disk margin per channel |
| `LoopResponseResult` | Open-loop and closed-loop frequency response package |
| `LoopSummary` | Compact loop summary metrics for quick stability/robustness checks |
| `LsimResult` | Result of a single-trajectory simulation: time, output, and state history |
| `MiddlebrookResult` | Result of Middlebrook minor loop gain analysis |
| `NicholsPoint` | Single-point Nichols chart sample (open-loop phase vs magnitude) |
| `NicholsResult` | Nichols chart locus across a frequency sweep |
| `NyquistPoint` | Single-point Nyquist response data |
| `NyquistResult` | Nyquist response data across a frequency sweep |
| `PoleInfo` | Natural frequency and damping ratio for each pole |
| `PoleZeroMap` | Poles and zeros of a system, for pole-zero plotting |
| `RecoveryBand` | The error a response counts as recovered within, in error_info: `{.error = 0.5}` |
| `ResponseInfo` | Transient characteristics of an arbitrary response signal |
| `RootLocusResult` | Root-locus data: closed-loop poles along a gain grid |
| `SettlingBand` | The band a response settles into, about its final value, in the measures that take one: `{.fraction = 0.05}` |
| `SigmaPoint` | Singular values of G(jω) at one frequency |
| `SigmaResult` | Singular-value frequency response over a grid |
| `StateIndex` | State index of a run, in place of an output's index in the measures of a run |
| `StepInfo` | Step-response characteristics of a single output signal |
| `TimeResponse` | Multi-channel time-domain response sampled on a time grid |

Functions

| Name | Description |
| --- | --- |
| `arange` | Half-open arithmetic range [start, stop) with step step (+2 more overloads) |
| `bode` | Compute Bode plot data for a SISO state-space system (+2 more overloads) |
| `canonical_phase_margin` | Normalize phase margin to (-180, 180] |
| `command_info` | What the actuator sees of a run's command over a window: its peak, travel, reversals, and time on its limits |
| `damp` | Compute natural frequency and damping for each pole |
| `dcgain` | Compute DC gain of a continuous-time system |
| `disk_margin` | Disk margin of a SISO loop L under unity negative feedback |
| `error_info` | How far a run's channel strays from r over a window, and when it is back: a disturbance's rejection |
| `frf_s_or_z` | FRF evaluation point: jω (continuous) or e^{jωTs} (discrete) |
| `gain_margin_unwrapped` | Find the gain margin using the unwrapped phase trajectory |
| `gang_of_four` | Gang of four of a plant P and a controller C on the error, u = C(r − y) |
| `gang_of_seven` | Gang of seven of a plant and a two-degree-of-freedom controller u = K[r; y] |
| `geomspace` | Geometric sequence from start to end (endpoint values, not exponents) (+1 more overload) |
| `impedance` | Compute impedance frequency response from a SISO impedance transfer function |
| `impedance_from_admittance` | Compute impedance frequency response from a SISO admittance system |
| `impulse` | Impulse response of a (MIMO) state-space system (+1 more overload) |
| `initial` | Initial-condition (free) response of a (MIMO) state-space system |
| `linspace` | num evenly spaced values from start to end inclusive (+1 more overload) |
| `loop_at_a_time_disk_margin` | Loop-at-a-time disk margins of a square MIMO loop L under unity negative feedback |
| `loop_metrics` | One-call loop analysis: compute L/S/T response and return compact metrics (+1 more overload) |
| `loop_response` | Compute open-loop L, sensitivity S, complementary sensitivity T, and Nyquist data (+1 more overload) |
| `lsim` | Forced time response of a (MIMO) state-space system to an input signal (+1 more overload) |
| `middlebrook` | Middlebrook stability analysis of a cascaded source and load from their impedances |
| `nichols` | Build Nichols points from existing Bode data (+2 more overloads) |
| `norm_h2` | H2 norm of a state-space system |
| `norm_hinf` | H∞ norm of a stable state-space system, sup σ̄(G) over the imaginary axis or the unit circle, and its frequency |
| `nyquist` | Compute Nyquist data for a SISO state-space system (+1 more overload) |
| `phase_margin_unwrapped` | Find the phase margin using the unwrapped phase trajectory |
| `poles` | Compute open-loop poles (eigenvalues of A matrix) |
| `poly_roots` | Roots of a polynomial given highest power first (MATLAB® `roots`) |
| `pzmap` | Pole-zero map of a SISO transfer function (MATLAB® `pzmap(tf)`) (+2 more overloads) |
| `response_info` | Transient characteristics of a run's channel over a window: its extremes and its settling to y_final (+1 more overload) |
| `rlocus` | Root locus of a SISO state-space plant over an explicit gain grid (+1 more overload) |
| `sigma` | Singular-value frequency response of a (possibly MIMO) state-space system (+1 more overload) |
| `step` | Step response of a (MIMO) state-space system (+1 more overload) |
| `step_info` | Step-response characteristics of a run's channel over a window, the step at its start (+2 more overloads) |
| `summarize_loop_response` | Summarize loop_response() results into one compact metrics struct |
| `unwrap_phase_deg` | Unwrap phase data in degrees to avoid +/-180 discontinuities |

## Simulation / SIL harness (host)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AdaptiveOptions` | Options for adaptive-step ODE integration |
| `AdaptiveStepIntegrator` | Integrator that reports a genuine embedded local-error estimate |
| `AdaptiveStepSolver` | Adaptive-step ODE solver |
| `BackwardEuler` | Backward Euler integrator |
| `BDF2` | Backward Differentiation Formula 2 (BDF2) integrator |
| `CachedZoh` | Cached discrete ZOH maps Ad, Bd for step size h |
| `Case` | A value with a name: a plant of a sweep, its measures, or a run on a figure |
| `Discrete` | Discrete-time integrator (no integration, just one step) |
| `DP45` | Dormand-Prince 5(4) adaptive integrator — the ode45 pair |
| `ErrorTolerance` | Scalar-or-vector local-error tolerance for adaptive ODE control |
| `EventSimConfig` | Configuration for event-driven hybrid / multi-rate style runs |
| `Exact` | Exact integrator for LTI systems |
| `FixedStepSolver` | Fixed-step ODE solver |
| `ForwardEuler` | Forward Euler integrator |
| `Heun` | Heun's method (Improved Euler, RK2) integrator |
| `HybridEventAction` | Action applied when an event fires (after Exact advance to the event time) |
| `HybridSimulationResult` | Result of a piecewise-LTI hybrid simulation |
| `IntegrationResult` | Result of an integration step |
| `LogPolicy` | How often to record samples along a hybrid trajectory |
| `LogStride` | Records every n-th integration step of a sampled simulation, and the last of each control period |
| `NoisyOutput` | An output map whose readings carry Gaussian noise: what noisy returns |
| `PiecewiseLTI` | Plant: NModes continuous LTI pieces (same state/input/output dimensions) |
| `RandomSource` | A seeded source of uniform and Gaussian numbers, the same stream on every toolchain |
| `Recorder` | Records a tick's internal signals by name: a sampled simulation hands it to a tick that takes one |
| `RK23` | Bogacki-Shampine 2(3) adaptive integrator |
| `RK3` | Classical 3rd-order Runge-Kutta (RK3) integrator |
| `RK4` | Classical 4th-order Runge-Kutta (RK4) integrator |
| `Signal` | A signal recorded from inside a tick: a value each time the tick wrote it |
| `SignalNames` | The names of a run's states, outputs, and inputs, for a CSV's header and a figure's legend |
| `SimulationPlotOpts` | What plot_simulation names and draws beside the runs' own traces |
| `SimulationResult` | Result of a closed-loop simulation |
| `SisoReferenceAdapter` | Adapt a SISO `step(r, y)` controller for callables that want `u = f(y)` or `u = f(t, y)` (the older simulate contracts) |
| `SolveResult` | Result of an ODE solve operation |
| `Sweep` | The measures of each case of a sweep, named as the cases are |
| `SymplecticEuler` | Semi-implicit (symplectic) Euler for mechanical systems |
| `TickJitter` | Fires each tick of a sampled simulation late, by a seeded random time up to a peak |
| `Tolerance` | A parameter of a plant that varies about its nominal value, its ends relative to it |
| `Trapezoidal` | Trapezoidal (Tustin) integrator |
| `TRBDF2` | TR-BDF2 composite integrator with an embedded error estimate (the ode23tb scheme) |
| `TwoRateSimulationResult` | Result of a two-rate cascade simulation |
| `XyPlotOpts` | Optional axis framing for plot_xy |
| `XySeries` | One series for a planar (x, y) scatter / path plot |

Functions

| Name | Description |
| --- | --- |
| `adaptive_solve` | Adaptive-step solve in one call |
| `apply_wet_plotly_shell` | Apply damp's full-window HTML shell to plotlypp-generated markup |
| `bodemag` | Plot a magnitude-only Bode diagram (log frequency, dB magnitude) |
| `bodeplot` | Plot magnitude and phase Bode subplots |
| `corners` | The 2ⁿ corner plants of a table of n tolerances: every parameter at one end or the other |
| `exact_lti_step` | Exact open-loop step of a single continuous LTI system |
| `extract_channel` | Extract the i-th element from each vector entry into a std::vector |
| `fires_at` | True when base tick tick is a firing instant for divisor |
| `fixed_solve` | Fixed-step solve in one call |
| `impulseplot` | Plot an impulse response, one trace per input/output pair |
| `locate_zero_crossing_exact` | Locate a state zero-crossing of g(x) on an Exact LTI segment |
| `lsimplot` | Plot a forced (lsim) simulation, one trace per output |
| `nicholsplot` | Plot a Nichols chart (open-loop phase vs magnitude) with M-circle grid |
| `noisy` | An output map read with Gaussian noise of standard deviation sigma per reading |
| `nyquistplot` | Plot a Nyquist locus with the -1 critical point marked |
| `panel_color` | Plotly default colorway entry for index i within a single subplot |
| `panel_legend` | Per-panel legend box just right of a stacked subplot band |
| `panel_legend_id` | Legend id for subplot row (1-based): "legend", "legend2", … |
| `panel_x_domain` | Horizontal domain for stacked multi-panel x-axes |
| `plot_bode` | Plot Bode magnitude and phase as subplots |
| `plot_line` | Simple line plot of time vs value |
| `plot_simulation` | Plot simulation runs, overlaid, with subplots for states, outputs, inputs, and recorded signals (+2 more overloads) |
| `plot_step` | Plot step response data |
| `plot_xy` | Multi-series planar scatter (true 2-D path / locus) (+1 more overload) |
| `plots_root_for` | Walk up from dir until a directory named "plots" is found |
| `pzplot` | Plot a pole-zero map on the complex plane (poles as ×, zeros as ○) |
| `quantize` | ADC reading of x: x rounded to the nearest multiple of lsb, then clamped to [lo, hi] |
| `rlocusplot` | Plot a root locus (closed-loop poles vs gain) on the complex plane |
| `samples` | Seeded samples of a table of tolerances: each parameter uniform between its ends, independent of the others |
| `sigmaplot` | Plot singular-value frequency response (log frequency, dB) |
| `simulate` | Simulate a nonlinear plant with a controller in closed loop |
| `simulate_cached_zoh` | Simulate a continuous LTI plant with fixed ZOH step and held input (+1 more overload) |
| `simulate_cached_zoh_multirate` | Multi-rate ZOH: held control samples, dense plant samples for plotting |
| `simulate_discrete` | Simulate a discrete-time system with a controller |
| `simulate_discrete_nonlinear` | Simulate a discrete-time nonlinear plant with a controller |
| `simulate_lti` | Simulate a continuous LTI system with a controller |
| `simulate_lti_siso` | SIL: continuous SISO LTI plant under a sampled SISO controller with constant reference |
| `simulate_multirate` | Multi-rate closed-loop simulation: one control step per base tick, which schedules its own laws |
| `simulate_piecewise_lti` | Simulate a piecewise-LTI plant with Exact integration between events |
| `simulate_sampled` | Simulate a continuous plant under a discrete (sampled) controller — multi-rate |
| `simulate_state_feedback` | Simulate a nonlinear plant with state-feedback controller |
| `simulate_two_rate` | Two-rate cascade: outer reference law + inner plant-input law |
| `simulate_two_rate_lti` | Two-rate cascade on a continuous LTI plant (A, B, C, D) |
| `siso_ref` | Build a SisoReferenceAdapter for a SISO `step(r, y)` controller |
| `stepplot` | Plot a step response, one trace per input/output pair |
| `sweep` | Runs run on every case and keeps what it returns, named |
| `to_double_vector` | Convert std::vector<T> to std::vector |
| `to_std_vector` | Convert a ColVec<N,T> to std::vector for plotlypp |
| `write_csv` | Writes a run as a CSV: a header row with the signals' names, then a row per recorded sample |
| `write_html` | Write a plotlypp figure to HTML with damp's shell (prefer over writeHtml) |
| `write_npy` | Writes a run as one (samples, signals) float64 array, its columns those of write_csv without their names |
| `write_npy_f64` | Write a C-order float64 array as a .npy file |

## MATLAB®-style aliases (host)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AllMarginResult` | All classical margins including delay margin (superset of margin) |
| `MarginResult` | Gain/phase margins and their crossover frequencies |

Functions

| Name | Description |
| --- | --- |
| `acker` | Single-input pole placement (MATLAB®'s acker) |
| `allmargin` | Gain, phase, and delay margins of a SISO loop over a frequency grid |
| `balreal` | MATLAB® short alias for design::balanced_realization |
| `balred` | MATLAB® short alias for design::balanced_reduction to NR states |
| `bandwidth` | -3 dB bandwidth of a SISO system over a frequency grid |
| `c2d` | MATLAB® interface function c2d to discretize a continuous-time state-space system (+2 more overloads) |
| `canon` | MATLAB® canon(sys) / canon(sys, 'modal'): real modal canonical form and its transform (+1 more overload) |
| `ctrb` | MATLAB® short alias for controllability_matrix (+1 more overload) |
| `ctrbf` | MATLAB® ctrbf(A, B, C): controllability staircase form, its orthogonal transform, and rank |
| `d2d` | MATLAB® d2d: resample a ZOH-discrete model to a new sample time |
| `diskmargin` | Disk margin of a SISO loop (+1 more overload) |
| `dlqe` | Discrete linear-quadratic estimator from matrices (MATLAB®'s dlqe) |
| `dlqr` | Discrete-time Linear-Quadratic Regulator design (MATLAB®'s dlqr) |
| `dlyap` | MATLAB® alias for the discrete Lyapunov solve AXAᵀ−X+Q=0 |
| `dlyapchol` | MATLAB® alias for the Cholesky factor of the discrete Lyapunov solution (X = RᵀR) |
| `eig` | MATLAB® short alias for the eigenvalues of a square matrix |
| `estim` | Form the state estimator from a plant and an estimator gain |
| `expm` | MATLAB® short alias for the matrix exponential (mat::expm) |
| `eye` | Create an identity matrix of size n x n |
| `fir1` | MATLAB®'s fir1(n, Wn): a window-method FIR of order n, n + 1 taps, at the cutoff (+1 more overload) |
| `gram` | MATLAB® alias for the controllability/observability Gramian of a system |
| `hankelsv` | MATLAB® short alias for design::hankel_singular_values |
| `hinfnorm` | MATLAB® alias for the H∞ system norm [ninf, fpeak] = hinfnorm(sys, tol) |
| `isstable` | Stability predicate for a state-space model (+1 more overload) |
| `kalmd` | Discrete Kalman estimator for a continuous plant and continuous noise (MATLAB®'s kalmd) |
| `linmod` | MATLAB®-style nonlinear linearization about an operating point |
| `logm` | MATLAB® short alias for the principal matrix logarithm (mat::log) |
| `logspace` | n points from 10ᵃ to 10ᵇ, logarithmically spaced (decade exponents, as MATLAB®'s) |
| `lqg` | Linear-Quadratic-Gaussian regulator design |
| `lqgreg` | Combine separate Kalman filter and LQR designs into an LQG controller (+1 more overload) |
| `lqgtrack` | Linear-Quadratic-Gaussian design with integral action for tracking (+2 more overloads) |
| `lqi` | Linear-Quadratic Integral design for tracking (+2 more overloads) |
| `lqr` | Continuous-time LQR design (MATLAB®'s lqr) |
| `lqrd` | Sampled-data LQR from a continuous plant: ZOH dynamics + Van Loan cost (MATLAB®'s lqrd) (+1 more overload) |
| `lqry` | Output-weighted continuous LQR (state cost Q = Cᵀ Q_y C) (+1 more overload) |
| `lsiminfo` | Transient characteristics of a signal: analysis::response_info |
| `lyap` | MATLAB® alias for the continuous Lyapunov solve AX+XAᵀ+Q=0 |
| `lyapchol` | MATLAB® alias for the Cholesky factor of the continuous Lyapunov solution (X = RᵀR) |
| `make1DOF` | Force 1-DOF setpoint weights on a PID design result (b=c=1) |
| `make2DOF` | Apply 2-DOF setpoint weights on a PID design result |
| `margin` | Gain and phase margins of a SISO loop over a frequency grid |
| `minreal` | MATLAB® short alias for design::minreal, with its default tolerance √ε |
| `modred` | MATLAB® short alias for design::eliminate_states (0-based indices) |
| `norm` | MATLAB® alias for the H2 system norm norm(sys,2) |
| `null` | MATLAB® short alias for an orthonormal null-space basis: an optional, empty when the SVD fails |
| `obsv` | MATLAB® short alias for observability_matrix (+1 more overload) |
| `obsvf` | MATLAB® obsvf(A, B, C): observability staircase form, its orthogonal transform, and rank |
| `ones` | N×N matrix of ones |
| `pade` | Padé approximation of order N (1 or 2) of the pure delay e^{−sT} |
| `pid` | MATLAB®-style parallel-form continuous PID constructor |
| `pidstd` | Standard-form continuous PID constructor (1-DOF) |
| `pidstd2` | Standard-form continuous 2-DOF PID constructor |
| `pidtune` | Plant-aware PID tune at crossover ωc (MATLAB® pidtune spelling): a 60° PID, the continuous gains |
| `pinv` | MATLAB® short alias for the Moore–Penrose pseudoinverse: an optional, empty when the SVD fails |
| `place` | Robust multi-input pole placement (MATLAB®'s place) |
| `pole` | MATLAB® short alias for the open-loop poles of a system |
| `prescale` | MATLAB® prescale: diagonal state scaling that balances A, B, and C |
| `quadprog` | MATLAB® alias for the dense inequality-constrained QP solve (+1 more overload) |
| `reg` | Form the observer-based compensator y → u from a plant, K, and L |
| `sqrtm` | MATLAB® short alias for the principal matrix square root (mat::sqrt) |
| `ss` | MATLAB®-style state-space model constructor |
| `ss2ss` | MATLAB® ss2ss(sys, T): the model in the state z = T·x |
| `ss2zpk` | MATLAB® short alias for SISO to_zpk (state space → zero-pole-gain) |
| `ssbal` | MATLAB® ssbal: diagonal state balancing of [A B; C 0] |
| `stepinfo` | Step-response characteristics of a signal, by MATLAB®'s definitions (+1 more overload) |
| `svd` | MATLAB® short alias for the singular value decomposition |
| `tf` | MATLAB®-style transfer function constructor (+1 more overload) |
| `tf2sos` | MATLAB®-style transfer function → second-order sections, from MATLAB®'s z⁻¹ vectors (+1 more overload) |
| `tf2zpk` | MATLAB® short alias for to_zpk (transfer function → zero-pole-gain) |
| `thiran` | MATLAB® thiran: fractional-delay all-pass of order N for a delay tau at Ts |
| `tzero` | MATLAB® tzero(sys): the finite invariant zeros of a model with any number of inputs and outputs |
| `upsample` | MATLAB® upsample: sys(z) → sys(zᴸ) at Ts / L |
| `zp2sos` | MATLAB®-style zero-pole-gain → second-order sections, H(z) = k·Π(z − zᵢ)/Π(z − pⱼ), at a Ts of 1 as tf2sos |
| `zpk` | MATLAB®-style zero-pole-gain model constructor |
| `zpk2tf` | MATLAB® short alias for ZPK::to_transfer_function |

## Math backends

Internal, compile-time-selected implementations of the `damp::` scalar-math surface (`sin`/`cos`/`sqrt`/`exp`/…), chosen via `damp/config.hpp`. Every backend exposes the same functions, so they're listed once here as files rather than repeated in the tables above. The public dispatcher is `damp/math/math.hpp`.

| File | Role |
| --- | --- |
| `damp/math/math_backend.hpp` | Pluggable runtime math backend selection (freestanding-safe) |
| `damp/math/std_fallback.hpp` | Composable std:: (<cmath>) base for the hosted math backends |
| `damp/math/damp_backend.hpp` | Fast float and double math backend (trig.hpp) over the std:: fallback |
| `damp/math/fast_backend.hpp` | The fast kernels of trig.hpp as a MathBackend base, over the std:: fallback |
| `damp/math/c29_backend.hpp` | Math backend on the TMU and fast-math instructions of TI's C29 (F29H85x), through c29clang's intrinsics |
| `damp/math/series_backend.hpp` | Freestanding runtime math backend: routes scalar math to the constexpr series in constexpr_math.hpp, pulling no hosted headers (no <cmath>) |
| `damp/math/constexpr_math.hpp` | Compile-time scalar math for the damp:: dispatch layer |
| `damp/math/trig.hpp` | Fast float and double sine, cosine, and inverse trig, with Cody–Waite reduction |

## Examples

Runnable programs in `examples/` (31 total). Build with `make` (or `tup --quiet examples`); outputs go to `examples/build/`.

| Example | Description |
| --- | --- |
| `adrc_sil.cpp` | ADRC vs well-tuned PI-D on a rigid inertia (host SIL + plot) |
| `adrc_sketch.cpp` | Position ADRC — flashable sketch (Design Is Deploy) |
| `cart_pole_sil.cpp` | Cart-pole LQG — host SIL: the model the design linearized, under the sketch's law |
| `cart_pole_sketch.cpp` | Cart-pole LQG — flashable sketch (Design Is Deploy) |
| `encoder_velocity_sil.cpp` | Encoder velocity — host SIL: the sketch's tracker against differencing, a low-pass and Levant's differentiator, on a fine encoder and on hall sensors |
| `encoder_velocity_sketch.cpp` | Encoder velocity — flashable sketch (Design Is Deploy) |
| `eskf_sil.cpp` | MARG attitude ESKF — host SIL: a rotating body with a gyro bias, under the sketch's filter |
| `eskf_sketch.cpp` | MARG attitude ESKF — flashable sketch (Design Is Deploy) |
| `example_math_backend.cpp` | Pluggable math backend: a Clarke/Park round trip through MathBackend, checked |
| `fo_plant_inertia_sil.cpp` | Online J and b — host SIL: an axis under the sketch's identification |
| `fo_plant_inertia_sketch.cpp` | Online J and b — flashable sketch (Design Is Deploy) |
| `foc_sil.cpp` | PMSM FOC current loop — host SIL: the windings at a fixed speed under the sketch's tick, PI against I-P |
| `foc_sketch.cpp` | PMSM FOC current loop — flashable sketch (Design Is Deploy) |
| `heater_lqg_sil.cpp` | Heater with dead time — host SIL for the LQG with a disturbance model, the dead time in one sample: the sketch's law on a hotend with the true transport delay, a colder room than assumed, and a fan at 240 s |
| `heater_lqg_sketch.cpp` | Heater with dead time — LQG with a disturbance model, the dead time in one sample, flashable sketch |
| `heater_mpc_sil.cpp` | Heater with dead time — host SIL: the delay-aware MPC vs the same MPC without the delay |
| `heater_mpc_sketch.cpp` | Heater with dead time — MPC with a disturbance model, flashable sketch (Design Is Deploy) |
| `ins_navigator_sil.cpp` | 15-state INS navigator — host SIL: a vehicle with a biased IMU, under the sketch's navigator |
| `ins_navigator_sketch.cpp` | 15-state INS navigator — flashable sketch (Design Is Deploy) |
| `lpf_sil.cpp` | Low-pass filter — host check of the deployed float filters: −3 dB at fc on both, the first order's step |
| `lpf_sketch.cpp` | Low-pass filter — flashable sketch |
| `lqi_sil.cpp` | Position LQI — host SIL: the sketch's law, its force limit in the design, against the same LQI clamped outside it |
| `lqi_sketch.cpp` | Position LQI with a force limit — flashable sketch |
| `pendulum_sil.cpp` | Pendulum LQR — host SIL: the model the designs linearized, under the sketch's law, upright and held at 0.5 rad |
| `pendulum_sketch.cpp` | Pendulum LQR — flashable sketch (Design Is Deploy): the law redesigned at start-up for the angle it holds |
| `pid_sil.cpp` | Motor speed PI — host SIL: the FOPDT the design tuned, its tolerance corners and each hardware variant, under the flashed laws |
| `pid_sketch.cpp` | Motor speed PI — flashable sketch (Design Is Deploy) |
| `reaction_wheel_sil.cpp` | Reaction-wheel gallery — host SIL: every law balances the body through a push and a payload |
| `reaction_wheel_sketch.cpp` | Reaction-wheel cascade PI — flashable sketch (Design Is Deploy) |
| `workflow_end_to_end_sil.cpp` | Linearize → LQGI → deploy — host SIL: the loop's margins, then the model under the sketch's law |
| `workflow_end_to_end_sketch.cpp` | Linearize → LQGI → deploy — flashable sketch (Design Is Deploy) |
