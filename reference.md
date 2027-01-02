# Reference

Every public name of the library, by domain. The reference index has the same names from A to Z.

## Core, configuration & backend vocabulary

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `Clamped` | A value clamped to an interval and the end it was clamped to (damp::clamp_with_side) |
| `ClampSide` | Names the end of an interval that a clamp took a value to (damp::clamp_with_side): none, the lower end (the value came up to lo), or the upper end (it came down to hi). Its value is the side's sign: lower −1, upper +1 |
| `FeedbackLaw` | Holds outputs at y_ref, as an LQ or MPC law does: control(y_ref), step(y_ref, m), and track(u, y_ref, m) in place of step while another source drives the plant (u the input applied) |
| `FeedbackRuntime` | Runs the lifecycle that LQ and MPC runtimes share: the measurement, the time update, and the applied input |
| `Holds` | Lists the optional features that a controller's or an estimator's type can name, each with the design option that gives it |
| `HoldsLimits` | Changes a law's limits at run time with set_limits(opts...), which takes the design's options, and reads them with a getter per kind, `actuator_limits()` and the others it has |
| `Law` | Turns a design into the object that your firmware ticks: `Law<kRes, float> law;` (+2 more overloads) |
| `MinMax` | Holds the least and the greatest value, as minmax returns them, under a pair's names |
| `optional` | The optional of a toolchain with no C++ standard headers (ETL_NO_STL) (+1 more overload) |
| `ParameterEstimator` | Estimates physical parameters of a model of known structure online (a grey box), and says when to trust them |
| `ReadsLimits` | Reads the limits on a law's command with actuator_limits(), as the design's option `ActuatorLimits`: every law does, a `constexpr` design's Law<kRes, T> too, whose limits are constants of the type |
| `RecursiveEstimator` | Meets the recursive filter contract: it predicts, updates, restarts, and reports itself as KalmanFilter does |
| `ReportsCommand` | Reports the command that a law's last tick returned: last_command() |
| `ReportsUpdateStatus` | Reports what the last measurement update of an estimator, or of a law that runs on one, did: last_status() |
| `ReportsValidity` | Says whether a law runs: valid() is false when it was built from a design it refuses |
| `ResetsEstimate` | Restarts an estimator from an estimate and its covariance: reset(x0, P0) returns a bool, false with nothing changed for an estimate that is not finite or a P₀ that is not a covariance |
| `SignalSource` | Generates a signal on its own clock: u = step() each tick, finished when done() |
| `SISOController` | Computes a scalar command from a reference and a reading, at a fixed rate: u = step(r, y) |
| `SISOLaw` | Meets the whole SISO runtime contract: a SISOController that reads its limits, tracks, reports its command, and says whether it runs |
| `SISOTracking` | Hands a SISO law over without a bump: track(u, r, y) runs in place of step(r, y) while another source drives the plant, u the input it applies |
| `StateEstimator` | Estimates a plant's state, one call per tick: x̂ = step(y, u) |

Functions

| Name | Description |
| --- | --- |
| `array_as` | Element-wise static_cast of a damp::array to scalar type U (precision rebind) |
| `bit_cast` | Reinterpret the bits of from as To, usable in constant evaluation (etl::bit_cast is not, without the STL) |
| `bit_width` | Bits needed to represent value, as int like std::bit_width (etl::bit_width returns T) |
| `clamp` | Clamps x to [lo, hi], by value: min(max(lo, x), hi) |
| `clamp_side` | Returns the side that clamps took x to, read off what they made of it, `v`: upper where v is below x (it came down to an upper end), lower where above, none where they are equal (v is x itself where nothing bound) |
| `clamp_with_side` | x clamped to [lo, hi] as damp::clamp clamps it, and the end it was clamped to |
| `decltype` | Returns `x` in the scalar U, as `x.as<U>()` does on a matrix, a design's result, or a model, for a template |
| `is_constant_evaluated` | True during constant evaluation; the builtin needs no header |
| `law_crc` | Computes the CRC-32 of a design's values in `T`, the scalar its `Law<kRes, T>` deploys in, for firmware to report and a review to compare with the design report |
| `max` | The larger of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| `min` | The smaller of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| `minmax` | Ordered {min, max} pair returned by value (+1 more overload) |

## Scalar math, complex & frames

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AlphaBeta` | Holds a quantity's α and β components, on two stationary axes |
| `AxisAngle` | Holds a rotation as its unit axis and its angle, as `Quaternion::to_axis_angle` returns it |
| `complex` | Holds a complex number, its real and imaginary parts in `T`, with `constexpr` arithmetic |
| `Convention` | Selects the scaling of the Clarke and Park transforms, amplitude-invariant or power-invariant |
| `DCM` | Holds a 3×3 rotation matrix that maps body-frame coordinates into the parent frame |
| `DirectQuadrature` | Holds a quantity's d and q components, on axes that turn with the rotor or the grid |
| `Euler` | Holds the three angles of an intrinsic Euler sequence Order, by default `ZYX`: yaw, pitch, and roll |
| `EulerOrder` | Names the axes of an intrinsic Euler sequence, in the order of its three rotations |
| `EulerXYZ` | Names the intrinsic X-Y′-Z″ angles, R = Rx(θ₁) Ry(θ₂) Rz(θ₃); not URDF / ROS rpy, which is `EulerZYX` |
| `EulerZYX` | Names the aerospace yaw, pitch, and roll (ψ, θ, φ), R = Rz(ψ) Ry(θ) Rx(φ); also URDF / ROS rpy as {y, p, r} |
| `InstantaneousPower` | Holds the instantaneous active power p and reactive power q of a three-phase set |
| `MultiTurn` | Holds an angle over many turns as an int64 count of 2⁻³² turn, exact over ±2³¹ turns |
| `Quaternion` | Holds a rotation as a unit quaternion (w, x, y, z), composed by the Hamilton product |
| `SE3` | Names `Transform4` by its group, SE(3) |
| `SequenceComponents` | Holds the zero-, positive-, and negative-sequence phasors of a three-phase set |
| `SinCos` | Holds the sine and cosine of one angle, each by its name, `.sin` and `.cos` |
| `SO3` | Names `DCM` by its group, SO(3) |
| `SplitReal` | Holds a real number as an exact integer part and a floating-point remainder |
| `Transform4` | Holds a rigid transform, a rotation and a translation, as a 4×4 homogeneous matrix |
| `TurnPhase` | Holds an angle on one turn as a uint32 count of 2⁻³² turn, which wraps by overflow |
| `TurnStep` | Holds an angle increment as an integer count of 2⁻³² turn, the step `TurnPhase` and `MultiTurn` take |

Functions

| Name | Description |
| --- | --- |
| `abs` | Returns the magnitude \|z\| of a complex number, without overflow in the squares of the parts (+1 more overload) |
| `acos` | Returns the arccosine of x, in [0, π] rad, with x clamped to [−1, 1] |
| `arg` | Returns the angle of a complex number from the positive real axis, in [−π, π] rad |
| `asin` | Returns the arcsine of x, in [−π/2, π/2] rad, with x clamped to [−1, 1] |
| `atan` | Returns the arctangent of x, in (−π/2, π/2) rad |
| `atan2` | Returns the angle of the point (x, y) from the x axis, atan2(y, x), in [−π, π] rad |
| `cbrt` | Returns the cube root ∛x, negative for a negative x |
| `ceil` | Returns the smallest integer ≥ x |
| `clarke_park_transform` | Transforms three phase quantities abc into the dq frame, Clarke then Park (+2 more overloads) |
| `clarke_transform` | Transforms three phase quantities abc into the stationary αβ frame (Clarke) |
| `conj` | Returns a real number as its own conjugate (+1 more overload) |
| `copysign` | Returns the magnitude of mag with the sign of sgn_src |
| `cos` | Returns the cosine of an angle x in radians |
| `db2mag` | Converts decibels to a magnitude, 10^(db/20) |
| `deg2rad` | Converts degrees to radians, deg·π/180 |
| `exp` | Returns eˣ, saturated at the largest finite value where it would overflow |
| `finite_non_negative` | Tests whether x is finite and at least 0 |
| `finite_positive` | Tests whether x is finite and greater than 0 |
| `floor` | Returns the largest integer ≤ x |
| `fmod` | Returns the remainder of x / y with the sign of x, x − y·trunc(x/y), as `std::fmod` does |
| `hypot` | Returns √(x² + y²), the length of the vector (x, y), without overflow in the squares |
| `imag` | Returns 0, the imaginary part of a real number (+1 more overload) |
| `instantaneous_power` | Computes the instantaneous active and reactive power of αβ voltages and currents (Akagi's p–q theory) (+1 more overload) |
| `inverse_clarke_transform` | Transforms αβ quantities back into three phases abc (inverse Clarke) |
| `inverse_park_clarke_transform` | Transforms dq quantities back into three phases abc, inverse Park then inverse Clarke (+2 more overloads) |
| `inverse_park_transform` | Rotates dq quantities back into the stationary αβ frame (inverse Park) (+2 more overloads) |
| `inverse_symmetrical_components` | Recombines zero-, positive-, and negative-sequence components into three phase phasors |
| `isfinite` | Tests whether x is finite: false for NaN and ±∞, under `-ffast-math` too |
| `log` | Returns the natural logarithm ln x, and 0 for x ≤ 0 |
| `log10` | Returns the base-10 logarithm log₁₀ x, and 0 for x ≤ 0 |
| `mag2db` | Converts a magnitude to decibels, 20·log₁₀(mag) |
| `nearbyint` | Rounds x to the nearest integer, ties to even |
| `park_transform` | Rotates αβ quantities into the dq frame at the electrical angle θ (Park) (+2 more overloads) |
| `pow` | Returns base to a real power exponent, and 0 where that is not a real number (+1 more overload) |
| `rad2deg` | Converts radians to degrees, rad·180/π |
| `real` | Returns the real part |
| `sgn` | Returns the sign of val as an int: −1, 0, or 1 |
| `sin` | Returns the sine of an angle x in radians |
| `sincos` | Returns the sine and cosine of an angle x in radians, `.sin` and `.cos`, from one call |
| `sincos_turns` | Returns the sine and cosine of an angle t in turns, sin(2πt) and cos(2πt), `.sin` and `.cos` (+1 more overload) |
| `smooth_sign` | Returns a smoothed sign of x: an odd quintic through ±width, exactly ±1 outside it |
| `sqrt` | Returns the principal square root of z, the root whose real part is at least 0 (+1 more overload) |
| `symmetrical_components` | Resolves three phase phasors into their zero-, positive-, and negative-sequence components (Fortescue) |
| `tan` | Returns the tangent of an angle x in radians |
| `wrap` | Folds x into the half-open interval [min, max), whose width max − min is the period |
| `wrap_pi` | Folds an angle into [−π, π) |
| `wrap_two_pi` | Folds an angle into [0, 2π) |
| `zero_sequence` | Returns the zero-sequence (common-mode) part of a three-phase set |

## Linear algebra

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `Block` | Reads and writes a Rows × Cols block of a matrix in place, made by `A.block<R, C>(i, j)` |
| `ColVec` | Holds a column of N entries on the stack: an N×1 Matrix indexed by one subscript |
| `ColView` | Reads and writes one column of a matrix in place, made by `A.col(j)` |
| `ConstMatrix` | Holds a matrix known at compile time as constants of its type, so a product has no term for a 0 and no multiply for a 1 |
| `ConvertsExactly` | Converts matrix elements of type From to To without rounding: the same type, or a real into the complex of its own precision |
| `Diagonal` | Reads and writes the diagonal of a square matrix in place, made by `A.diagonal()` |
| `EigenResult` | Holds the eigenvalues of a real square matrix and its Schur vectors |
| `FullQR` | Holds a full QR factorization A = QR: Q square and unitary, R upper triangular |
| `GeneralizedEigenResult` | Holds the finite generalized eigenvalues of A − λB, and how many there are |
| `is_matrix_element` | True if T may be a Matrix element type |
| `LDLT` | Holds the factors of P·A·Pᵀ = L·D·Lᴴ, with D block diagonal in 1×1 and 2×2 blocks |
| `LowerTriangle` | Reads the lower triangle of a square matrix in place, made by `A.lower_triangle()`, for `mat::solve(L, B)` |
| `Matrix` | Holds a fixed-size matrix on the stack, with its arithmetic, in constant expressions or at run time |
| `MatrixLike` | Concept for any type that provides 2D matrix-like element access |
| `MatrixLikeOf` | Concept for a MatrixLike type with specific dimensions |
| `NullSpace` | Holds an orthonormal basis of the null space (kernel) of a matrix: the last `dim` columns of `vectors` |
| `PatternEntry` | Says what an entry of a sparsity pattern is known to be at compile time |
| `PatternMatrix` | Holds a matrix on a sparsity pattern, storing its values alone, so a product has no term for a 0 and no multiply for a 1 |
| `QRDecomposition` | Holds a thin QR factorization A = QR: Q with orthonormal columns, R upper triangular |
| `RowVec` | Holds a row of N entries on the stack: a 1×N Matrix indexed by one subscript |
| `RowView` | Reads and writes one row of a matrix in place, made by `A.row(i)` |
| `SamePrecision` | Mixes two matrix element types in one operator without rounding: equal, or a real and the complex of its own precision |
| `SingularValuesResult` | Holds the singular values of a matrix, without U and V |
| `SparsityPattern` | Says which entries of an R × C matrix are exactly 0, exactly 1, or values known only at run time |
| `SVDResult` | Holds a full singular value decomposition A = U·Σ·Vᴴ |
| `SymmetricEigenResult` | Holds the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix, A = V·diag(λ)·Vᴴ |
| `SymmetricEigenvaluesResult` | Holds the eigenvalues of a symmetric (Hermitian) matrix, without the eigenvectors |
| `TransposeView` | Reads and writes a matrix as its transpose, in place with no copy, made by `A.t()` |
| `UpperTriangle` | Reads the upper triangle of a square matrix in place, made by `A.upper_triangle()`, for `mat::solve(U, B)` |

Functions

| Name | Description |
| --- | --- |
| `all_of` | Returns whether `p` holds for every entry of `A`, as `std::all_of` does on a range |
| `any_of` | Returns whether `p` holds for some entry of `A`, as `std::any_of` does on a range |
| `backward_substitute_transpose` | Solves Lᴴx = b (Lᵀx = b for real T) by backward substitution on a lower factor L, without checking its diagonal |
| `blkdiag` | Places matrices along a diagonal, zeros elsewhere: `blkdiag(Q, R)` is [Q 0; 0 R] |
| `cholesky` | Factors a symmetric (Hermitian) positive definite A as L Lᴴ, with L lower triangular |
| `cholesky_solve` | Solves AX = B for a symmetric (Hermitian) positive definite A, by Cholesky, A = L Lᴴ |
| `cos` | Computes the matrix cosine cos(A) by scaling and the double-angle formula |
| `cosh` | Computes the matrix hyperbolic cosine cosh(A) = (exp(A) + exp(−A))/2 |
| `decltype` | Returns the R × C block at (r, c), as `m.block<R, C>(r, c)` does, for a template, where the member call needs `.template` (+5 more overloads) |
| `default_tol` | Type-appropriate default tolerance for floating-point comparisons. float ~7 decimal digits → 1e-6 double ~15 decimal digits → 1e-12 |
| `det` | Computes the determinant det(A) of a square matrix |
| `diag` | Builds a square diagonal matrix from its diagonal entries, `diag(10.0, 0.1, 100.0)` (+4 more overloads) |
| `eigenvalues` | Computes the eigenvalues of a real square matrix, and its Schur vectors |
| `eps` | Machine epsilon of T's real scalar (MATLAB® eps). Scale it by problem size and magnitude to build a relative tolerance |
| `expm` | Computes the matrix exponential exp(A) by scaling and squaring |
| `forward_substitute` | Solves Lx = b by forward substitution, without checking L's diagonal |
| `full_qr` | Factors A = QR with a square unitary Q, by Householder reflections |
| `generalized_eigenvalues` | Computes the generalized eigenvalues of the real pencil A − λB, the λ with det(A − λB) = 0 |
| `hadamard` | Multiplies two matrices or views of the same shape and precision entry by entry, the Hadamard product |
| `hcat` | Places matrices with the same number of rows side by side: `hcat(A, B)` is [A B] |
| `infinity_norm` | Computes the infinity norm ‖A‖∞ of a square matrix, its largest absolute row sum |
| `inverse` | Inverts a square matrix by solving AX = I |
| `is_symmetric_or_hermitian` | Tests whether A equals its transpose (real) or its conjugate transpose (complex), to roundoff |
| `kron` | Returns the Kronecker product A ⊗ B: each entry of A times the whole of B, a block each |
| `ldlt` | Factors a symmetric (Hermitian) A, definite or not, as P·A·Pᵀ = L·D·Lᴴ, with D block diagonal in 1×1 and 2×2 blocks |
| `ldlt_solve` | Solves AX = B for a symmetric (Hermitian) A that need not be definite, by pivoted LDLᴴ |
| `log` | Computes the principal matrix logarithm, the X with exp(X) = A, by inverse scaling and squaring |
| `lu` | Factors PA = LU with partial pivoting: L unit lower triangular, U upper triangular |
| `lu_solve` | Solves AX = B for a square A by LU with partial pivoting |
| `null_space` | Finds an orthonormal basis of the null space {x : A·x = 0} of a matrix, by the SVD |
| `null_space_from_svd` | Finds an orthonormal basis of the null space of a matrix from its SVD, as `null_space(A)` does |
| `one_norm` | Computes the one-norm ‖A‖₁ of a square matrix, its largest absolute column sum |
| `pow` | Raises a square matrix to an integer power by repeated squaring (+1 more overload) |
| `pseudo_inverse` | Computes the Moore–Penrose pseudoinverse A⁺ of a matrix of any shape, by the SVD |
| `pseudo_inverse_from_svd` | Forms the Moore–Penrose pseudoinverse A⁺ from an SVD of A, as `pseudo_inverse(A)` does |
| `qr` | Factors A = QR with a thin Q, by Householder reflections |
| `quadratic_form` | Returns M X Mᵀ for a symmetric X, itself symmetric to the last bit (+1 more overload) |
| `quadratic_form_in_place` | Replaces a symmetric S with F S Fᵀ in place, skipping every multiply the pattern can |
| `rank` | Computes the numerical rank of a matrix, the number of singular values above rel_tol·σₘₐₓ |
| `rank_from_svd` | Counts the singular values of an SVD above rel_tol·σₘₐₓ: the numerical rank |
| `scale_by_pow2` | Multiply x by 2^exp (+1 more overload) |
| `set_block` | Writes `b` into a pattern matrix at (R, C), as `m.set_block<R, C>(b)` does, for a template |
| `sin` | Computes the matrix sine sin(A) by scaling and the double-angle formulas |
| `sincos` | Computes sin(A) and cos(A) together, for about the cost of one |
| `singular_values` | Computes the singular values of a matrix, without the singular vectors U and V |
| `sinh` | Computes the matrix hyperbolic sine sinh(A) = (exp(A) − exp(−A))/2 |
| `solve` | Solves AX = B for a square A, by Cholesky when A is symmetric (Hermitian) and by LU otherwise (+2 more overloads) |
| `sqrt` | Computes the principal square root of a matrix, the X with X·X = A, by the real Schur method |
| `svd` | Computes the full singular value decomposition A = U·Σ·Vᴴ, by one-sided Jacobi |
| `symmetric_eigen` | Computes the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix |
| `symmetric_eigenvalues` | Computes the eigenvalues of a symmetric (Hermitian) matrix, ascending, without the eigenvectors |
| `symmetric_product` | A·B where the product is known to be symmetric: its lower triangle, mirrored |
| `times_transpose` | Returns A Hᵀ for a dense A and a `PatternMatrix` H, with H's terms alone |
| `transform` | Applies `f` to every entry, B(i, j) = f(A(i, j)), as `std::transform` does to a range |
| `two_norm` | Computes the spectral norm ‖A‖₂ = σₘₐₓ(A) of a square matrix, its largest gain |
| `vcat` | Stacks matrices with the same number of columns, the first on top: `vcat(A, B)` is [A; B] |

## LTI systems (SS / TF / ZPK / discretize)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AnalyticDynamics` | Provides a Dynamics' own Jacobians: f.jacobian(x, u) → DynamicsJacobian |
| `AnalyticMeasurement` | Provides a Measurement's own Jacobians: h.jacobian(x, u) → MeasurementJacobian |
| `DiscreteDynamics` | Models discrete-time nonlinear dynamics, xₖ₊₁ = f(xₖ, uₖ): a Dynamics whose member sample_time() gives the period of one step |
| `DiscreteModel` | Marks a model as discrete, xₖ₊₁ = f(xₖ, uₖ), with the period of one step |
| `DiscretizationMethod` | Names the map from a continuous model to a discrete one: ZOH, Tustin, or forward Euler |
| `DiscretizationResult` | Holds a discretized, resampled, or undiscretized model with its status, and reads like an optional |
| `Dynamics` | Models continuous-time nonlinear dynamics, ẋ = f(x, u): a callable returning ẋ as a ColVec<NX, T> |
| `DynamicsJacobian` | Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u) |
| `FrictionSpec` | Sets the parameters of a friction model, shared by stribeck_force and LuGre |
| `InputDelay` | Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input |
| `LuGre` | Runs a dynamic friction model, with presliding and breakaway as well as steady sliding |
| `Measurement` | Models a nonlinear measurement, y = h(x, u): a callable returning y as a ColVec<NY, T> |
| `MeasurementJacobian` | Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u) |
| `OperatingPoint` | Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about |
| `OutputDelay` | Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output |
| `PatternMeasurement` | Returns C = ∂h/∂x from a Measurement's jacobian(x, u) as an NY × NX PatternMatrix, its zeros and ones known at compile time and the other entries computed at (x, u), or as a ConstMatrix |
| `PolyRootsResult` | Roots of a real polynomial given highest power first |
| `ResidualMeasurement` | Forms a Measurement's own innovation: h.residual(y, y_hat) → the reading's y less the predicted y_hat, as a ColVec<NY, T> |
| `SISOModel` | Takes a `StateSpace` of one input and one output, of any order and scalar |
| `SSFeed` | Weighs one output in a mix, k · y_iy |
| `StaircaseFormResult` | A model in staircase coordinates, the orthogonal transform that took it there, and its rank |
| `StateScaling` | A model in balanced state coordinates, and the diagonal scaling that took it there |
| `StateSpace` | Holds a linear model ẋ = Ax + Bu, y = Cx + Du as its matrices, continuous (Ts = 0) or discrete |
| `StateSpaceModel` | Takes any `StateSpace`, whatever its sizes and scalar: what the functions on a linear model take |
| `StateSpaceZPKResult` | Holds a SISO state-space model factored into zeros, poles, and gain, with its number of finite zeros |
| `StateTransformResult` | A model in new state coordinates z = transform·x, and the transform that took it there |
| `TransferFunction` | Holds a SISO transfer function, num(s)/den(s) or num(z)/den(z), as its two polynomials |
| `TransmissionZerosResult` | The finite invariant zeros of a state-space model and their count |
| `ZPK` | Holds a SISO model as its zeros, poles, and gain, k·∏(s − zᵢ)/∏(s − pⱼ) |
| `ZPKResult` | Holds a transfer function factored into zeros, poles, and gain, and whether the roots converged |

Functions

| Name | Description |
| --- | --- |
| `balance_states` | Balances a model by a diagonal state scaling, so A, B, and C have comparable magnitudes |
| `companion_form` | Transforms a SISO model to companion form, MATLAB®'s canon(sys, 'companion'): B = e₁, −α in A's last column |
| `controllability_staircase` | Transforms a model to controllability staircase form, its controllable part split off by an orthogonal transform |
| `controllable_canonical_form` | Transforms a SISO model to controllable canonical form: ones on A's superdiagonal, −α in its last row, B = eₙ |
| `discretize` | Discretizes a continuous model at a sample time, by ZOH (the default), Tustin, or forward Euler (+3 more overloads) |
| `eval_frf` | Evaluates a model's frequency response, G(s) or G(z), at one complex point |
| `feedback` | Closes a negative feedback loop around two models, y = sys1(u − sys2(y)) (+1 more overload) |
| `feedback_read` | Closes unity (or weighted) negative feedback around G_loop and reads the output of G_out |
| `fractional_delay` | Approximates a delay of a fraction of a sample by an all-pass filter of order N (Thiran), z⁻ᴰ for D = delay / Ts |
| `lft` | Closes K around the last outputs and inputs of P, the lower linear fractional transformation |
| `mix` | Folds plant outputs into one input, v = g·u + Σ kᵢ·yᵢ (+1 more overload) |
| `mix_outputs` | Combines a model's outputs into one, y = Σ αⱼ·yⱼ |
| `modal_form` | Transforms a model to its real modal form: A block diagonal, one block per mode |
| `observability_staircase` | Transforms a model to observability staircase form, its observable part split off by an orthogonal transform |
| `observable_canonical_form` | Transforms a SISO model to observable canonical form: ones on A's subdiagonal, −α in its last column, C = eₙᵀ |
| `parallel` | Connects two models in parallel: one input to both, their outputs summed (+1 more overload) |
| `poly_roots` | Finds the roots of a real polynomial, its coefficients highest power first |
| `resample` | Resamples a model discretized by ZOH at a new sample time (d2d) |
| `select` | Takes the channel of a model from one input to one output, y_iy / u_iu |
| `series` | Connects two models in series, sys1 first: u → sys1 → sys2 → y (+1 more overload) |
| `similarity_transform` | Changes a model's state basis to z = T·x: (T·A·T⁻¹, T·B, C·T⁻¹, D), and T·G for the noise input |
| `ss_gain` | Makes a static gain y = k·u, with no states |
| `stribeck_force` | Returns the steady sliding friction at speed v: g(v)·sign(v) + Fv·v |
| `stribeck_level` | Returns the Stribeck level g(v) = Fc + (Fs − Fc)·exp(−(v/vs)²), the sliding friction's magnitude at speed v |
| `subtract` | Subtracts one model's output from another's, one input to both: y = y₁ − y₂ (+1 more overload) |
| `to_transfer_function` | Converts a SISO state-space model to a transfer function of NX + 1 coefficients over NX + 1 |
| `to_zpk` | Factors a SISO transfer function into its zeros, poles, and gain (+1 more overload) |
| `transmission_zeros` | Finds the finite invariant zeros of a state-space model with any number of inputs and outputs |
| `undiscretize` | Converts a discrete model back to the continuous one it samples |
| `upsample` | Upsamples a discrete model by a whole factor L, sys(z) → sys(zᴸ) at Ts / L |

## Design-time synthesis (not PWM-rate)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `ActiveSetResult` | Result of an active-set QP solve that hands back its active set, not a multiplier per row |
| `ActuatorLimits` | Bounds the command u, per input |
| `ActuatorMapResult` | Holds a law's design, the actuator's inverse after it, and the actuator's limits, checked together |
| `ActuatorRateLimits` | Bounds how fast the command moves, its slew rate, per input, in the input's units per second |
| `AdaptiveResult` | Holds a law's design on its first plant, and the design function that `set_plant` calls again |
| `AMIGO` | Tunes a robust PI (M_s ≈ 1.4) on an FOPDT model, or on a relay test's ultimate point and static gain, by Åström and Hägglund's rule |
| `AntiWindup` | Sets how fast a law's integral term unwinds after a clamp |
| `BalancedRealizationResult` | Holds a balanced realization: the model, its Hankel singular values, and the transform |
| `BalancedReductionResult` | Holds a reduced-order model from balanced truncation or residualization, and its error bound |
| `BrysonWeights` | Weights the cost of an LQ gain or an MPC by the largest acceptable value of each signal, by Bryson's rule (+1 more overload) |
| `CascadeResult` | Holds the designs of an outer law and of the inner one it commands, checked together |
| `class` | Says how a QP solve ended, or that there was no solve (Refused) (+1 more overload) |
| `ClosedLoopModel` | Holds a closed inner loop as the plant of an outer design: a discrete model from the driven inner references to the outputs the outer law reads |
| `CommandProjectionResult` | Holds a projected command, whether it was changed, and how the projection ended |
| `ControlAllocationResult` | Holds the design of a control allocation: the share each actuator takes, and the small QP for when one is at its limit |
| `CustomDisturbance` | Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements) (+1 more overload) |
| `DAREMethod` | Selects the solver `dare()` uses |
| `DerivativeFilter` | Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s) |
| `design_option` | A type that names a kind of design option (`using option_kind = …;`): what a call's trailing pack holds |
| `design_type_of` | A design with its margins deploys as its result: the type its runtime is looked up by (+1 more overload) |
| `DisturbanceLimits` | Bounds the disturbance estimate d̂, per disturbance state, in d's units |
| `DisturbanceModel` | Models a disturbance with states: InputDisturbance, OutputDisturbance, PlantDisturbance, or CustomDisturbance (every one but Absent) |
| `DisturbanceModelFor` | Models a disturbance on a plant of NX states and NY outputs in T: a CustomDisturbance of those sizes and scalar, or one that takes the plant's own |
| `DrivenReferences` | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}` |
| `ESCResult` | Holds an extremum-seeking design: the gains, the direction and demodulation phase, the initial estimate, the limits, and the Ts the runtime starts from |
| `ExplicitMPCResult` | Holds an explicit MPC: the online design it solves and the piecewise-affine law that replaces its QP, with the status |
| `FeedforwardResult` | Holds a law's design, the gain from its references to its commands, and the limits on the sum, checked together |
| `FixedInputs` | Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}` (+1 more overload) |
| `FixedStates` | Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}` (+1 more overload) |
| `FlexibleMode` | Describes a second-order mode that vibrates, by its natural frequency and its damping ratio |
| `FOPDT` | Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and SIMC and AMIGO tune |
| `GivenOptions` | A call's options Opts, for a walk over a group's kinds: which are given, and the first two given together refused |
| `Handover` | Makes the return from track() bumpless: the command starts at the tracked input and fades to the law's own with time constant fade_time |
| `InitialEstimate` | Starts a recursive estimator from the estimate given, one entry per state or parameter |
| `InnerOutputs` | Selects the plant outputs that the inner law reads, as in `InnerOutputs{0}` |
| `InnerTicks` | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}` |
| `InputDisturbance` | Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking (+1 more overload) |
| `IntegralLimits` | Bounds the integral's own share of the command, per input, in the command's units |
| `InvariantSetResult` | Holds the polytope G x ≤ h that `design::maximal_invariant_set` computed, and its status |
| `JacobianStep` | Sets the relative step of the central differences that `design::linearize` and `design::trim` take for a Jacobian |
| `JordanBlock` | Specifies a closed-loop eigenvalue and the length of the Jordan chain placed at it |
| `JordanObjective` | Sets what a placement with several inputs optimizes with its free eigenvectors (JordanPoles) |
| `JordanPoles` | Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective |
| `LeadLagResult` | Holds a lead-lag design deployed at a sample period: its sections in series, the limits the law starts with, and Ts |
| `LinearizationResult` | Holds the linearization of a nonlinear model about an operating point: the Jacobians A, B, C, and D, the point, the drift ẋ = f(x_op, u_op), and the status |
| `LinearizedModel` | Carries a model linearized about a point: its StateSpace from to_state_space(), the point as operating_point (an OperatingPoint{.x, .u, .y}), whether the model rests there as at_rest(), and success and status, as design::linearize's LinearizationResult has them |
| `LoopMargins` | Holds one loop's margins, broken at one plant input: gain, phase, and delay margins, the peak sensitivity, the balanced disk margin, and the bandwidth |
| `LoopMarginsResult` | Holds a law's loop margins at each plant input, loop-at-a-time, the worst of them, and whether the closed loop is stable |
| `LoopShape` | Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin |
| `LQGIResult` | Names the result of an LQGI design with a `KalmanNoise`: the gain on [x; ξ], the Kalman filter, and the integral action |
| `LQGResult` | Names the result of an LQG design with a `KalmanNoise`: the gain and the steady-state Kalman filter |
| `LQIResult` | Names the result of an LQI design: the gain on [x; ξ], with the delay states of an input delay before ξ, and the integral action |
| `LQRCost` | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant |
| `LQRResult` | Holds the bare LQR gain [K, S, e]: what matlab::lqr, dlqr, and lqry return |
| `MeasuredDisturbance` | Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick |
| `MeasurementFilter` | Puts the filter that runs on the reading in the loop the design tunes and checks |
| `MinimalRealizationResult` | Holds a minimal realization: the reduced model, its order, and the number of states removed |
| `MinimalZPKResult` | Holds a zero-pole-gain model with its matching pole-zero pairs cancelled, and the number of pairs |
| `ModelReductionMethod` | Selects how a reduction eliminates states: drop them, or hold them at their steady state |
| `MPCResult` | Holds an MPC design, which damp::MPC runs: the condensed QP, the estimator when there is one, the steady-state target the runtime poses the QP about, and the limits the law starts with |
| `needs` | A kind of option that needs others, an entry of a design's option_set: the design takes the kind Kind, and a call that gives an option of it gives one of each of Needed too |
| `NMPCResult` | Holds the design of a nonlinear MPC: the model, the cost of a step and of the plan's end, and the limits |
| `one_of` | Kinds of option that exclude each other, an entry of a design's option_set: the design takes each, and a call gives at most one option of them |
| `option_kind_of` | The kind O names (`using option_kind = …;`), else void: no option (+1 more overload) |
| `option_set` | The kinds of option a design takes, each design's list in one place (`using fn_options = option_set<…>;`): check<Opts...>() refuses, at compile time, a number, an option of no listed kind, a kind given twice (at_most_one), two options of a group (one_of, refuse_together), and an option without one that it needs (needs, refuse_unmet) |
| `OptionOf` | Names the kind `Kind` as its own, which makes it an option of that kind: `using option_kind = Kind;` |
| `OptionPick` | A type carried as a value, so that a fold over a call's options can pick one (option_t) |
| `OuterOutputs` | Selects the plant outputs that the outer law reads, as in `OuterOutputs{1}` |
| `OutputDisturbance` | Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings (+1 more overload) |
| `OutputInverse` | Runs a stable inverse of a model: the state and the input that make its outputs follow a reference over a preview |
| `OutputInverseResult` | Holds the stable inverse of a discrete model over a preview of NP output samples |
| `Parallel` | Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule |
| `PerChannelResult` | Holds one part for each channel of a law, in the channels' order |
| `PIDResult` | Holds a PID design deployed at a sample period: the continuous gains, the limits the law starts with, and Ts |
| `PiecewiseAffineResult` | Holds what PiecewiseAffineLaw::evaluate returns: the law's value, the region it came from, and whether a region holds the parameter |
| `PlaceResult` | Holds a placed gain: K, the achieved closed-loop poles e, and Ts |
| `PlantDisturbance` | Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H (+1 more overload) |
| `PlantModel` | Gives a design its linear plant: a StateSpace, whose point is given as an OperatingPoint option (zero without one), or a LinearizedModel, which carries its own |
| `PolePlacement` | Places the closed-loop poles of a first- or second-order plant in closed form: the roots of s² + 2ζωn·s + ωn² and, with ωᵢ > 0, the integrator's pole at −ωᵢ |
| `Poles` | Places the closed-loop poles, in place of an LQ cost or a PID tuning rule |
| `PrefilterResult` | Holds a law's design and the filter's on its reference, checked together |
| `PRResult` | Holds a proportional-resonant design deployed at a sample period: the gains, the harmonics it resonates at, the limits the law starts with, and Ts |
| `QPIterations` | Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time |
| `QPResult` | Holds the answer of a QP solve: the minimizer, the multipliers, the cost, and how it ended |
| `RepetitiveResult` | Holds a repetitive controller's design: its gains, its sample period, and its status |
| `Require` | Refuses a design whose loop misses the margins given, with DesignStatus::margins_not_met |
| `RestTolerance` | Widens what a design accepts as rest: the drift \|ẋᵢ\| allowed per state, and the error allowed per output from 0 or from a trim's target |
| `ScheduleResult` | Holds a table of designs over one scheduling variable, from design::schedule: the grid points, a design at each, and whether every one succeeded |
| `Separation` | Refuses a cascade whose inner loop is not at least `min_ratio` times faster than its outer loop |
| `SeriesResult` | Holds a law's design, the filter's on its command, and the limits after the filter, checked together |
| `set_entry` | An entry of an option_set, a kind: the kinds it stands for, itself, and its check, at most one option of it (+2 more overloads) |
| `SetpointWeights` | Weights the reference in the terms beside the integral: a PID's proportional and derivative terms, or an LQ law's feedforward |
| `SIMC` | Tunes a PID on an FOPDT model by Skogestad's internal-model rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)), with the hold's half period in L |
| `SMCResult` | Holds a sliding-mode design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| `SmithPredictorResult` | Holds a Smith predictor design: the primary PID at Ts, the discretized first-order plant model, and the input delay |
| `Softness` | Sets how readily each end of an OutputLimits or a StateLimits gives way |
| `spec_set` | The kinds a design takes in its spec's slot, the argument after the plant (and Ts), each design's list in one place (`using fn_spec = spec_set<…>;`): check() refuses, at compile time, an argument of no listed kind there, bare braces (Unspelled) included |
| `Standard` | Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d |
| `StateDerivative` | Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0) |
| `StateFeedbackLimits` | The limits of an LQ law as its design's result holds them: on its command, on the command's rate, on its integrators' share of it, on the reference of one state, and on its disturbance estimate |
| `StateFeedbackResult` | Holds a state-feedback design: the gain, and the parts the law's options add |
| `StateFeedforward` | Runs a plant-inversion feedforward: the input that moves the model from one state reference to the next |
| `StateFeedforwardResult` | Holds the plant-inversion feedforward of a discrete model: the maps B⁺ and B⁺(A − I) that give the input u from a state reference |
| `StateLimits` | Keeps the listed states inside limits: in the plan of an MPC, in the window of an MHE, and through the state's reference on an LQ law |
| `StateSpaceResult` | Holds a designed state-space model and the status of its design |
| `STSMCResult` | Holds a super-twisting design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| `SumResult` | Holds a law's design, the designs of the terms added to its command, and the limits on the sum, checked together |
| `TargetPoint` | Holds one point of a reference trajectory, a state and the input at it, as `OutputInverse::step` returns it |
| `TrackedOutputs` | Makes a controller follow a reference y_ref without integral action, or picks which outputs follow it (+1 more overload) |
| `TransferFunctionResult` | Holds a designed transfer function and the status of its design |
| `TrimResult` | Holds what `design::trim` found: the operating point it reached, its iteration count, and its status |
| `TwoSidedRows` | The constraint rows of a QP with two-sided limits, l ≤ A·z ≤ u, each side with its own softness on the last variable |
| `Ultimate` | Specifies a relay test's ultimate point, the gain `.Ku` and the period `.Tu` at which the loop oscillates, and the plant's static gain `.K` |
| `UnlistedPick` | A type carried as a value, so that a fold over a call's options can pick the first of no kind of Set (unlisted_t) |
| `Unset` | Stands for the type of a field left out, in an option or a cost whose template parameters are its fields' types |
| `Unspelled` | What a spec's slot holds when the call gives it bare braces: a type of no kind, the slot's default, which spec_set refuses with the slot's message |
| `WithMargins` | Holds a design's result and the margins its Require checked, `margins`: what a design given a Require returns |
| `WithSeparation` | Holds a cascade's result and the bandwidths its Separation checked: what `design::cascade` returns with one |

Functions

| Name | Description |
| --- | --- |
| `actuator_map` | Designs a law that commands an actuator through the inverse of its dead zone and its gain curve, inside the actuator's own limits |
| `adaptive` | Designs a law that designs itself again when its plant changes, by a function from the plant to the design |
| `adrc` | Designs a linear ADRC law from controller and observer bandwidths and the plant gain, deployed at Ts (+3 more overloads) |
| `at_most_one` | Refuses, at compile time, N options of the kind Kind when that is more than one, with the kind's message: the spelling of the one that holds them all |
| `augment` | Designs a law with terms added to its command, a disturbance observer or terms on the error, ahead of the actuator's limits |
| `balanced_norm` | ‖D⁻¹·A_cl·D‖_F, D the scaling of mat::detail::balance_exponents: the scale of the roundoff of A_cl's poles, in no unit of the states' |
| `balanced_realization` | Transforms a stable model to balanced coordinates, its states in order of their Hankel singular values |
| `balanced_reduction` | Reduces a stable model to `NR` balanced states |
| `call_without` | f called with no options left: the end of call_without's walk (+1 more overload) |
| `care` | Solves the continuous algebraic Riccati equation (CARE) for its stabilizing solution X, without a gain |
| `cascade` | Designs a cascade: an outer law whose commands are the references of an inner law, deployed as one law |
| `cbf_relative_degree_1` | Builds the inequality on the command that keeps a system in its safe set |
| `cbf_relative_degree_2` | Builds the inequality on the command that keeps a system in its safe set, from a barrier the command moves through its second derivative |
| `chain_point` | The loop's point op on an ADRC's chain of N integrators, y⁽ⁿ⁾ = f + b₀u: its states are the output and its derivatives, [y_op, 0, …, 0], at rest there; `.u` left out is 0 |
| `checked_status` | The status of a design whose checks are its sample time and its parameters: invalid_sample_time when the sample time fails, else invalid_parameter when a parameter does, else ok |
| `close_loop` | Closes a designed inner controller around its plant to form a discrete plant model for outer-loop design |
| `closed_loop_poles` | Computes the poles of a plant under state feedback u = −K·x, the eigenvalues of A − B·K |
| `control_allocation` | Designs a control allocation, which shares the force a law asks for among more actuators than axes, inside each one's limits |
| `controllability_gramian` | Computes the controllability Gramian W_c of a model, in its time domain |
| `controllability_matrix` | Forms the controllability matrix [B, AB, A²B, …, Aⁿ⁻¹B] |
| `copy_listed` | Copy a limits option's index list (OutputLimits::outputs, StateLimits::states) into a design's array |
| `damping_ratio_from_overshoot_percent` | Converts a percent overshoot to the damping ratio of the second-order response that has it |
| `dare` | Solves the discrete algebraic Riccati equation (DARE) for its stabilizing solution X, without a gain |
| `discrete_lyapunov_cholesky` | Computes the Cholesky factor R of the discrete Lyapunov solution, A X Aᵀ − X + B Bᵀ = 0 with X = RᵀR |
| `dlyap` | Solves the discrete Lyapunov (Stein) equation A X Aᵀ − X + Q = 0 |
| `eliminate_states` | Eliminates the listed states of a model and keeps the others as they are |
| `esc` | Designs an extremum-seeking controller from its dither, adaptation gain, and filter corners, deployed at Ts (+1 more overload) |
| `esc_mppt` | Designs an extremum-seeking controller that maximizes a measured power by perturbing the optimum (a converter's duty cycle or reference voltage), deployed at Ts (+1 more overload) |
| `explicit_mpc` | Solves an MPC ahead of time over a range of states and references, so that each tick looks up its gains in place of solving a QP |
| `feedforward` | Designs a law with a feedforward of its reference added to its command, ahead of the actuator's limits |
| `hankel_singular_values` | Computes the Hankel singular values of a stable model |
| `indices_valid` | Each index of list is below N and listed once |
| `is_controllable` | Returns whether the pair (A, B) is controllable (+1 more overload) |
| `is_observable` | Returns whether the pair (A, C) is observable (+1 more overload) |
| `is_stabilizable` | Returns whether a model's pair (A, B) is stabilizable: every mode its input cannot reach is stable |
| `is_stable` | Returns whether a model is stable, in the time domain its Ts gives |
| `lag` | Designs a lag compensator that raises the DC gain below a crossover, deployed at Ts (+3 more overloads) |
| `lead` | Designs a lead compensator that adds phase boost at crossover, deployed at Ts (+3 more overloads) |
| `lead_lag` | Designs a lead and a lag in series at one crossover frequency, deployed at Ts (+5 more overloads) |
| `linearize` | Linearizes a nonlinear `Dynamics` and `Measurement` model about an operating point to obtain continuous Jacobians A, B, C, and D (+1 more overload) |
| `loop_margins` | Measures a designed law's loop on its plant: gain, phase, and delay margins, the peak sensitivity Ms, the balanced disk margin, and the bandwidth, at each plant input (+1 more overload) |
| `lyap` | Solves the continuous Lyapunov equation A X + X Aᵀ + Q = 0 |
| `lyapunov_cholesky` | Computes the Cholesky factor R of the continuous Lyapunov solution, A X + X Aᵀ + B Bᵀ = 0 with X = RᵀR |
| `maximal_invariant_set` | Computes the largest set of states from which x⁺ = A x stays inside G₀ x ≤ h₀ |
| `minreal` | Removes the uncontrollable and unobservable modes of a model (+1 more overload) |
| `mpc` | Designs a constrained linear MPC on a discrete plant, its cost weights per prediction step (+2 more overloads) |
| `nmpc` | Designs a nonlinear MPC, which plans ahead on the plant's nonlinear equations, inside its limits, on every tick |
| `observability_gramian` | Computes the observability Gramian W_o of a model, in its time domain |
| `observability_matrix` | Forms the observability matrix [C; CA; CA²; …; CAⁿ⁻¹] |
| `on_boundary_band` | The distance inside the stability boundary (1 − \|λ\|, or −Re λ) within which a pole of a loop of NX states whose balanced norm is bal_norm is on the boundary to within the roundoff of computing it: n·ε·max(1, ‖D⁻¹·A_cl·D‖_F) discrete, n·ε·‖D⁻¹·A_cl·D‖_F continuous |
| `option` | The option of the kind Kind among opts, or fallback when none is |
| `output_inverse` | Designs a stable preview-based inverse of a discrete model, computing the state and input trajectory that tracks output reference y over a preview of NP samples (+1 more overload) |
| `per_channel` | Lists one part for each channel of a law with several commands or references, in the channels' order |
| `phase_margin_from_damping_ratio` | Converts a damping ratio to the phase margin of the second-order loop that has it |
| `pid` | Tunes a PID by `SIMC` or `AMIGO` on a first-order-plus-dead-time model, deployed at Ts (+8 more overloads) |
| `pr` | Designs a proportional-resonant controller from its gains and resonant frequency, deployed at Ts (+1 more overload) |
| `prefilter` | Designs a law whose reference goes through a filter first |
| `project_affine` | Projects a command onto linear inequalities: finds the nearest command that meets them |
| `project_box` | Clamps each channel of a command into its interval of a `Bounds` box |
| `rank` | Returns the numerical rank of a matrix, as `mat::rank` does (+1 more overload) |
| `refuse_known_option` | The refusal of an option Given of one of the library's kinds by a design that takes the kinds Kinds, with a message that names the option's type and the designs that take it, or where the call takes it instead |
| `refuse_option` | The refusal of the option Given by a design that takes the kinds `Kinds`: does not compile, and its error names both |
| `refuse_together` | Refuses, at compile time, an option of the kind A beside one of the kind B, two of a group (one_of), when Opts hold both, with the pair's message: what each does, and which to give |
| `refuse_unmet` | Refuses, at compile time, an option without one that it needs, Need the entry that says so (needs), when Opts leave it out, with the relation's message: why it is needed, and what to add |
| `refuse_without_ts` | Refuses, at compile time, a call of a sampled design without its sample time |
| `repetitive` | Designs a plug-in repetitive controller, which rejects a periodic disturbance and all its harmonics, deployed at Ts (+1 more overload) |
| `schedule` | Designs a table of designs over one scheduling variable, one at each grid point, for a law that interpolates their gains, or for an MPC switches between them |
| `series` | Designs a law whose command goes through a filter, then through the actuator's limits |
| `smc` | Designs a first-order sliding-mode controller from the gains you choose, deployed at Ts (+1 more overload) |
| `smith_predictor` | Designs a Smith predictor for a first-order plant with input dead time, its primary a PID tuned on the delay-free model or given by its gains (+2 more overloads) |
| `solve_miqp` | Solves a quadratic program whose marked variables must be integers |
| `solve_qp` | Solves a quadratic program under inequality constraints (+1 more overload) |
| `solve_qp_admm` | Solves a convex quadratic program to a set tolerance by ADMM |
| `solve_qp_interior_point` | Solves a quadratic program by an interior-point method |
| `stability_margin` | Returns the distance from a model's poles to its stability boundary, positive inside |
| `state_feedback` | Designs a state-feedback law in the plant's own time domain, its gain from an LQ cost, placed at poles, or given (+1 more overload) |
| `state_feedforward` | Designs plant-inversion feedforward for a discrete model, computing the input that drives x⁺ = A·x + B·u along a state trajectory (+1 more overload) |
| `stsmc` | Designs a super-twisting controller from a bound on the matched disturbance's rate, deployed at Ts (+3 more overloads) |
| `suggest_mpc_horizon` | Suggests an MPC's horizons from the settling time you want of the closed loop (+1 more overload) |
| `the` | The option of the kind Kind among opts, which hold one: for code inside an `if constexpr` that tested it is there |
| `trim` | Finds an operating point `(x, u)` of a nonlinear model where `ẋ = f(x, u)` equals 0 (or a given `StateDerivative`) while holding fixed states, fixed inputs, and output targets (+1 more overload) |
| `unbounded_bound` | Returns the sentinel to write in a bound vector where a row has no limit |

## Runtime controllers

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `ActionGovernor` | Projects a controller's command onto linear limits, a safety filter before the actuator, and holds the last safe command when the projection fails |
| `ActiveSetSolver` | Solves an MPC's or an MHE's QP by the active-set method, from a cold start on every tick |
| `ActuatorCurve` | Gives the curve of an actuator whose gain varies: what it does, in the law's unit, at each of its own commands |
| `ActuatorMap` | Runs a law and the inverse of its actuator's dead zone and curve, inside the actuator's limits, as `design::actuator_map` designs them |
| `Adaptive` | Runs the law of `design::adaptive`, and designs it again on the plant given to `set_plant` |
| `ADMMSolver` | Solves a tick's QP by ADMM, the operator splitting of OSQP, to a set tolerance, starting from the last tick's solution (+1 more overload) |
| `ADMMSpec` | Sets the penalty, the tolerances, and the relaxation of an ADMM solve (+1 more overload) |
| `ADRC` | Runs an active disturbance rejection controller (ADRC), which estimates the total disturbance on a plant and cancels it: the `StateFeedback` of `design::adrc` |
| `ADRCSpec` | Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀ |
| `AllocationCost` | Weights which axis gives way first when the actuators run out, and how much of the work each actuator takes |
| `BinomialFilter` | Filters a repetitive controller's internal model with a zero-phase binomial FIR, which rolls its gain off at the high harmonics |
| `Cascade` | Runs an outer law and the inner law it commands, as `design::cascade` designs them |
| `CBFConstraint` | Holds one linear inequality A u ≤ b on the command, from a control barrier function |
| `ControlAllocation` | Runs a control allocation: the command for each actuator that gives the force a law asks for |
| `CoupledLimits` | Constrains combinations of an MPC's inputs, moves, and outputs, such as the total of two actuators or an octagon inside a current circle |
| `DARECost` | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default) |
| `DeadZone` | Gives the edges of an actuator's dead zone, the commands around 0 that do not move it |
| `DisturbancePreview` | Lets an MPC take its measured disturbance for each period of the horizon, where you know it ahead, such as a road grade or a planned load |
| `ESCGains` | Holds an extremum-seeking law's dither, adaptation gain, and filter corners, which `ExtremumSeekingController` retunes at run time |
| `ESCSpec` | Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies |
| `ExplicitRange` | Bounds the parameter an explicit MPC is solved over: the state, the held input, the disturbance, and the reference |
| `ExtremumSeekingController` | Runs an extremum-seeking controller, which moves an input toward the maximum or the minimum of a measured objective without a model |
| `ExtremumType` | Selects whether an extremum-seeking law climbs to a maximum or descends to a minimum of the objective |
| `Feedforward` | Runs a controller and a feedforward from its references to its commands, inside the limits of the actuators |
| `FilterSpec` | Gives a law's filter its gain: a KalmanNoise the Kalman gain, ObserverPoles a placed one, and an ObserverGain one you have |
| `Gain` | Gives the state-feedback gain K directly, in place of an LQ cost or poles |
| `GainSpec` | Gives a law its gain: LQRCost or BrysonWeights the LQ gain, Poles a placed one, and a Gain one you have. The spec is an argument, never an option |
| `Harmonics` | Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}` |
| `HoldSteps` | Holds each planned move of an MPC for a number of periods, so that a few moves cover a long horizon |
| `IntegerInputs` | Makes the listed inputs of an MPC take integer values: a relay, a number of stages, or a gear beside a valve or a torque |
| `IntegralAction` | Adds an integrator on each tracked output's error, with its own cost (+3 more overloads) |
| `IntegralDesign` | Holds the integral action of a design: the integrated outputs, their maps of the state and the input, the per-sample step, and the maps the anti-windup moves the integrators through |
| `InteriorPointSolver` | Solves a tick's QP by an interior-point method, in about as many steps however many limits bind |
| `InvariantSet` | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to `NT_max` hard rows |
| `LagSpec` | Specifies a lag compensator by its crossover, its DC gain boost, and how far below the crossover it sits |
| `LeadLagController` | Runs a lead-lag compensator, first-order sections in series, on the tracking error |
| `LeadLagGains` | Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p) |
| `LeadLagSpec` | Specifies a lead and a lag in series at one crossover frequency |
| `LeadSpec` | Specifies a lead compensator by its peak phase boost and target crossover frequency |
| `LQFamily` | Names the design an LQ law comes from, which picks the name that runs it: `LQR`, `LQI`, `LQG`, and `LQGI` run `design::state_feedback`'s, and `ADRC` runs `design::adrc`'s |
| `LQG` | Runs an LQG, an LQR on an estimator's estimate: the `StateFeedback` of a design with an estimator and no integrators |
| `LQGI` | Runs an LQGI, an LQI on an estimator's estimate: the `StateFeedback` of a design with an estimator and integrators |
| `LQI` | Runs an LQI on the measured state: the `StateFeedback` of a design with integrators and no estimator |
| `LQR` | Runs an LQR on the measured state: the `StateFeedback` of a design with no integrators and no estimator |
| `LQShape` | Lists the sizes of an LQ controller, such as its states, inputs, and integrators, and its optional features |
| `MPC` | Runs a model-predictive controller on the measured state, or on an estimator's estimate of it |
| `MPCArtifacts` | Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC |
| `MPCCost` | Weights an MPC's output error, its moves, and each input's distance from its target |
| `MPCHorizonSuggestion` | Holds the horizons `suggest_mpc_horizon` suggests for an MPC |
| `MPCShape` | Lists the sizes of an MPC, such as its states, inputs, horizons, and limited outputs, and its optional features |
| `NMPC` | Runs a nonlinear MPC, which plans ahead on the plant's nonlinear equations on every tick |
| `NMPCShape` | Lists the sizes of a nonlinear MPC: its states, inputs, horizon, and limits |
| `NoEstimator` | Stands for the estimator of a law that measures its state: none, an empty type, so a `[[no_unique_address]]` member of it takes no storage |
| `OptimumLimits` | Bounds an extremum-seeking controller's estimate û of the optimum |
| `OutputLimits` | Constrains the listed plant outputs over an MPC's whole horizon, as soft constraints by default |
| `PController` | Names the proportional controller, a `PIDController` without an integral or a derivative |
| `PDController` | Names the PD controller, a `PIDController` without an integral |
| `PerChannel` | Runs a filter for each entry of a vector, as `design::per_channel` lists them |
| `PIController` | Names the PI controller, a `PIDController` without a derivative |
| `PIDController` | Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it |
| `PIDGains` | Holds a PID's continuous-time gains, its setpoint weights, its derivative filter, and its tracking time |
| `PIDMode` | Picks the terms a `PIDController` computes |
| `PiecewiseAffineLaw` | Runs an explicit MPC: finds the region that the state and the reference are in, and applies that region's gains, u = F·θ + g |
| `PRController` | Runs a proportional-resonant (PR) controller, which tracks a sine at its resonance without steady-state error |
| `Prefilter` | Runs a law on a filtered reference, as `design::prefilter` designs it |
| `PRGains` | Holds a proportional-resonant law's gains, frequency, and tracking time, which `PRController` retunes at run time |
| `PRSpec` | Sets a proportional-resonant controller's proportional gain, resonant gain, resonant frequency, and bandwidth |
| `RepetitiveController` | Runs a repetitive controller beside a base controller, and learns the correction that cancels a periodic error |
| `RepetitiveGains` | Holds a repetitive controller's period, learning gain, robustness filter, and phase lead, which `RepetitiveController` retunes at run time |
| `RepetitiveSpec` | Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter DC gain, and phase lead |
| `Scheduled` | Runs a gain schedule: interpolates the gains as the variable you measure moves, or for an MPC switches to the nearest design |
| `Series` | Runs a law, a filter on its command, and the actuator's limits, as `design::series` designs them |
| `SlackWeight` | Prices the violation of an MPC's soft limits against the rest of its cost |
| `SMCController` | Runs a first-order sliding-mode controller, which drives the tracking error onto a line in the error and error-rate plane and holds it there |
| `SMCGains` | Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant input gain b₀, and boundary-layer thickness φ |
| `SmithPredictor` | Runs a Smith predictor: a primary controller on the plant's output with the dead time taken out of the feedback |
| `StateFeedback` | Runs a state-feedback law, `u = u − K·(x̂ − x )`, on the measured state or on an estimator's estimate of it |
| `STSMCController` | Runs a super-twisting controller, a sliding mode with a continuous command |
| `STSMCGains` | Specifies a super-twisting controller's gains k₁ and k₂, plant input gain b₀, surface slope λ, linear gain k_lin, and smoothed-sign half-width φ |
| `STSMCSpec` | Specifies a super-twisting controller by the bound L on the matched disturbance's rate, \|ḋ\| ≤ L |
| `Sum` | Runs a controller and what `design::augment` or `design::feedforward` adds to its command, inside the limits of the actuator |
| `SwitchedController` | Switches one command between three SISO controllers, a normal one, an experiment, and a backup, without a bump |
| `SwitchHysteresis` | Keeps a table of MPC designs from switching back and forth where the scheduling variable moves about a boundary |
| `SwitchMode` | Names the law of a `SwitchedController` that drives the plant |
| `TerminalCost` | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it |
| `Through` | Leaves a channel without a filter, a curve, or a dead zone, in the list of `design::per_channel` |
| `WarmStartActiveSetSolver` | Solves an MPC's or an MHE's QP by the active-set method, starting from the last tick's answer. It is their default (+1 more overload) |

## Observers & estimators

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AttitudeNoise` | Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its initial uncertainty |
| `class` | Says what an estimator's last update did: took the reading, refused it, or rejected it by a gate |
| `ComplementaryFilter` | Fuses a gyroscope's rates with an accelerometer's tilt to estimate an orientation (+1 more overload) |
| `ComplementaryResult` | Holds a complementary filter design: its crossover time constant τ, and whether and why it failed |
| `ComplementarySpec` | Sets a complementary filter's crossover by its time constant τ, where the rate hands over to the reading |
| `DelayedINSNavigator` | Runs an INSNavigator whose aiding readings may arrive late, such as a GNSS fix, each applied at the time it was taken |
| `DOB` | Runs a disturbance observer, which estimates the disturbance at the plant's input and subtracts it from your controller's command |
| `DOBResult` | Design result for the disturbance observer, Ohnishi's Pₙ⁻¹·Q |
| `DOBSpec` | Sets the Q filter of a disturbance observer, as in `DOBSpec{.bandwidth = 200.0}` |
| `ErrorStateJacobian` | Holds the transition F and the noise input G of one step of an error state |
| `ErrorStateKalmanFilter` | Runs an error-state Kalman filter, which estimates the small error of a state you integrate yourself |
| `ESKFOrientationFilter` | Runs an error-state Kalman filter that estimates an orientation and the gyroscope's bias from an IMU, with or without a magnetometer |
| `ESKFPredictFn` | Callable that returns one predict step's transition F, or F and G in an |
| `ESKFResult` | Holds an error-state Kalman filter design: the process-noise density, the readings' covariance, the initial covariance, and whether and why it failed |
| `ESO` | Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped disturbance on it |
| `ESOResult` | Holds an extended-state observer design: the continuous gains β and the discrete ESO at Ts |
| `ESOSpec` | Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀ |
| `ExtendedKalmanFilter` | Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it at the estimate |
| `FixedGainObserver` | Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give |
| `Geodetic` | Holds a position on the WGS-84 ellipsoid, as a GNSS receiver gives it: latitude, longitude, and height |
| `HeldReadings` | Sets how many aiding readings a DelayedINSNavigator holds at once until its navigator reaches them |
| `IMUSample` | Holds one IMU sample in the body frame |
| `InitialCovariance` | Starts a recursive Kalman filter, or a moving-horizon estimator, from the error covariance given |
| `InnovationDeadband` | Makes a disturbance observer ignore an innovation smaller than the threshold |
| `InnovationDOB` | Runs an innovation DOB, which estimates a disturbance from the error of your model's prediction and subtracts it from the command |
| `InnovationDOBResult` | Holds an innovation DOB design: its tuning, the per-sample innovation weight and leak it runs at Ts, its deadband and limits, and the status |
| `InnovationDOBSpec` | Tunes an innovation DOB in physical units, by its bandwidth and its leak time |
| `InnovationGate` | Rejects a reading whose normalized innovation squared, νᵀ S⁻¹ ν with S = C P Cᵀ + R, passes a threshold |
| `InputDelayStates` | Says who holds an MHE's input delay states: the runtime, which records the inputs applied, or the window, which estimates them |
| `INSNavigator` | Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings |
| `INSNoise` | Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty |
| `INSState` | Holds a strapdown navigation state: orientation, velocity, position, and the IMU's biases |
| `KalmanFilter` | Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick |
| `KalmanNoise` | Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts |
| `KalmanResult` | Names the steady-state Kalman filter's design: ObserverResult of the Kalman kind, design::kalman's result (and design::observer's with a KalmanNoise) |
| `LateReadings` | Runs an ExtendedKalmanFilter or an UnscentedKalmanFilter whose readings may arrive late, each applied at the time it was taken |
| `Lookback` | Sets how many steps back a late reading may reach, on `LateReadings` or `DelayedINSNavigator` |
| `MadgwickFilter` | Runs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer, or the first two alone, by gradient descent |
| `MadgwickGains` | Gives the gain β of a Madgwick filter directly |
| `MadgwickResult` | Holds a Madgwick filter design: its gain β, and whether and why it failed |
| `MadgwickSpec` | Sets a Madgwick filter's gain from its gyroscope's measurement error |
| `MahonyFilter` | Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer, or the first two alone |
| `MahonyGains` | Sets the proportional and integral gains of a Mahony filter, which act on the orientation error |
| `MahonyResult` | Holds a Mahony filter design: its gains Kp and Ki, and whether and why it failed |
| `MHE` | Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and holds the estimate inside limits |
| `MHEResult` | Holds a moving-horizon estimator design: the window QP's data, which `design::mhe` forms and `damp::MHE` runs on |
| `MHEShape` | Lists the sizes of a moving-horizon estimator, such as its states, readings, and window, and its optional features |
| `NavFrame` | Selects the local level navigation frame: NED, the default, or ENU |
| `ObserverGain` | Gives a filter's innovation gain M directly, in place of a noise or poles |
| `ObserverJordanPoles` | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective |
| `ObserverPoles` | Places a filter's error poles, as a Luenberger observer's, in place of a KalmanNoise's Kalman gain |
| `ObserverResult` | Holds a filter design: its discrete model, the innovation gain M, the predictor gain L = A·M, the error poles, and for a Kalman gain the noise and the steady-state covariance P |
| `ObserverShape` | Lists the sizes of a Kalman filter or an observer: its states, inputs, readings, and disturbances |
| `OrientationEstimate` | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope |
| `RecursiveArrival` | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹ |
| `ReferenceFrame` | Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU |
| `ScalarEstimate` | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope |
| `SigmaPoints` | Sets where an UnscentedKalmanFilter's sigma points lie, and how they are weighted |
| `UnscentedKalmanFilter` | Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian |

Functions

| Name | Description |
| --- | --- |
| `align_orientation` | Returns the orientation of one accelerometer and one magnetometer reading, to start an attitude filter from (TRIAD) |
| `complementary` | Designs a complementary filter from its crossover time constant τ |
| `dob` | Designs the disturbance observer of a continuous nominal plant sampled at Ts, with a Q filter of NQ first-order sections (+1 more overload) |
| `ecef_from_geodetic` | Returns the Earth-centered, Earth-fixed coordinates [m] of a geodetic position on WGS-84 |
| `enu_from_geodetic` | Returns the position of a geodetic point in ENU about an origin [m], for GNSS aiding |
| `enu_from_ned` | Converts a NED vector to ENU |
| `eskf_imu` | Designs an attitude filter for a gyroscope and an accelerometer, from the noise of the two sensors |
| `eskf_marg` | Designs an attitude filter for a gyroscope, an accelerometer, and a magnetometer, from their noise |
| `eso` | Designs an extended-state observer of a first- or second-order chain, every pole at −ωo, deployed at Ts (+3 more overloads) |
| `gravity_nav` | Returns the gravity vector in the navigation frame [m/s²] |
| `heading` | Returns the heading of a body axis [rad], from north toward east, in an orientation |
| `heading_from_baseline_nav` | Computes the heading of a baseline between two antennas, from north toward east, for `update_heading` |
| `innovation_dob` | Designs an innovation DOB updated every Ts, tuned in physical units by a bandwidth and a leak time (+1 more overload) |
| `ins_aid_position` | Predicts the position of an antenna or a marker at a lever arm from the IMU |
| `ins_eskf` | Designs the filter of a strapdown inertial navigator from the noise of its IMU and of a position reading |
| `ins_predict` | Integrates one IMU sample into a state and propagates its error's covariance, for a filter you hold yourself |
| `ins_update_heading` | Corrects a state with a heading reading, such as a dual-antenna baseline's or a compass's, for a filter you hold yourself (+1 more overload) |
| `ins_update_orientation` | Corrects a state with an orientation reading, such as a motion-capture system's, for a filter you hold yourself (+1 more overload) |
| `ins_update_pose` | Corrects a state with a position, then an orientation, such as a camera's pose, for a filter you hold yourself (+1 more overload) |
| `ins_update_pose_heading` | Corrects a state with a position, then a heading, such as a dual-antenna GNSS receiver's, for a filter you hold yourself (+1 more overload) |
| `ins_update_position` | Corrects a state with a position reading, y = p + R·ℓ with the lever arm ℓ, for a filter you hold yourself (+1 more overload) |
| `ins_update_velocity` | Corrects a state with a velocity reading at the IMU, for a filter you hold yourself (+1 more overload) |
| `ins_update_zupt` | Corrects a state with a velocity of zero while the IMU is known to be at rest (ZUPT), for a filter you hold yourself (+1 more overload) |
| `kalman` | Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE for the process noise Q and the measurement noise R (+1 more overload) |
| `madgwick` | Designs a Madgwick filter from the gain β you choose (+1 more overload) |
| `mahony` | Designs a Mahony filter from its proportional and integral gains |
| `mechanize_step` | Integrates one IMU sample, as read, into a navigation state, less the state's biases |
| `mechanize_step_from_corrected` | Integrates one IMU sample, its biases already taken off, into a navigation state |
| `mhe` | Designs a moving-horizon estimator on a discrete plant, a window QP over the last NH + 1 states with Q per step (+2 more overloads) |
| `ned_from_enu` | Converts an ENU vector to NED |
| `ned_from_geodetic` | Returns the position of a geodetic point in NED about an origin [m], for GNSS aiding |
| `observer` | Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise, placed at z-plane error poles, or given (+1 more overload) |
| `reading_variance` | Computes the variance of one reading from its sensor's noise density, for the diagonal of KalmanNoise::R |
| `specific_force_at_rest` | Returns the specific force that an accelerometer at rest reads in an orientation |

## Identification on target

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AdaptationGate` | Decides whether a new set of parameter estimates goes to what uses it, from its confidence, its change, and whether it has settled |
| `AdaptationGateSpec` | Sets what an AdaptationGate asks of a set of parameters before it allows it. A rule left out is off |
| `Chirp` | Generates a chirp, a sine whose frequency sweeps from one value to another over a set time |
| `ChirpMode` | Selects how a chirp's frequency moves from its start to its end |
| `ChirpResult` | Holds the design of a chirp: its spec, its period, and whether and why it failed |
| `ChirpSpec` | Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law |
| `class` | Names the state of a relay test |
| `FilteredSignal` | Holds one signal after a state-variable filter: its filtered value and first two derivatives |
| `FirstOrderPlantEstimator` | Estimates a first-order plant's gain K and time constant τ online, from its output and input samples |
| `FirstOrderPlantEstimatorResult` | Holds a first-order plant estimator's design: its RLS on y[k] = a·y[k−1] + b·u[k−1], its confidence scale, and whether and why it failed |
| `FirstOrderPlantEstimatorSpec` | Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator |
| `FOPDTFitResult` | Holds an FOPDT fit: the model, the point the step started from, the residual, and whether and why the fit failed |
| `FrequencyResponseEstimator` | Measures a plant's frequency response at a table of frequencies, from its input and output samples |
| `FrequencyResponseEstimatorResult` | Holds a frequency-response estimator's design: its frequencies, the samples of each point, its period, and whether and why it failed |
| `FRFFeatureKind` | Tells a peak of \|G\| (a resonance) from a valley (an anti-resonance) |
| `FRFFeatureResult` | Holds the peaks and the valleys of a measured frequency response |
| `FRFMargins` | Holds the stability margins of a measured open loop |
| `FRFPoint` | Holds one measured point G(j2πf) of a frequency response: its magnitude, phase, and coherence |
| `FrictionFitResult` | Holds a friction fit: the curve's parameters, the offset in the data, the residual, and whether and why the fit failed |
| `Impulse` | Generates an impulse, a rectangular pulse of a set height and width, then 0 |
| `ImpulseResult` | Holds the design of an impulse: its spec, the samples the pulse lasts at Ts, and whether and why it failed |
| `ImpulseSpec` | Sets an impulse's height and its width |
| `LimitCycle` | Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled |
| `ModeExtractorResult` | Holds the peaks or the valleys of a measured frequency response, at most MaxModes of them |
| `ModeExtractorSpec` | Sets which peaks and valleys the extraction keeps from a measured frequency response |
| `MultiSine` | Generates a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose |
| `MultiSineResult` | Holds the design of a multi-sine: its spec, its period, and whether and why it failed |
| `MultiSineSpec` | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each |
| `ParameterDriftMonitor` | Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one |
| `ParameterDriftMonitorResult` | Holds a residual drift monitor's design: its tuning, the per-sample weights of its two averages at Ts, its warm-up sample count, and whether and why it failed |
| `ParameterDriftMonitorSpec` | Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor |
| `ParameterEstimatorResult` | Holds a parameter estimator's design: its model function, and its filter's noise and start on [x; θ] |
| `ParameterLimits` | Keeps an estimator's parameters θ inside bounds, one pair per parameter, after each update |
| `ParameterWalk` | Says how fast each estimated parameter may drift, as the density of a random walk |
| `PlantParameterEstimator` | Runs the estimator of `design::parameter_estimator`: a plant's physical parameters, and its state, from the input applied and the readings |
| `PRBS` | Generates a pseudo-random binary sequence, which switches a command between two opposite levels in a fixed, repeatable pattern |
| `PRBSResult` | Holds the design of a PRBS: its spec, its length in chips, its period, and whether and why it failed |
| `PRBSSpec` | Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed |
| `Ramp` | Generates a ramp, which moves a command from 0 to a target at a constant rate and holds it there |
| `RampResult` | Holds the design of a ramp: its spec, its period, and whether and why it failed |
| `RampSpec` | Sets a ramp's target, its rate, and how long the target is held |
| `RelayAutotuneOutput` | Holds what one tick of a RelayAutotuner returns: the command to apply, and the result once there is one |
| `RelayAutotuner` | Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives |
| `RelayTestResult` | Holds a relay test's design: the relay, the experiment around it, and whether and why it failed |
| `RelayTestSpec` | Specifies the relay amplitudes and hysteresis for a relay-feedback experiment |
| `ResonantMode` | Holds one resonance or anti-resonance of a measured frequency response |
| `RingDownFitResult` | Holds a ring-down fit: the mode, the level it swings about, the residual, and whether and why the fit failed |
| `RLS` | Runs a recursive least squares estimator, which fits a linear regression's NP parameters to one sample at a time |
| `RLSGains` | Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀ |
| `RLSResult` | Holds a recursive least squares design for NP parameters: its tuning, the forgetting factor at its period, the estimate it starts from, its box, and whether and why it failed |
| `RLSState` | Holds an RLS runtime's state: the estimate, its covariance, and the last update's prediction, residual, and gain |
| `StateVariableFilter` | Runs a state-variable filter on several signals at once, for their filtered values and first two derivatives |
| `StateVariableFilterResult` | Holds the design of a state-variable filter: the filter's discrete model at Ts, which every signal shares, and whether and why the design failed |
| `StateVariableFilterSpec` | Sets a state-variable filter by its cutoff, the frequency of its triple pole |
| `Step` | Generates a single step of a command, held for a set time or until the plant's output settles |
| `SteppedSine` | Generates a stepped sine, which runs a sine at one frequency after another from a table |
| `SteppedSineResult` | Holds the design of a stepped sine: its spec, the samples it runs at each frequency, its period, and whether and why it failed |
| `SteppedSineSpec` | Sets a stepped sine's table of frequencies, its amplitude, and how many periods of each it runs |
| `StepResult` | Holds the design of a step: its spec, its period, and whether and why it failed |
| `StepSpec` | Sets a step's level, how long it is held, and when the plant's output counts as settled |
| `StepTrain` | Generates a step train, which alternates a command between two opposite levels for a set number of cycles |
| `StepTrainResult` | Holds the design of a step train: its spec, its period, and whether and why it failed |
| `StepTrainSpec` | Sets a step train's two levels, how long each is held, and how many cycles it runs |
| `Timeout` | Sets the maximum duration a relay-feedback experiment may run before failing |
| `Tone` | Sets the amplitude, frequency, and phase of one sine in a multi-sine |

Functions

| Name | Description |
| --- | --- |
| `chirp` | Designs a chirp from its amplitude, its two frequencies, and its duration, at the sample period Ts |
| `extract_frf_features` | Finds at most MaxPeaks local maxima and MaxValleys local minima of \|G\| in the table |
| `extract_modes` | Finds at most MaxModes local maxima of \|G\| in the table, the highest first |
| `extract_valleys` | Finds at most MaxModes local minima of \|G\| in the table, the deepest first |
| `first_order_plant_estimator` | Designs an online estimator of a first-order plant's gain K and time constant τ from (y, u) sampled every Ts (+1 more overload) |
| `fit_fopdt` | Fits a first-order-plus-dead-time model to a recorded step test, the time, input, and output of each sample |
| `fit_friction` | Fits Fc, Fs, vs, Fv, and an offset to the forces measured at a set of steady speeds |
| `fit_ring_down` | Fits a mode's natural frequency and damping ratio to a recorded free vibration |
| `frequency_response_estimator` | Designs an estimator of a plant's frequency response at a stepped sine's frequencies, one after another, sampled every Ts (+3 more overloads) |
| `impulse` | Designs an impulse from its height and its width, at the sample period Ts (+1 more overload) |
| `margins_from_frf` | Finds the gain crossover and the phase crossover of the table, and the margin at each |
| `multi_sine` | Designs a multi-sine from its table of tones, at the sample period Ts |
| `parameter_drift_monitor` | Designs a drift monitor on a model's residual, which compares a fast average of it with a slow one, updated every Ts (+1 more overload) |
| `parameter_estimator` | Designs an estimator of a plant's physical parameters, such as a mass and a friction, that runs beside its loop on the inputs and the readings |
| `prbs` | Designs a PRBS from its level, its order, and its chip period, at the sample period Ts |
| `ramp` | Designs a ramp from its target, its rate, and its hold time, at the sample period Ts |
| `relay_test` | Designs a relay-feedback test that measures a plant's ultimate gain and period, and checks its relay, operating point, limit cycle, timeout, and actuator limits (+1 more overload) |
| `rls` | Designs a recursive least squares estimator for NP parameters, updated every Ts (+1 more overload) |
| `schroeder_multi_sine` | Designs a multi-sine from its table of tones with Schroeder's phases, at the sample period Ts |
| `state_variable_filter` | Designs a third-order state-variable filter with its triple pole at a given frequency, deployed at Ts (+1 more overload) |
| `step` | Designs a step from its level, its hold times, and its settling tolerance, at the sample period Ts |
| `step_train` | Designs a step train from its level, its hold time, and its number of cycles, at the sample period Ts |
| `stepped_sine` | Designs a stepped sine from its table of frequencies, its amplitude, and its periods per frequency, at the sample period Ts |
| `with_schroeder_phases` | Returns a multi-sine's spec with the phase of each tone set by Schroeder's rule |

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
| `ExactDifferentiator` | Runs an exact differentiator, which estimates a signal's derivative without differencing its noise |
| `ExactDifferentiatorResult` | Holds the design of an exact differentiator: its spec, its period, and whether and why it failed. ExactDifferentiator runs it |
| `ExactDifferentiatorSpec` | Sets an exact differentiator from a bound L on its signal's second derivative |
| `FIRBandSpec` | Sets the length, the band, and the window of a band-pass or band-stop FIR |
| `FIRFilter` | Runs a FIR filter, such as a low-pass with linear phase |
| `FIRResult` | Holds the taps of a FIR filter, which FIRFilter runs |
| `FIRSpec` | Sets the length, the cutoff, and the window of a low-pass or high-pass FIR |
| `FirstOrderSection` | Runs a first-order IIR section, such as a high-pass (washout) or a low-pass |
| `FirstOrderSectionResult` | Holds the coefficients of a first-order section, which FirstOrderSection runs |
| `FIRType` | Names the band a FIR design passes, for design::fir and matlab::fir1 |
| `FIRWindow` | Names the window that shapes the truncated impulse response of a FIR design |
| `FrequencyLimits` | Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz |
| `Goertzel` | Measures a signal's amplitude and phase at one known frequency, over blocks of samples |
| `HarmonicAnalyzer` | Measures a signal's fundamental and its harmonics, with their total harmonic distortion, over blocks of samples |
| `LowPass` | Runs a Butterworth low-pass of order N, as second-order sections in series |
| `LowPassResult` | Holds a Butterworth low-pass of order N as its second-order sections, which LowPass runs |
| `MedianFilter` | Removes spikes from a signal by taking the median of its last N samples |
| `MovingAverage` | Averages the last N samples, which smooths a signal and removes a ripple with its harmonics |
| `MSTOGI` | Generates a signal's in-phase and quadrature pair about one frequency, the quadrature free of the input's DC offset |
| `NLMSFilter` | Runs a FIR filter that learns its weights from a desired signal (normalized LMS) |
| `NLMSSpec` | Sets the length and the adaptation rate of an NLMSFilter |
| `PLL` | Runs a phase-locked loop, which follows the phase and the frequency of a single-phase or a three-phase sine |
| `PLLResult` | Holds the design of a phase-locked loop: its spec, its period, its frequency band, its loop filter's PI design, the input it locks to, and whether and why it failed |
| `PLLSpec` | Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio |
| `PositiveSequence` | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input |
| `QuadraturePair` | Holds a signal's band-passed copy and the same signal 90° behind, as `SOGI` and `MSTOGI` return them |
| `ResonanceSpec` | Sets the center and the quality factor of a notch, a band-pass, or an all-pass |
| `SecondOrderSectionsResult` | Holds an IIR filter as a cascade of second-order sections, which BiquadCascade runs |
| `SecondOrderSpec` | Sets the cutoff and the quality factor of a second-order low-pass or high-pass |
| `SinglePhase` | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis |
| `SinglePhasePLL` | Locks to the phase and the frequency of a single-phase signal |
| `SOGI` | Filters a sine, and gives the same sine a quarter period behind, at a frequency you set on each tick |
| `SOGIFLL` | Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone |
| `SOGIFLLResult` | Holds the design of a SOGI-FLL: its spec, its period, its frequency limits, and whether and why it failed. SOGIFLL runs it |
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
| `exact_differentiator` | Designs an exact differentiator, which estimates a signal's derivative without differencing its noise (+1 more overload) |
| `fir` | Designs a low-pass or a high-pass FIR from its cutoff (+3 more overloads) |
| `highpass` | Designs a Butterworth high-pass of order N in sections, which BiquadCascade runs (+1 more overload) |
| `highpass_1st` | Designs the continuous first-order high-pass, for an analysis in s (+1 more overload) |
| `highpass_2nd` | Designs the continuous second-order high-pass, for an analysis in s (+1 more overload) |
| `highshelf` | Designs a high shelf from its corner, its gain, and its Q, which `Biquad` runs (+1 more overload) |
| `lowpass` | Designs the continuous Butterworth low-pass of order N, for an analysis in s (+1 more overload) |
| `lowpass_1st` | Designs the continuous first-order low-pass, for an analysis in s (+1 more overload) |
| `lowpass_2nd` | Designs the continuous second-order low-pass, for an analysis in s (+1 more overload) |
| `lowshelf` | Designs a low shelf from its corner, its gain, and its Q, which `Biquad` runs (+1 more overload) |
| `mstogi` | Designs the generator as a continuous-time state-space model (+1 more overload) |
| `negative_sequence_ab` | Computes the negative-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| `notch` | Designs the continuous notch, for an analysis in s (+1 more overload) |
| `pade_delay_1st` | Approximates a time delay by a first-order transfer function in s (+1 more overload) |
| `pade_delay_2nd` | Approximates a time delay by a second-order transfer function in s (+1 more overload) |
| `peaking` | Designs a peaking section from its center, its gain, and its Q, which `Biquad` runs (+1 more overload) |
| `pll` | Designs a phase-locked loop about a nominal frequency, its PI loop filter computed from the phase loop's natural frequency and damping ratio (+1 more overload) |
| `positive_sequence_ab` | Computes the positive-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| `second_order_sections` | Factors a transfer function in z into sections, which BiquadCascade runs (+1 more overload) |
| `sogi` | Designs the generator as a continuous-time state-space model (+1 more overload) |
| `sogi_fll` | Designs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone from a starting guess (+1 more overload) |
| `to_coeffs` | Converts a model with one state to the coefficients of a first-order section (+4 more overloads) |

## Trajectories (motion pack, opt-in)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AccelerationLimit` | Limits the acceleration of a move, \|a\| ≤ max, where it speeds up, and where it slows down unless a DecelerationLimit is there |
| `AxisGains` | Sets how a JerkLimitedAxis goes to its target |
| `AxisState` | Holds an online axis's velocity and acceleration |
| `CamFollower` | Follows a leader through a cam table |
| `CamProfileResult` | Holds a cam table, the follower's position as a function of the leader's over one cycle |
| `CartesianMoveResult` | Holds a task-space move slowed as a whole, for Trajectory to play |
| `CornerRadius` | Rounds the corners of a move through Waypoints, so that it passes them without a stop |
| `DecelerationLimit` | Limits the acceleration where a move slows down, for an axis that brakes harder or softer than it speeds up |
| `EI` | Shapes with 3 impulses over about one damped period, and lets a small vibration through at the mode's frequency for a wider band around it |
| `ElectronicGear` | Follows a leader at a fixed ratio and phase, as PLCopen's MC_GearIn does |
| `EndBoundary` | Sets the state that a move ends in: its position, then as many of its derivatives as you give, in order |
| `InputShaper` | Shapes a command stream so that a flexible mode is left at rest |
| `InputShaperResult` | Holds an input shaper's impulses, their amplitudes and delays |
| `JerkLimit` | Limits the jerk of a move, \|j\| ≤ max, which makes it an S-curve |
| `JerkLimitedAxis` | Follows a moving velocity target on one axis, under velocity, acceleration, and jerk limits |
| `Jet` | Holds a position and its first N − 1 time derivatives: d[k] is the k-th |
| `JointLimits` | Limits the velocity and the acceleration of each joint that moves a tool along a path |
| `JointPath` | Holds each joint's position along a path, a cubic spline in the path coordinate |
| `law_family` | A cam deploys as CamFollower. Law<kRes, T> holds the table as a constant of the type, in flash; ::Tunable and ::Dense hold it as a member (+2 more overloads) |
| `LinearPath` | Gives the points of a straight line in space or in the plane, for a path planner |
| `MotionProfile` | Requires a planned move that a Trajectory can play: `eval(t)` over [0, duration], `success`, and `status` |
| `MoveGroupResult` | Holds the moves of several axes that start and finish together, for one Trajectory to play |
| `PathSpeeds` | Sets the tool's speed along the path at each end of a design::topp move, at rest where left out |
| `PolyTrajectoryResult` | Holds a planned polynomial move, its coefficients and its duration, for a Trajectory to play |
| `RiseSamples` | Holds a rise law sampled into the knots of a cam table (`design::sample_rise_law`) |
| `ScurveResult` | Holds a planned S-curve move, its phases of constant jerk, for a Trajectory to play |
| `ScurveSegment` | Holds one phase of an S-curve, of constant jerk, with the state at its start |
| `ShaperSet` | An InputShaper's impulses: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. None, in a shaper without a design |
| `SnapLimit` | Smooths an S-curve further, by limiting its snap, the rate of its jerk, which otherwise steps |
| `SnapLimitedResult` | Holds a planned snap-limited S-curve, its phases of constant snap, for a Trajectory to play |
| `SnapSegment` | Holds one phase of a snap-limited S-curve, of constant snap, with the state at its start |
| `SplineResult` | Holds a planned spline, its knots and the coefficients of each segment, for a Trajectory to play |
| `StartBoundary` | Sets the state that a move starts from: its position, then as many of its derivatives as you give, in order |
| `Times` | Sets when a move passes each of its Waypoints and arrives at its end, in place of limits |
| `ToolPath` | Gives the points of a curve in space with a tool perpendicular to it, for a path planner: a weld, a bead of glue, or a cut |
| `TOPPResult` | Holds the least-time move along a path, for Trajectory to play |
| `Trajectory` | Plays a planned move on a clock, one commanded state per tick |
| `TrajectoryState` | Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time |
| `TrapezoidalResult` | Holds a planned trapezoidal move, its phases of constant acceleration, for a Trajectory to play |
| `TrapezoidalSegment` | Holds one phase of a trapezoidal move, of constant acceleration, with the state at its start |
| `VelocityLimit` | Limits the velocity of a move, \|v\| ≤ max |
| `WaypointMoveResult` | Holds a move through waypoints under limits, for a Trajectory to play |
| `WaypointPhase` | Holds one phase of a move through waypoints, of constant jerk on every axis, with the state at its start |
| `Waypoints` | Lists the points that a move goes through between its two ends |
| `Zero` | Stands for 0 on every axis, however many a move has: the type of kZero |
| `ZV` | Shapes with 2 impulses, the shortest sequence that leaves the mode at rest: half a damped period long, and the least robust to an error in the frequency |
| `ZVD` | Shapes with 3 impulses over one damped period, so the residual vibration's derivative in the frequency is zero too |
| `ZVDD` | Shapes with 4 impulses over a period and a half, so two derivatives of the residual vibration are zero: the most robust to the frequency, and the longest |

Functions

| Name | Description |
| --- | --- |
| `cam_profile` | Designs the cam table from a spline over the leader's position |
| `cartesian_move` | Designs the move, with an S-curve along the path that is slowed as a whole |
| `cubic_rise` | Returns a cubic rise, whose acceleration steps where it meets a dwell |
| `cycloidal_rise` | Returns a cycloidal rise, whose acceleration is one period of a sine |
| `eval_jet` | Returns a planned move's position and its first N − 1 derivatives at time t, as `profile.eval_jet<N>(t)` does, for a template |
| `input_shaper` | Designs the shaper for one mode, sampled at Ts (+1 more overload) |
| `modified_sine_rise` | Returns a modified-sine rise, whose low peak velocity suits a heavy follower |
| `modified_trapezoid_rise` | Returns a modified-trapezoid rise, which has the lowest peak acceleration of the standard rises |
| `periodic_spline` | Designs the periodic spline of either order |
| `poly_rise` | Designs the rise from 0 to a height, as its parameter goes from 0 to 1 |
| `quintic_rise` | Returns a quintic rise, whose acceleration is 0 at its ends (the 3-4-5 polynomial) |
| `sample_rise_law` | Samples one rise over a stretch of the leader's travel (+1 more overload) |
| `septic_rise` | Returns a septic rise, whose acceleration and jerk are 0 at its ends (the 4-5-6-7 polynomial) |
| `shaper_capacity` | The longest delay of an input shaper's Law: the design's. One made at start-up has none to give the type, and does not compile |
| `shaper_set` | The impulses of the design r: nullopt for a failed one, or one whose longest delay is past max_delay |
| `topp` | Designs the move, with every point of it at some joint's velocity or acceleration limit |
| `trajectory` | Designs a move from one state to another, under limits in the least time, or in a time that you give (+1 more overload) |

## Robot kinematics (motion pack, opt-in)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `ArmFollower` | Solves an arm's inverse kinematics along a path, each point from the last answer, for design::cartesian_move and design::topp |
| `ArmPoseNoise` | Sets how far an arm's joints move between readings, how well their start is known, and the noise of their readings |
| `ArmPoseParts` | Lists the options an arm-pose filter holds storage for, each switched on by its design; combine them with `\|` |
| `ArmPoseSlot` | Which of an arm-pose filter's optional members an Off stands in for (Off, maybe) |
| `Assembly` | Selects the branch of a five-bar's forward map: on which side of its elbows the end-effector is, seen with the left elbow on the left |
| `CartesianMap` | Maps a gantry's actuators to its axes, each by a gain and an offset of its own |
| `CoreXY` | Maps the two motors of a CoreXY belt machine to its head's x and y |
| `DHChain` | Describes an arm by its N joints and the links between them, base first, in Denavit–Hartenberg parameters |
| `DHJoint` | Describes one joint by its standard (distal) DH parameters and limits |
| `Elbow` | Selects which way an arm's elbow bends, seen with the end-effector above the motors (y > 0) |
| `FiveBar` | Maps a five-bar linkage's two motor angles to its end-effector, and back |
| `FiveBarElbows` | Selects the branch of a five-bar's inverse, each arm's elbow, both outwards by default |
| `FiveBarGeometry` | Describes a symmetric five-bar linkage: its links, the spacing of its two motors, and their limits |
| `FiveBarResult` | Holds a checked five-bar linkage, for FiveBar |
| `IKSpec` | Sets how SerialArm::inverse iterates |
| `IMUMounts` | Gives each IMU's orientation in its link's DH frame, for IMUs that are not aligned with it |
| `JointSolution` | Holds the answer of an inverse, one value per joint or actuator: an angle [rad] or a length |
| `JointType` | Selects whether a joint turns or slides |
| `LinearDelta` | Maps a linear delta's three carriage heights to its platform's position, and back |
| `LinearDeltaGeometry` | Describes a linear delta: its towers, its platform, its rods, and the carriages' limits |
| `LinearDeltaResult` | Holds a checked linear delta, for LinearDelta |
| `LinkAttitude` | Runs an attitude filter on one link's IMU, for an arm whose base tilts or turns |
| `LinkAttitudeResult` | Holds a LinkAttitude's design: the attitude filter and the frame it runs on |
| `LinkLevels` | Keeps an arm's joints from drifting by the accelerometer of each link's IMU, with no other sensor |
| `PlatformMotion` | Holds where a platform is and how it moves: its pose, its velocity, and its acceleration, as a motion simulator commands them |
| `PolarMap` | Maps a polar machine's radius and angle to its tool's x and y, and back |
| `Pose` | Holds a rigid-body pose, a translation and a unit quaternion |
| `PositionAxes` | Selects which world components of a frame's position a reading gives |
| `Posture` | Says where an arm with spare joints keeps them: the joint values to stay near, and what it costs each joint to be away from them |
| `RotaryDelta` | Maps a rotary delta's three servo angles to its platform's position, and back |
| `RotaryDeltaGeometry` | Describes a rotary delta: its two platforms, its arms, its rods, and the servos' limits |
| `RotaryDeltaResult` | Holds a checked rotary delta, for RotaryDelta |
| `SCARAGeometry` | Describes the links of a series SCARA, for design::scara_arm |
| `SerialArm` | Solves the forward and inverse kinematics and the Jacobian of a serial arm of N joints |
| `SerialArm6` | Names a SerialArm with six joints, a 6R industrial arm |
| `SerialArmPoseFilter` | Runs an arm's pose filter: joint values from the relative gyro rates of the links, corrected by the readings the arm has |
| `SerialArmPoseResult` | Holds an arm-pose filter's design: the chain, the joints' noise and start, and what its options gave |
| `SerialArmResult` | Holds a serial arm's checked chain, for SerialArm |
| `Solution` | Holds the answer of a kinematic solve, true where its status is ok |
| `SolutionStatus` | Names how a kinematic solve ended |
| `SphericalWristGeometry` | Describes the links of a 6R elbow arm with a spherical wrist, for design::arm_spherical_wrist |
| `StewartGeometry` | Describes a Stewart platform: its six base anchors, its six platform anchors, its home height, and the legs' limits |
| `StewartPlatform` | Maps a Stewart platform's pose to its six leg lengths, and back |
| `StewartResult` | Holds a checked Stewart platform, for StewartPlatform |
| `SymmetricStewartGeometry` | Describes the common symmetric hexagonal rig, for design::stewart_symmetric |
| `TaskAxes` | Selects which of the target pose's six coordinates an inverse controls: the position, and the rotation about each axis |
| `ToolAim` | Holds where the end of a tool is to be and which way the tool points, with its turn about that direction left free |
| `Translation3` | Holds a translation in space, a Vec3 with names of its own |

Functions

| Name | Description |
| --- | --- |
| `arm_frames_world` | Returns the world poses of an arm's DH frames {0,…,N}, the chain's origin at the world's and its base turned by R0 |
| `arm_spherical_wrist` | Designs the arm from its four lengths |
| `delta_inset` | How much farther out a rotary delta's base joints are than its platform's: the difference of two triangles' inradii, from their sides |
| `five_bar` | Designs a five-bar linkage from its geometry, checked for FiveBar to run |
| `frame_orientations` | Returns the orientations of the DH frames {0,…,N} at the given joint values |
| `is_spherical_wrist` | Returns true when a 6R chain has a spherical wrist, the last three joints revolute with axes that meet in a point (Pieper) |
| `joint_angles_from_frame_orientations` | Returns the revolute joint angles from the orientations of the DH frames {0,…,N} |
| `linear_delta` | Designs the robot from its geometry |
| `mount` | Mounts an arm on the end of another chain, such as a second robot on the first one's flange (+1 more overload) |
| `revolute_angle_about_axis` | Returns the signed angle of a revolute joint about a known axis, from the orientations of its two links |
| `rotary_delta` | Designs the robot from its geometry |
| `scara_arm` | Designs the arm from its links and its slide |
| `select_nearest` | Picks, of several joint sets that reach one target, the one nearest a reference |
| `serial_arm` | Designs the arm from its Denavit–Hartenberg table |
| `serial_arm_pose` | Designs a filter that estimates an arm's joints from an IMU on each link |
| `stewart` | Designs the platform from its anchors |
| `stewart_symmetric` | Designs the symmetric platform from two radii and two half-angles |
| `synthetic_arm_imus` | Returns the IMU samples of every link of an arm from three successive joint vectors, for a SIL |
| `synthetic_link_imu` | Returns an IMU's sample from three successive world poses of it, for a SIL |

## Motor control pack (if present)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `DqCommand` | Clamped dq voltage command from FOController::step |
| `FOController` | Regulates a machine's dq current: a PI per axis and a decoupling feedforward, to a clamped Vdq |
| `Modulator` | Thin scheme-holding wrapper for FOC / deploy paths |
| `PwmScheme` | Carrier-based three-phase VSI modulation scheme |
| `SvmDuties` | Holds what a duty map returns: the half-bridge duties and an over-modulation flag |
| `TorqueSpeedPoint` | One sample of the SPM torque–speed envelope (MTPA i_d=0 branch) |

Functions

| Name | Description |
| --- | --- |
| `constant_power_torque_limit` | Constant-power torque ceiling Tₘₐₓ = P_rated / \|ω\| |
| `current_loop_pi` | Designs the PI of an R–L current loop 1/(L s + R) at the bandwidth ω_c, on the plant sampled at `Ts`: its zero cancels the plant's pole, and the closed loop's pole is at −ω_c |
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
| `torque` | Returns the electromagnetic torque of an SPM (i_d = 0): T_e = Kₜ i_q |
| `torque_constant_from_flux` | Kₜ = 1½ p λ [Nm/A] (amplitude-invariant) |
| `torque_constant_from_Kv` | Kₜ from hobby Kᵥ [RPM/V] (peak line-to-line / bus-volt sense) |
| `torque_speed_envelope` | Fixed table of SPM torque–speed envelope samples (host / LUT bake) |
| `voltage_circle_radius` | SVPWM voltage-circle radius Vₘₐₓ = m · Vdc / √3 |

## Embedded helpers (controls-adjacent utilities)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AdaptiveLUT1D` | Updates the values of a 1-D lookup table online from measurements, with the breakpoints fixed |
| `AdaptiveLut2D` | Updates the values of a 2-D lookup table online from measurements, with the grid fixed |
| `AdaptOutOfRange` | Selects what AdaptiveLUT1D and AdaptiveLut2D do with a sample outside the breakpoint span |
| `AffineCal` | Converts a raw reading to an engineering value with `y = gain·x + offset` |
| `AnalogCrossMode` | Names how two redundant analog channels relate in engineering units |
| `AnalogCrossResult` | Holds the value and the status that cross_check_analog returns |
| `AnalogInput` | Reads one analog sensor: checks the raw reading against its range and fault bands, then calibrates it to engineering units |
| `AxisInput` | Shapes a joystick or RC stick reading into a command |
| `AxisPosition` | Holds the position of a rotary or linear axis as an exact count together with its scale |
| `BLINK` | Generates a square wave while enabled, with separate on and off times (the BLINK flasher) |
| `Bounds` | Limits each channel of a vector to a closed interval |
| `Button` | Debounces a momentary push-button and reports its press and release edges and a long press |
| `class` | Says what an EncoderGate did with a reading (+2 more overloads) |
| `ConstantInertiaFeedforward` | Computes the torque feedforward of each axis of a decoupled drivetrain from its motion state |
| `Counter` | Counts rising edges up on one input and down on another |
| `CTD` | Counts rising edges down from a preset and signals when the count reaches 0 (the CTD down-counter) |
| `CTU` | Counts rising edges up from 0 and signals when the count reaches a preset (the CTU up-counter) |
| `CTUD` | Counts rising edges up and down and signals at the preset and at 0 (the CTUD up-down counter) |
| `Debounce` | Rejects contact bounce and brief glitches: the output adopts the input only after the input has differed from the output for the stable time |
| `DFF` | Captures a data bit on each rising edge of a clock and holds it (a D flip-flop) |
| `DLATCH` | Passes a data bit through while enabled and holds it otherwise (a transparent D latch) |
| `Dominant` | Names the input of a Latch that wins when both are true |
| `DrivePair` | Holds the left and right commands of a two-track drive |
| `EncoderGate` | Checks encoder readings before they reach the tracker, and drops the bad ones |
| `EncoderGateSpec` | Sets how far a reading may be from the prediction, and when an EncoderGate reports a fault or locks onto a new position |
| `EncoderTracker` | Tracks an encoder's position and smoothed velocity from absolute counts |
| `EncoderTrackerResult` | Holds the design of an encoder tracking loop: its bandwidth, its gains kₚ and kᵢ, its period, its starting state, whether it interpolates position, and whether and why it failed |
| `EncoderTrackerSpec` | Sets an encoder tracking loop by its bandwidth, critically damped |
| `Extrapolation` | Selects what a LUT1D, LUT2D, or LUT3D query beyond its breakpoints returns |
| `F_TRIG` | Detects a falling edge on its input (the F_TRIG block) |
| `FallingEdge` | Detects a falling edge: returns true on the tick x goes from true to false |
| `HolonomicOutput` | Holds the four wheel commands of a mecanum or omni drive in the X configuration |
| `Hysteresis` | Compares a signal with separate on and off thresholds, so noise on a crossing does not chatter the output (a Schmitt trigger) |
| `InterpolatePosition` | Makes an encoder tracker's position() return the loop's sub-count estimate, in place of the last reading extrapolated by the velocity |
| `Interpolation` | Selects how LUT1D interpolates between breakpoints (a 2-D table stays bilinear; SplineSurface gives a C¹ grid) |
| `Latch` | Holds a bit that is set by one input and cleared by another |
| `LUT1D` | Interpolates a value from a table of increasing breakpoints in one dimension |
| `LUT2D` | Interpolates a value bilinearly from a grid of breakpoints in two dimensions |
| `LUT3D` | Interpolates a value trilinearly from a grid of breakpoints in three dimensions |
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
| `SinCosCalibration` | Holds the gain and offset trims of a sine and cosine channel pair |
| `SinCosSample` | Holds one decoded sine and cosine sample: the phase in the period and the signal's amplitude |
| `SlewLimiter` | Limits how fast a value may follow its target |
| `SplineSurface` | Interpolates a smooth surface through a grid of values with a Catmull-Rom spline |
| `SR` | Holds a bit that is set by S and cleared by R, with set dominant (the SR latch) |
| `Stopwatch` | Accumulates elapsed time and reports the total since the last reset |
| `TFF` | Toggles its output on each rising edge of its input (a T flip-flop) |
| `Thermistor` | Converts the measured resistance of an NTC thermistor to a temperature |
| `ThermistorPoint` | Holds a measured point of a thermistor: its resistance at a temperature |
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
| `encoder_tracker` | Designs an encoder PLL's gains from its bandwidth, with a reading every Ts (+1 more overload) |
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
| `BodeResult` | Holds a SISO model's Bode data, its magnitude and phase at each frequency, and reads its margins and bandwidth |
| `CommandInfo` | Holds what an actuator sees of a command over a window: its peak, travel, reversals, and time on its limits |
| `DiskMarginResult` | Holds the disk margin of a SISO loop: the disk size α, and the gain and phase margins it guarantees together |
| `ErrorInfo` | Holds a response's error against a constant reference over a window, e = y − r |
| `FrequencyPoint` | Holds a model's response at one frequency, its magnitude and phase |
| `GangOfFourResult` | Holds the gang of four of a loop u = C(r − y): S, T, PS, and CS, each a state-space model on the closed loop's states |
| `GangOfSevenResult` | Holds the gang of seven of a two-degree-of-freedom loop u = K[r; y]: the gang of four of its feedback path and the reference responses |
| `HinfNormResult` | Holds the H∞ norm of a stable model, its peak gain over frequency, and the frequency of the peak |
| `ImpedanceResult` | Holds an impedance over a grid, complex and as magnitude and phase |
| `LoopDiskMarginResult` | Holds the loop-at-a-time disk margins of a square MIMO loop, one SISO disk margin per channel |
| `LoopResponseResult` | Holds a loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve over a grid |
| `LoopSummary` | Holds a loop's margins, closed-loop bandwidth, closest approach to −1, and peak sensitivity |
| `LsimResult` | Holds one response on a time grid: its outputs and its states |
| `MiddlebrookResult` | Holds Middlebrook's test of a source and a load: the minor loop gain, its margins, and the two impedances |
| `NicholsPoint` | Holds a point of the Nichols chart: the open loop's phase and magnitude at one frequency |
| `NicholsResult` | Holds a loop's locus on the Nichols chart over a grid |
| `NyquistPoint` | Holds a loop's value at one frequency, a point of its Nyquist curve, and its distance to −1 |
| `NyquistResult` | Holds a loop's Nyquist curve over a grid, and finds its closest approach to −1 |
| `OutputRun` | Matches a run with a time vector and output vectors: a SimulationResult, an LsimResult, a hybrid, or a two-rate run |
| `PoleInfo` | Holds a pole with its natural frequency, damping ratio, and time constant |
| `PoleZeroMap` | Holds the poles and zeros of a system, for a pole-zero plot |
| `RecoveryBand` | Sets the error a response counts as recovered within, in error_info: `{.error = 0.5}` |
| `ResponseInfo` | Holds the numbers of a response that settles: its extremes and its settling time |
| `RootLocusResult` | Holds a root locus: the closed-loop poles at each gain of a grid |
| `RunChannel` | Matches a channel of a run: an output's index, or a StateIndex |
| `SettlingBand` | Sets the band a response settles into, about its final value, in the measures that take one: `{.fraction = 0.05}` |
| `SigmaPoint` | Holds the singular values of G(jω) at one frequency |
| `SigmaResult` | Holds a model's singular values over a grid, and finds the peak of the largest |
| `StateIndex` | Names a state of a run, in place of an output's index, in the measures of a run: `StateIndex{1}` |
| `StepInfo` | Holds the numbers of a step response: rise time, overshoot, settling time, and peak |
| `TimeResponse` | Holds a MIMO model's response on a time grid, one input at a time |

Functions

| Name | Description |
| --- | --- |
| `arange` | Returns the values from start up to stop, stop left out, step apart (+2 more overloads) |
| `bode` | Computes the Bode data of a SISO state-space model, continuous or discrete: its magnitude and phase over a grid (+2 more overloads) |
| `command_info` | Measures what the actuator sees of a run's command over a window: its peak, travel, reversals, and time on its limits |
| `damp` | Computes the natural frequency, damping ratio, and time constant of each pole of A |
| `dcgain` | Computes the steady-state gain of a model, its response to a constant input |
| `disk_margin` | Computes the disk margin of a SISO loop L under negative feedback: the gain and phase it tolerates varying together |
| `error_info` | Measures how far a run's channel strays from r over a window, and when it is back: a disturbance's rejection |
| `gain_margin_unwrapped` | Returns the gain margin of Bode data at its critical phase crossover, the phase unwrapped |
| `gang_of_four` | Forms the gang of four of a plant P and a controller C on the error, u = C(r − y): the sensitivity, its complement, and the load and noise responses |
| `gang_of_seven` | Forms the gang of seven of a plant and a two-degree-of-freedom controller u = K[r; y]: the gang of four and the responses to the reference |
| `geomspace` | Returns num values spaced evenly on a log scale from start to end, both included: a frequency grid (+1 more overload) |
| `impedance` | Computes an impedance over a grid from a SISO impedance model |
| `impedance_from_admittance` | Computes an impedance over a grid from a SISO admittance model, Z = 1/G |
| `impulse` | Computes the impulse response of a state-space model, an impulse on each input in turn (+1 more overload) |
| `initial` | Computes the free response of a state-space model from a starting state, its input at zero |
| `linspace` | Returns num evenly spaced values from start to end, both included: a time grid (+1 more overload) |
| `loop_at_a_time_disk_margin` | Computes the disk margin of each channel of a square MIMO loop L, broken one at a time with the others closed |
| `loop_metrics` | Computes a SISO state-space loop's margins, bandwidth, and peak sensitivity in one call (+1 more overload) |
| `loop_response` | Computes a SISO state-space loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve (+1 more overload) |
| `lsim` | Computes the response of a state-space model to an input signal of your own, sampled on the grid (+1 more overload) |
| `matches_golden` | Compares a report with its committed copy at path, line by line, a carriage return at the end of a line ignored, and writes the lines that differ to err |
| `middlebrook` | Tests a source and a load for stability together by Middlebrook's criterion, from their impedances |
| `nichols` | Builds the Nichols locus from Bode data already computed (+2 more overloads) |
| `norm_h2` | Computes the H2 norm of a stable state-space model, the RMS of its output under white noise |
| `norm_hinf` | Computes the H∞ norm of a stable state-space model, the peak of its largest singular value over frequency, and where it peaks |
| `nyquist` | Computes the Nyquist curve of a SISO state-space loop over a grid (+1 more overload) |
| `phase_margin_unwrapped` | Returns the phase margin of Bode data at its critical gain crossover, the phase unwrapped |
| `poles` | Returns the poles of a state matrix, the eigenvalues of A |
| `poly_roots` | Returns the roots of a polynomial, its coefficients highest power first |
| `pzmap` | Returns the poles and zeros of a SISO transfer function (+2 more overloads) |
| `response_info` | Measures a response in a run: a channel's extremes over a window, and its settling to y_final (+1 more overload) |
| `rlocus` | Computes the root locus of a SISO state-space plant: its closed-loop poles at each gain of a grid (+1 more overload) |
| `sigma` | Computes the singular values of a state-space model's response over a grid, MIMO or SISO (+1 more overload) |
| `step` | Computes the step response of a state-space model, a unit step on each input in turn (+1 more overload) |
| `step_info` | Measures a step in a run: the rise time, overshoot, and settling time of a channel over a window, the step at its start (+2 more overloads) |
| `summarize_loop_response` | Reads a loop's margins, bandwidth, and peak sensitivity off a loop_response() result |
| `unwrap_phase` | Unwraps phase samples in degrees, removing the jumps of 360° at ±180° |
| `write_report` | Writes one law's design report: what was designed, its deployed values, its checksum, and checks of the result made here rather than read from it |

## Simulation / SIL harness (host)

Blocks (structs, classes, enums, concepts)

| Name | Description |
| --- | --- |
| `AdaptiveOptions` | Sets an adaptive solve's tolerances and step limits |
| `AdaptiveStepIntegrator` | Integrator that reports a genuine embedded local-error estimate |
| `AdaptiveStepSolver` | Solves an ODE with an adaptive step, with zero crossings, a callback after each step, an early stop, and events |
| `BackwardEuler` | Backward Euler integrator |
| `BDF2` | Backward Differentiation Formula 2 (BDF2) integrator |
| `CachedZOH` | Holds a continuous LTI plant's ZOH maps Ad and Bd for one step h, and steps the plant with them |
| `Case` | Holds a value with a name: a plant of a sweep, its measures, or a run on a figure |
| `Discrete` | Discrete-time integrator (no integration, just one step) |
| `DP45` | Dormand-Prince 5(4) adaptive integrator — the ode45 pair |
| `ErrorTolerance` | Holds an adaptive solve's local-error tolerance, one number for every state or one per state |
| `EventLine` | Marks a time on a simulation's figure, a load step or a new setpoint: a dotted line across every row, its label above them |
| `Exact` | Exact integrator for LTI systems |
| `FixedStepSolver` | Solves an ODE with any integrator at a fixed step, with a callback after each step, an early stop, and events |
| `ForwardEuler` | Forward Euler integrator |
| `FsalStep` | Keeps a step of a first-same-as-last pair with its stages, for the next step and the dense output |
| `Heun` | Heun's method (Improved Euler, RK2) integrator |
| `HybridEventAction` | Gives the mode, the input, and the state a piecewise-LTI run takes from an event on |
| `HybridSimulationOptions` | Sets what a piecewise-LTI run records and how many events it takes at most |
| `HybridSimulationResult` | Holds a piecewise-LTI run: a SimulationResult's times, states, outputs, and inputs, and the mode at each sample |
| `IntegrationResult` | Result of an integration step |
| `LogPolicy` | Says how often a piecewise-LTI run records a sample |
| `LogStride` | Records every n-th integration step of a sampled simulation, and the last of each control period |
| `NoisyOutput` | Reads an output map with Gaussian noise on each reading; `noisy` returns one |
| `PiecewiseLTI` | Holds a switched plant's modes, each a continuous LTI model of the same sizes |
| `RandomSource` | Draws seeded uniform and Gaussian numbers, the same stream on every toolchain |
| `Recorder` | Records a tick's internal signals by name; a sampled simulation hands one to a tick that takes it |
| `RK23` | Bogacki-Shampine 2(3) adaptive integrator |
| `RK3` | Classical 3rd-order Runge-Kutta (RK3) integrator |
| `RK4` | Classical 4th-order Runge-Kutta (RK4) integrator |
| `Signal` | Holds a signal recorded from inside a tick: a value each time the tick wrote it |
| `SignalNames` | Names a run's states, outputs, and inputs, for a CSV's header and a figure's legend |
| `SimulationPlotOpts` | What plot_simulation names and draws beside the runs' own traces |
| `SimulationResult` | Holds a closed-loop simulation's run: its times, states, outputs, and inputs, and what each tick read and returned |
| `SmoothingResult` | Holds a smoothed log: the estimate and its covariance at each step, from every reading, and the filter's beside them |
| `SolveResult` | Holds an ODE solve's times and states, and whether it reached the end of its span |
| `Sweep` | Holds the measures of each case of a sweep, named as the cases are |
| `SymplecticEuler` | Semi-implicit (symplectic) Euler for mechanical systems |
| `TickJitter` | Fires each tick of a sampled simulation late, by a seeded random time up to a peak |
| `TimeUnit` | Picks the unit of a figure's time axis |
| `TimeWindow` | Draws a part of a run, from .start to .end: a zoom, as a figure of its own beside the whole run's |
| `Tolerance` | Varies a parameter of a plant about its nominal value, its ends relative to it |
| `Trapezoidal` | Trapezoidal (Tustin) integrator |
| `TRBDF2` | TR-BDF2 composite integrator with an embedded error estimate (the ode23tb scheme) |
| `TwoRateSimulationResult` | Holds a two-rate run: a SimulationResult, its ticks the base ticks, and the outer law's reference at each sample |
| `XyPlotOpts` | Optional axis framing for plot_xy |
| `XySeries` | One series for a planar (x, y) scatter / path plot |

Functions

| Name | Description |
| --- | --- |
| `adaptive_solve` | Solves dx/dt = f(t, x) over a span with an adaptive step, in one call |
| `apply_wet_plotly_shell` | Apply damp's full-window HTML shell to plotlypp-generated markup |
| `bodemag` | Plot a magnitude-only Bode diagram (log frequency, dB magnitude) |
| `bodeplot` | Plot magnitude and phase Bode subplots |
| `corners` | Returns the 2ⁿ corner plants of a table of n tolerances, every parameter at one end or the other |
| `exact_lti_step` | Exact open-loop step of a single continuous LTI system |
| `extract_channel` | Extract the i-th element from each vector entry into a std::vector |
| `fires_at` | Returns whether a law that fires every divisor base ticks fires on base tick tick |
| `fixed_solve` | Solves dx/dt = f(t, x) over a span with an integrator at a fixed step, in one call |
| `impulseplot` | Plot an impulse response, one trace per input/output pair |
| `locate_zero_crossing_exact` | Locate a state zero-crossing of g(x) on an Exact LTI segment |
| `lsimplot` | Plot a forced (lsim) simulation, one trace per output |
| `nicholsplot` | Plot a Nichols chart (open-loop phase vs magnitude) with M-circle grid |
| `noisy` | Returns the output map read with Gaussian noise of standard deviation sigma on each reading |
| `nyquistplot` | Plot a Nyquist locus with the -1 critical point marked |
| `panel_color` | Plotly default colorway entry for index i within a single subplot |
| `panel_legend` | Per-panel legend box just right of a stacked subplot band |
| `panel_legend_id` | Returns the legend id of a subplot row (1-based): "legend", "legend2", … |
| `panel_x_domain` | Horizontal domain for stacked multi-panel x-axes |
| `plot_bode` | Plot Bode magnitude and phase as subplots |
| `plot_line` | Simple line plot of time vs value |
| `plot_simulation` | Plot simulation runs, overlaid, with subplots for states, outputs, inputs, and recorded signals (+2 more overloads) |
| `plot_step` | Plot step response data |
| `plot_xy` | Multi-series planar scatter (true 2-D path / locus) (+1 more overload) |
| `plots_root_for` | Walk up from dir until a directory named "plots" is found |
| `predict` | Smooths a log: runs a Kalman filter over its inputs and readings, then the Rauch–Tung–Striebel recursion back over them |
| `pzplot` | Plot a pole-zero map on the complex plane (poles as ×, zeros as ○) |
| `quantize` | Returns the ADC reading of x: x rounded to the nearest multiple of lsb, then clamped to [lo, hi] |
| `rlocusplot` | Plot a root locus (closed-loop poles vs gain) on the complex plane |
| `samples` | Returns seeded samples of a table of tolerances, each parameter uniform between its ends and independent of the others |
| `sigmaplot` | Plot singular-value frequency response (log frequency, dB) |
| `simulate` | Simulates a nonlinear plant under a continuous law that acts at every solver step |
| `simulate_cached_zoh` | Simulates a continuous LTI plant for a number of steps of h, its input held, with the cached ZOH maps (+1 more overload) |
| `simulate_cached_zoh_multirate` | Simulates a continuous LTI plant under a list of commands, each held over a control period, recording every fine step |
| `simulate_discrete` | Simulates a discrete LTI plant under a law that acts once per step |
| `simulate_discrete_nonlinear` | Simulates a nonlinear plant that is discrete as written, x[k+1] = f(k, x[k], u[k]), under a law |
| `simulate_lti` | Simulates a continuous LTI plant under a law that acts at every solver step |
| `simulate_lti_siso` | Simulates a continuous SISO LTI plant under a SISO law that ticks every Ts, with a constant reference |
| `simulate_multirate` | Simulates a continuous plant under one control step per base tick, which runs the laws that fire on it |
| `simulate_piecewise_lti` | Simulates a piecewise-LTI plant, advanced exactly from one event to the next, the input held between them |
| `simulate_sampled` | Simulates a continuous plant under a law that ticks every Ts, its command held between ticks |
| `simulate_state_feedback` | Simulates a nonlinear plant under a continuous law that reads the whole state |
| `simulate_two_rate` | Simulates a cascade of two laws at two rates on a continuous plant: an outer law that gives the inner one its reference |
| `simulate_two_rate_lti` | Simulates a cascade of two laws at two rates on a continuous LTI plant |
| `stepplot` | Plot a step response, one trace per input/output pair |
| `sweep` | Runs run on every case and keeps what it returns, named |
| `to_double_vector` | Convert std::vector<T> to std::vector |
| `to_std_vector` | Convert a ColVec<N,T> to std::vector for plotlypp |
| `write_csv` | Writes a run as a CSV: a header row with the signals' names, then a row per recorded sample |
| `write_html` | Write a plotlypp figure to HTML with damp's shell (prefer over writeHtml) |
| `write_npy` | Writes a run as one float64 array of a row per sample and a column per signal, write_csv's columns without their names |
| `write_npy_f64` | Writes a float64 array, in C order, as a .npy file |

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
| `canon` | Returns a model's real modal canonical form and its transform (MATLAB®'s canon(sys) and canon(sys, 'modal')) (+1 more overload) |
| `ctrb` | MATLAB® short alias for controllability_matrix (+1 more overload) |
| `ctrbf` | Returns a model's controllability staircase form, its orthogonal transform, and its rank (MATLAB®'s ctrbf(A, B, C)) |
| `d2c` | Returns the continuous model a discrete one samples (MATLAB®'s d2c) |
| `d2d` | Resamples a ZOH-discrete model to a new sample time (MATLAB®'s d2d) |
| `diskmargin` | Disk margin of a SISO loop (+1 more overload) |
| `dlqr` | Discrete-time Linear-Quadratic Regulator design (MATLAB®'s dlqr) |
| `dlyap` | MATLAB® alias for the discrete Lyapunov solve AXAᵀ−X+Q=0 |
| `dlyapchol` | MATLAB® alias for the Cholesky factor of the discrete Lyapunov solution (X = RᵀR) |
| `eig` | MATLAB® short alias for the eigenvalues of a square matrix |
| `estim` | Form the state estimator from a plant and an estimator gain |
| `expm` | MATLAB® short alias for the matrix exponential (mat::expm) |
| `eye` | Create an identity matrix of size n x n |
| `fir1` | Designs a window-method FIR of order n, n + 1 taps (MATLAB®'s fir1(n, Wn)): its cutoff (+1 more overload) |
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
| `lqrd` | Designs a sampled-data LQR from a continuous plant: ZOH dynamics and a Van Loan cost (MATLAB®'s lqrd) (+1 more overload) |
| `lqry` | Output-weighted continuous LQR (state cost Q = Cᵀ Q_y C) (+1 more overload) |
| `lsiminfo` | Measures the transient characteristics of a signal (MATLAB®'s lsiminfo): analysis::response_info |
| `lyap` | MATLAB® alias for the continuous Lyapunov solve AX+XAᵀ+Q=0 |
| `lyapchol` | MATLAB® alias for the Cholesky factor of the continuous Lyapunov solution (X = RᵀR) |
| `make1DOF` | Force 1-DOF setpoint weights on a PID design result (b=c=1) |
| `make2DOF` | Apply 2-DOF setpoint weights on a PID design result |
| `margin` | Gain and phase margins of a SISO loop over a frequency grid |
| `minreal` | MATLAB® short alias for design::minreal, with its default tolerance √ε (+1 more overload) |
| `modred` | MATLAB® short alias for design::eliminate_states (0-based indices) |
| `norm` | MATLAB® alias for the H2 system norm norm(sys,2) |
| `null` | Computes an orthonormal null-space basis (MATLAB®'s null): an optional, empty when the SVD fails |
| `obsv` | MATLAB® short alias for observability_matrix (+1 more overload) |
| `obsvf` | Returns a model's observability staircase form, its orthogonal transform, and its rank (MATLAB®'s obsvf(A, B, C)) |
| `ones` | N×N matrix of ones |
| `pade` | Padé approximation of order N (1 or 2) of the pure delay e^{−sT} |
| `pid` | MATLAB®-style parallel-form continuous PID constructor |
| `pidstd` | Standard-form continuous PID constructor (1-DOF) |
| `pidstd2` | Standard-form continuous 2-DOF PID constructor |
| `pidtune` | Tunes a PID on the plant sys at the crossover ωc (MATLAB®'s pidtune): a 60° PID, the continuous gains |
| `pinv` | Computes the Moore–Penrose pseudoinverse (MATLAB®'s pinv): an optional, empty when the SVD fails |
| `place` | Robust multi-input pole placement (MATLAB®'s place) |
| `pole` | MATLAB® short alias for the open-loop poles of a system |
| `prescale` | Balances A, B, and C by a diagonal scaling of the state (MATLAB®'s prescale) |
| `quadprog` | MATLAB® alias for the dense inequality-constrained QP solve (+1 more overload) |
| `reg` | Form the observer-based compensator y → u from a plant, K, and L |
| `sqrtm` | MATLAB® short alias for the principal matrix square root (mat::sqrt) |
| `ss` | MATLAB®-style state-space model constructor |
| `ss2ss` | Returns the model in the state z = T·x (MATLAB®'s ss2ss(sys, T)) |
| `ss2tf` | Converts a SISO state-space model to a transfer function, as `damp::to_transfer_function` does |
| `ss2zpk` | MATLAB® short alias for SISO to_zpk (state space → zero-pole-gain) |
| `ssbal` | Balances [A B; C 0] by a diagonal scaling of the state (MATLAB®'s ssbal) |
| `stepinfo` | Step-response characteristics of a signal, by MATLAB®'s definitions (+1 more overload) |
| `svd` | MATLAB® short alias for the singular value decomposition |
| `tf` | MATLAB®-style transfer function constructor (+1 more overload) |
| `tf2sos` | MATLAB®-style transfer function → second-order sections, from MATLAB®'s z⁻¹ vectors (+1 more overload) |
| `tf2zpk` | MATLAB® short alias for to_zpk (transfer function → zero-pole-gain) |
| `thiran` | Returns a fractional-delay all-pass of order N for a delay tau at Ts (MATLAB®'s thiran) |
| `times` | MATLAB® spelling of the entry-wise product, damp::hadamard |
| `tzero` | Finds the finite invariant zeros of a model with any number of inputs and outputs (MATLAB®'s tzero(sys)) |
| `upsample` | Upsamples a discrete model, sys(z) → sys(zᴸ) at Ts / L (MATLAB®'s upsample) |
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
| `damp/math/series_backend.hpp` | Routes scalar math at run time to the constexpr series in constexpr_math.hpp, for a freestanding build: it pulls no hosted headers (no <cmath>) |
| `damp/math/constexpr_math.hpp` | Compile-time scalar math for the damp:: dispatch layer |
| `damp/math/trig.hpp` | Gives Damp's own `float` and `double` sine, cosine, inverse trig, and square root kernels, which the `DAMP_MATH_BACKEND_DAMP` backend runs in place of libm's |

## Examples

Runnable programs in `examples/` (78 total). Build with `make` (or `tup --quiet examples`); outputs go to `examples/build/`.

| Example | Description |
| --- | --- |
| `adaptive_cart_sil.cpp` | Cart that picks up a payload — host SIL: the sketch's adaptive law against the same law left on the empty cart's design |
| `adaptive_cart_sketch.cpp` | Cart that picks up a payload — flashable sketch |
| `adrc_sil.cpp` | ADRC vs well-tuned PI-D on a rigid inertia (host SIL + plot) |
| `adrc_sketch.cpp` | Position ADRC — flashable sketch (Design Is Deploy) |
| `arm_on_rail_sil.cpp` | Six-axis arm on a rail — host SIL: the sketch's tick on drives that lag, beside the same machine with its rail left to follow the tool, and a 3D animation |
| `arm_on_rail_sketch.cpp` | Six-axis arm on a rail — flashable sketch (Design Is Deploy) |
| `cart_pole_report.cpp` | Cart-pole LQG: the design report of the law the sketch deploys, checked against its committed copy |
| `cart_pole_sil.cpp` | Cart-pole LQG — host SIL: the model the design linearized, under the sketch's law |
| `cart_pole_sketch.cpp` | Cart-pole LQG — flashable sketch (Design Is Deploy) |
| `coordinated_joints_sil.cpp` | Five-bar dispenser — host SIL: each motor's limits, the arrival, and the tool on its line, on every tick of the sketch's machine |
| `coordinated_joints_sketch.cpp` | Five-bar dispenser — flashable sketch (Design Is Deploy) |
| `corexy_sil.cpp` | CoreXY printer on springy belts — host SIL: the same vase with the firmware's laws and on plain steppers, and the 3D animation of both |
| `corexy_sketch.cpp` | CoreXY printer — flashable sketch (Design Is Deploy) |
| `current_loop_sil.cpp` | Current loop at 20 kHz — host SIL: the sketch's explicit MPC on the winding, the online MPC beside it on the same readings |
| `current_loop_sketch.cpp` | Current loop at 20 kHz — explicit MPC, flashable sketch (Design Is Deploy) |
| `encoder_velocity_sil.cpp` | Encoder velocity — host SIL: the sketch's tracker against differencing, a low-pass and Levant's differentiator, on a fine encoder and on hall sensors |
| `encoder_velocity_sketch.cpp` | Encoder velocity — flashable sketch (Design Is Deploy) |
| `eskf_sil.cpp` | MARG attitude ESKF — host SIL: a rotating body with a gyro bias, under the sketch's filter |
| `eskf_sketch.cpp` | MARG attitude ESKF — flashable sketch (Design Is Deploy) |
| `example_math_backend.cpp` | Pluggable math backend: a Clarke/Park round trip through MathBackend, checked |
| `excavator_sil.cpp` | Mini excavator — host SIL: the sketch's tick digs and dumps by its sticks, checked and in 3D, and with --live a gamepad or the keys drive it in a browser |
| `excavator_sketch.cpp` | Mini excavator — flashable sketch (Design Is Deploy) |
| `flight_simulator_sil.cpp` | Flight simulator — host SIL: an aircraft flown by its sticks, the sketch's tick, and the cabin's whole dynamics on its six legs, checked and in 3D |
| `flight_simulator_sketch.cpp` | Flight simulator on a Stewart platform — flashable sketch (Design Is Deploy) |
| `fo_plant_inertia_sil.cpp` | Online J and b — host SIL: an axis under the sketch's identification |
| `fo_plant_inertia_sketch.cpp` | Online J and b — flashable sketch (Design Is Deploy) |
| `foc_sil.cpp` | PMSM FOC current loop — host SIL: the windings at a fixed speed under the sketch's tick, PI against I-P |
| `foc_sketch.cpp` | PMSM FOC current loop — flashable sketch (Design Is Deploy) |
| `gantry_crane_sil.cpp` | Gantry crane with a hanging load — host SIL: one job under four controllers, in still air and in a gust |
| `gantry_crane_sketch.cpp` | Gantry crane under an MPC that takes only the load's target — flashable sketch (Design Is Deploy) |
| `grid_sync_sil.cpp` | Grid-tied converter — host SIL: the filter inductors on a grid that drifts and jumps in phase, under the sketch's tick |
| `grid_sync_sketch.cpp` | Grid-tied converter — flashable sketch (Design Is Deploy) |
| `heater_lqg_sil.cpp` | Heater with dead time — host SIL for the LQG with a disturbance model, the dead time in one sample: the sketch's law on a hotend with the true transport delay, a colder room than assumed, and a fan at 240 s |
| `heater_lqg_sketch.cpp` | Heater with dead time — LQG with a disturbance model, the dead time in one sample, flashable sketch |
| `heater_mpc_sil.cpp` | Heater with dead time — host SIL: the delay-aware MPC vs the same MPC without the delay |
| `heater_mpc_sketch.cpp` | Heater with dead time — MPC with a disturbance model, flashable sketch (Design Is Deploy) |
| `input_shaper_sil.cpp` | Overhead crane with an input shaper — host SIL: the load's sway after a move, with and without the shaper, over the cable's lengths |
| `input_shaper_sketch.cpp` | Overhead crane with an input shaper — flashable sketch (Design Is Deploy) |
| `ins_navigator_sil.cpp` | 15-state INS navigator — host SIL: a vehicle with a biased IMU, under the sketch's navigator |
| `ins_navigator_sketch.cpp` | 15-state INS navigator — flashable sketch (Design Is Deploy) |
| `joint_inertia_sil.cpp` | A joint's inertia and load, online — host SIL: a joint with friction, a load step, and a payload, under the sketch's filter |
| `joint_inertia_sketch.cpp` | A joint's inertia and load, online — flashable sketch (Design Is Deploy) |
| `lpf_sil.cpp` | Low-pass filter — host check of the deployed float filters: −3 dB at fc on both, the first order's step |
| `lpf_sketch.cpp` | Low-pass filter — flashable sketch |
| `lqi_sil.cpp` | Position LQI — host SIL: the sketch's law, its force limit in the design, against the same LQI clamped outside it |
| `lqi_sketch.cpp` | Position LQI with a force limit — flashable sketch |
| `pendulum_sil.cpp` | Pendulum LQR — host SIL: the model the designs linearized, under the sketch's law, upright and held at 0.5 rad |
| `pendulum_sketch.cpp` | Pendulum LQR — flashable sketch (Design Is Deploy): the law redesigned at start-up for the angle it holds |
| `pid_sil.cpp` | Motor speed PI — host SIL: the FOPDT the design tuned, its tolerance corners and each hardware variant, under the flashed laws |
| `pid_sketch.cpp` | Motor speed PI — flashable sketch (Design Is Deploy) |
| `profile_gallery.cpp` | The motion profiles and the cams side by side: position, velocity, acceleration, and jerk, with their limits and their steps checked |
| `proportional_valve_sil.cpp` | Hydraulic cylinder on a proportional valve — host SIL: the sketch's law against the same LQGI without the valve's map |
| `proportional_valve_sketch.cpp` | Hydraulic cylinder on a proportional valve — flashable sketch |
| `reaction_wheel_sil.cpp` | Reaction-wheel gallery — host SIL: every law balances the body through a push and a payload |
| `reaction_wheel_sketch.cpp` | Reaction-wheel cascade PI — flashable sketch (Design Is Deploy) |
| `relay_autotune_sil.cpp` | Relay autotune into a PI — host SIL: a unit retuned and a unit refused, under the sketch's loop |
| `relay_autotune_sketch.cpp` | Relay autotune into a PI — flashable sketch (Design Is Deploy) |
| `resonance_notch_sil.cpp` | A notch from a measured resonance — host SIL: the axis under the sketch's sweep, then the sweep through its notch |
| `resonance_notch_sketch.cpp` | A notch from a measured resonance — flashable sketch (Design Is Deploy) |
| `scheduled_mpc_sil.cpp` | Level of a conical tank by an MPC scheduled on the level — host SIL: the sketch's tick over the tank's range, against the lowest and the highest grid point's design alone |
| `scheduled_mpc_sketch.cpp` | Level of a conical tank by an MPC scheduled on the level — flashable sketch (Design Is Deploy) |
| `scheduled_speed_report.cpp` | Spindle speed loop: the design report of the table of PIs the sketch deploys, with the loop at each of its speeds and between them |
| `scheduled_speed_sil.cpp` | Spindle speed PI scheduled on the measured speed — host SIL: the sketch's tick across the speed range, against one fixed design at base speed and one at top speed |
| `scheduled_speed_sketch.cpp` | Spindle speed PI scheduled on the measured speed — flashable sketch (Design Is Deploy) |
| `servo_cascade_sil.cpp` | Motor position cascade — host SIL: the sketch's law on the continuous motor, against the closed-loop model the outer law was designed on |
| `servo_cascade_sketch.cpp` | Motor position cascade — flashable sketch |
| `signal_chain_sil.cpp` | Pressure loop from ADC counts to a valve command — host SIL: the valve's dead zone, the ADC, and the pressure around the sketch's tick |
| `signal_chain_sketch.cpp` | Pressure loop from ADC counts to a valve command — flashable sketch |
| `six_axis_arm_sil.cpp` | Six-axis welding arm — host SIL: the sketch's tick on the arm's whole dynamics, with a payload the model does not know, and its 3D animation |
| `six_axis_arm_sketch.cpp` | Six-axis welding arm — flashable sketch (Design Is Deploy) |
| `swing_up_sil.cpp` | A cart swings its pendulum up and balances it — host SIL: the sketch's tick on a heavier pendulum with friction |
| `swing_up_sketch.cpp` | A cart swings its pendulum up and balances it — flashable sketch |
| `trajectory_feedforward_sil.cpp` | Linear axis following a planned move — host SIL: the sketch's laws with and without the feedforward, on the model and on a heavier axis |
| `trajectory_feedforward_sketch.cpp` | Linear axis following a planned move — flashable sketch |
| `vehicle_teleop_sil.cpp` | Vehicle teleop — host SIL: the sketch's rover released, reversed and spun, and a mecanum base strafing |
| `vehicle_teleop_sketch.cpp` | Vehicle teleop — flashable sketch (Design Is Deploy) |
| `workflow_end_to_end_sil.cpp` | Linearize → LQGI → deploy — host SIL: the loop's margins, then the model under the sketch's law |
| `workflow_end_to_end_sketch.cpp` | Linearize → LQGI → deploy — flashable sketch (Design Is Deploy) |
