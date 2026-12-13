# Ariadne STL design journal

## P01 — STL core and sampled signal monitoring (2026-12-13)

### Scope and dependency boundary

STL owns temporal formula algebra and monitoring. Symbolic supplies named variables, expressions, and compilation to effective scalar multivariate functions. The module has no dependency on ANN, Neural Function, System, Evolution or Reasoning; Reasoning will consume it. Public API lives in namespace Ariadne. Python exposes the same names at the module level, with &, | and ~ for formula connectives.

### Syntax and atomic semantics

Bounded future STL with truth constants, real inequalities, negation, conjunction, disjunction, implication (derived), always (G), eventually (F), until (U) and release (R). Formula nodes are immutable and shared. Time endpoints are exact finite rationals with 0 <= a <= b. A symbolic atom preserves its scalar expression and comparison with zero, and compiles against the signal's ordered RealSpace. A functional atom uses positional coordinates and must have the same dimension. Named variables are reported only for symbolic atoms. Structural identity compares expression trees or function handle identity, not mathematical equivalence. Negation normal form complements atomic relations, uses Boolean De Morgan laws and the G/F and U/R dualities.

For scalar f compared with zero, robustness is f for > or >=, and -f for < or <=. Strict and non-strict inequalities have distinct Boolean semantics at zero; qualitative results are not inferred by checking robustness >= 0. Approximate evaluation is not a certificate. In the validated case, definite truth/falsehood requires the entire evaluated interval to satisfy/violate the relation; otherwise the result is indeterminate.

### Sampled semantics

A signal consists of an ordered RealSpace and a finite sequence of exact, strictly increasing timestamps and finite vectors. Approximate values use FloatDPApproximation; validated values use FloatDPBounds. No interpolation or continuous-time guarantee is implied. Evaluation is defined at sampled timestamps only, not at arbitrary times.

The required horizon H is zero at atoms/constants, the maximum child horizon at Boolean nodes, and b plus the maximum child horizon at temporal nodes with interval [a,b]. This is sufficient and can be conservative. A query is rejected if its timestamp is absent or if the last timestamp is before query time + H. Trace functions return results aligned with the longest prefix of input timestamps meeting this horizon.

For the window W(t,I) = {t_j : t+a <= t_j <= t+b}, Always is conjunction/minimum over W and Eventually is disjunction/maximum. Empty sampled windows use the usual identities (true/+infinity for Always, false/-infinity for Eventually), after checking the required horizon. This is intentionally discrete-sampled semantics; absence of a sample is not interpreted as evidence about continuous time.

Until uses an **inclusive prefix**: for some witness t_j in W, the left operand must hold at every sampled instant between t and t_j inclusive and the right operand must hold at t_j. Its robustness is max over witnesses of min(right robustness, minimum left robustness over that prefix). This explicit convention matches reach-avoid safety including arrival; it is not the exclusive-prefix variant of Until. Release is the exact negation dual of this Until. True/false robustness is +/-infinity. Standard min/max and negation are used for Boolean connectives. An empty witness set makes Until false/-infinity.

### Validated monitoring

Min, max and negation propagate Ariadne interval enclosures. Strong Kleene operations propagate qualitative evidence. For an admissible family of sampled traces, definite true means every represented trace satisfies the formula; definite false means every represented trace violates it. Unknown is not a counterexample. Pointwise interval enclosures may lose temporal/parametric correlations; resulting bounds remain conservative, and Boolean and quantitative monitors can be inconclusive. The implementation rejects NaN predicate values and invalid intervals. It does not claim verification between samples. Full monitoring of continuous functional traces and validated flow tubes is a later phase.

### Reference algorithm

Memoization by shared formula node and sample index avoids repeated evaluation of subformulas. Atomic functions are compiled once per monitor and signal space. Temporal nodes scan the relevant sample windows; Until/Release maintain incremental prefix aggregates. This is a straightforward reference implementation, not a specialized sliding-window algorithm. The suite uses analytically computed outcomes, irregular sampling, strict boundaries, exact horizons, nested temporal operators, dualities, and validated sample enclosures. No benchmarks are included.

### Follow-up phases

- P02: paradigm-aware signal interfaces.
- P03: approximate and validated continuous-time monitoring.
- P04: smooth robustness, with upper/lower conservative semantics.
- P05: derivatives of smooth robustness.
- P06: consolidation and adapters in Reasoning after explicit approval.
- Online monitoring, past operators, parameterized intervals, parsing/persistence, and optimized algorithms when justified.

### Verification status

Initial implementation and CI configuration are submitted together. Compilation, integration testing and formatting checks require the configured CI or a developer checkout. No claim is made that CI or tests have passed until results are observed. The maintainer runs apply-format; no automatic formatting application is performed by the agent.

## P02 — Paradigm and time-domain signal interfaces

Signal values are selected by ApproximateTag (FloatDPApproximationPoint) or ValidatedTag (ValidatedEuclideanCompactSet). The finite SampledSignalInterface supports exact irregular timestamps; DiscreteTimeSignalInterface specializes it to consecutive integer steps. ContinuousTimeSignalInterface exposes a finite rational domain and point queries; its validated specialization also exposes a compact-set enclosure over any closed time subinterval. Functional adapters accept callbacks. The finite monitor consumes the abstract sampled interface and calls its virtual scalar observation operation. The default validated observation bounds the function on the set's bounding box; overriding it permits representation-aware evaluation. No new direct dependency is introduced: Geometry is available through Symbolic and Function. Box construction is only a convenience adapter. Continuous temporal operators and hybrid jump conventions are not implemented in this phase. All validated queries must enclose the same nonempty family of trajectories; intersection with a goal does not certify reachability for every trajectory. Python exposes callback-backed discrete and continuous signals and the compact-set handle. Compilation and test results are pending.

### Exact physical-time endpoints

Construct a RationalInterval using explicit Rational endpoints, e.g. `RationalInterval(Rational(0), Rational(2))`. The current Interval value/precision constructor can otherwise accept two integers through Rational's numerator/denominator constructor and produce a singleton rather than the intended interval. Python endpoint pairs are already converted to Rational before interval construction. This overload issue belongs to the upstream Interval API; no dependency update is required for the STL workaround.

## P03 — Continuous-time monitoring

The overloads of satisfies and robustness for ContinuousTimeSignalInterface use the exact rational relative-delay intervals of the formula. STLContinuousMonitorOptions sets a finite positive maximum cell width (default 1/10) and a positive recursive-evaluation budget (default 100000). Budget exhaustion throws a runtime error, rather than producing an unsound certificate. The entire requested start-time interval plus the conservative formula horizon must lie inside the signal domain. Temporal windows include both endpoints and degenerate windows reduce to evaluation at one relative delay.

Approximate monitoring evaluates the operands at grid points, including the endpoints of every temporal window. This is a grid approximation to continuous infimum/supremum and to the inclusive Until prefix; it may miss intersample extrema or witnesses. There is no implicit interpolation or convergence guarantee for arbitrary callbacks.

Validated monitoring additionally evaluates each closed relative-delay cell using the signal's interval observation oracle. For a start interval J and relative cell [a,b], subformula bounds are computed on J+[a,b]. They enclose robustness uniformly for every start time in that interval and every admissible trajectory. For G and F, min/max over the cell enclosures cover the continuous extrema, and common relative-delay endpoint queries can tighten them. For U, maintain a validated enclosure of the inclusive prefix infimum at successive grid endpoints. For a candidate witness within a cell, its prefix is bounded below by the prefix at the right endpoint and above by the prefix at the left endpoint. Combine that interval with the right operand's enclosure using min, then take max across cells and endpoint candidates. R is the negation dual of U. Qualitative evidence follows the same inclusion arguments: a prefix true at the right endpoint proves it throughout the cell; a prefix false at the left endpoint disproves it throughout the cell. The procedure is conservative without assuming any time continuity, provided the signal oracle encloses all actual states and represents the same nonempty trajectory family for every query. A uniform definite result certifies all trajectories at all queried start times. Unknown does not establish a counterexample. Loss of correlations can prevent verification even under arbitrarily fine time subdivision. Strictness at zero is retained by a separate qualitative evaluation. Formula-node and time-window memoization reuses subformula results.

This reference algorithm uses fixed maximum-width partitioning, not adaptive refinement or optimization; reducing the step can improve temporal resolution but is not a completeness guarantee. Hybrid jumps and trajectory-specific witness correlation require further semantics/adapters. No new dependency is introduced. C++ and Python regression tests cover linear signals, nested operators, until/release, strict boundaries, hidden intersample violations, uniform query intervals, invalid horizons and evaluation limits. Compilation and CI for this phase must be checked separately.


## P04 — Smooth quantitative semantics

The standard robustness and qualitative monitors remain unchanged. The separate smooth_robustness and smooth_robustness_trace functions support ApproximateTag and ValidatedTag with the existing sampled and continuous signal interfaces. STLSmoothMonitorOptions specifies only an exact positive rational inverse temperature beta (default 10). The paradigm selects the semantics: approximate monitoring returns conventional unnormalized smooth robustness, while validated monitoring returns the interval from the outward-rounded lower endpoint of the lower smooth robustness to the outward-rounded upper endpoint of the upper smooth robustness. The three modes are internal implementation details, not public API.

For n finite margins, define LSE(x) = log(sum_i exp(beta*x_i))/beta. The smooth maximum is LSE(x) for UpperRobustness and Conventional, or LSE(x)-log(n)/beta for LowerRobustness. The smooth minimum is the negation of the smooth maximum on negated arguments with the dual mode. Duality swaps lower and upper and preserves Conventional. Negation therefore evaluates its child in the dual mode. Release uses the negated Until of negated operands. Until aggregates each inclusive prefix with an n-ary smooth minimum, then the prefix and goal with a binary smooth minimum, and all admissible witness candidates with an n-ary smooth maximum. The prefix and witness count each time once. Empty aggregates retain the extended-real identities and singletons retain the operand. Truth constants are +/-infinity. Normalization uses total arity, including infinite operands; the conservative smooth semantics is not invariant under Boolean simplifications or duplicate operands. Smoothness is with respect to finite atomic margins, and does not imply differentiability of arbitrary user-provided atomic functions.

By monotonicity of the aggregators and duality under negation, both standard and conventional smooth robustness lie between the lower and upper smooth expressions on the same finite temporal domain. Approximate evaluation does not certify these inequalities numerically. Validated evaluation computes both conservative expressions using outward-rounded Ariadne FloatDPBounds operations and returns their outer endpoints. The result includes state uncertainty, numerical error and smoothing bias; it is not merely an enclosure of numerical evaluation error. For a finite trace, a strictly positive lower endpoint certifies positive standard robustness, and a strictly negative upper endpoint certifies negative standard robustness. At zero, use the separate qualitative monitor. The evaluation budget is shared by the two validated passes. Binary accumulation uses a stable translated softplus formula and normalizes once per aggregate; monotonicity permits validated evaluation at interval endpoints, rather than unstable exponentials of large positive arguments. NaN results are rejected, and beta must be representable by finite strictly positive floating bounds. Infinite values are handled as extended-real limits. As beta increases, the smooth finite semantics approaches the standard finite semantics.

For continuous signals the mathematical smooth objective is explicitly defined on a finite relative-delay grid, with both endpoints and the exact boundary of the Until witness interval included. Validated point queries enclose both standard and conventional smooth grid robustness; validated start-interval queries use the signal's range oracle at each shifted start interval. They do not enclose the full continuous-time extrema or make a grid lower objective a certified lower bound for continuous-time robustness. For continuous-time safety certification use the standard validated monitor of P03. The maximum grid step and recursive evaluation budget use STLContinuousMonitorOptions; horizon validation is unchanged. Differentiation of this finite smooth objective is the subsequent phase.

Regression tests exercise analytic log-sum-exp values, finite lower/upper inequalities, negation/release duality, nested temporal operators, large margins, uncertain inputs, empty and singleton windows, continuous grids, horizon validation and budget exhaustion. No new dependencies are introduced. CI and compilation must be verified independently.

The public interface was consolidated after initial publication of P04: the smoothing mode selector was removed, leaving beta as the sole smoothing parameter. The regression tests now exercise the paradigm-dependent contract directly, including both endpoints of validated smooth results.
