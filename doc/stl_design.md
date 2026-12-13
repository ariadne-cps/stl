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

- P02: smooth robustness, with upper/lower conservative semantics.
- P03: derivatives of smooth sampled robustness.
- Continuous and piecewise-functional signal representations; validated continuous-time monitoring and adapters in Reasoning.
- Online monitoring, past operators, parameterized intervals, parsing/persistence, and optimized algorithms when justified.

### Verification status

Initial implementation and CI configuration are submitted together. Compilation, integration testing and formatting checks require the configured CI or a developer checkout. No claim is made that CI or tests have passed until results are observed. The maintainer runs apply-format; no automatic formatting application is performed by the agent.

## P02 — Paradigm and time-domain signal interfaces

Signal values are selected by ApproximateTag (FloatDPApproximationPoint) or ValidatedTag (ValidatedEuclideanCompactSet). The finite SampledSignalInterface supports exact irregular timestamps; DiscreteTimeSignalInterface specializes it to consecutive integer steps. ContinuousTimeSignalInterface exposes a finite rational domain and point queries; its validated specialization also exposes a compact-set enclosure over any closed time subinterval. Functional adapters accept callbacks. The finite monitor consumes the abstract sampled interface and calls its virtual scalar observation operation. The default validated observation bounds the function on the set's bounding box; overriding it permits representation-aware evaluation. No new direct dependency is introduced: Geometry is available through Symbolic and Function. Box construction is only a convenience adapter. Continuous temporal operators and hybrid jump conventions are not implemented in this phase. All validated queries must enclose the same nonempty family of trajectories; intersection with a goal does not certify reachability for every trajectory. Python exposes callback-backed discrete and continuous signals and the compact-set handle. Compilation and test results are pending.

### Exact physical-time endpoints

Construct a RationalInterval using explicit Rational endpoints, e.g. `RationalInterval(Rational(0), Rational(2))`. The current Interval value/precision constructor can otherwise accept two integers through Rational's numerator/denominator constructor and produce a singleton rather than the intended interval. Python endpoint pairs are already converted to Rational before interval construction. This overload issue belongs to the upstream Interval API; no dependency update is required for the STL workaround.
