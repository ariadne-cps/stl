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


## Monitoring architecture consolidation

This revision supersedes the paradigm-dependent public smooth semantics described in the original P04 entry. STLStandardSemantics selects standard min/max robustness (the default); STLSmoothSemantics selects the conventional log-sum-exp objective with exact positive beta. Both are mathematical choices independent of signal paradigm. The same robustness and robustness_trace functions accept either semantics. Approximate evaluation estimates the selected quantity; validated evaluation encloses that same quantity. The previous smoothing-bias result is now explicitly provided by smooth_robustness_enclosure and smooth_robustness_enclosure_trace on validated signals. These bound both standard and conventional smooth robustness on the same finite domain; they are not merely numerical enclosures of the smooth objective.

The public semantics descriptors are non-templated value types. Internal StandardPolicy<P> and SmoothPolicy<P> instantiate their respective aggregation algebra with the numeric types of the paradigm. TimeDomain<P,Continuous> provides time traversal, horizon checking and observation access. MonitorEngine<P,Continuous,Policy> shares the formula recursion, memoization, predicate compilation, and temporal operators. DiscreteTimeSignalInterface uses the sampled domain through inheritance. StandardPolicy keeps qualitative classification independent of the sign of a smooth objective. Full continuous-time standard validated monitoring requests closed cells and common endpoint witnesses, including the conservative Until-prefix range; the finite smooth objective requests only the relative-delay point grid. This is intentionally not an integral-defined continuous smooth semantics. A validated smooth query over a start interval uses shifted range observations for those grid points. The existing standard continuous verification semantics and inclusive Until convention are unchanged. Standard and smooth trace monitoring both use the same complete-horizon traversal. Existing regression expectations for smoothing bias are preserved under the separate enclosure operation; new tests distinguish numerical enclosures of conventional smooth robustness from smoothing-bias enclosures.

The old smooth_monitor.hpp, smooth_monitor.cpp and continuous_monitor.cpp are removed; the shared implementation lives in monitor.cpp, with mathematical selectors declared in semantics.hpp. No compatibility alias is kept for the earlier experimental smooth API. No new dependencies are introduced. Differentiation will be integrated into this shared traversal rather than maintained as a separate evaluator.


## P05 — Differentiation of smooth robustness

The function robustness_gradient accepts STLSmoothSemantics and differentiates the conventional finite smooth objective with respect to state coordinates at its observed times. Approximate queries return FloatDPApproximation vectors and validated queries return FloatDPBounds vectors enclosing derivatives of the same mathematical objective, not derivatives of the smoothing enclosure or of nonsmooth standard robustness. Results are sorted pairs of exact rational relative delay and coordinate vector. Coordinates follow RealSpace. Omitted times have zero sensitivity. Discrete and irregular signals use sample times; continuous signals use precisely the existing finite relative-delay traversal. These are derivatives with respect to finitely many independent state values, not functional derivatives of a continuous signal, and not derivatives with respect to time or beta.

SmoothPolicy optionally records a reverse-mode tape during MonitorEngine traversal, sharing the stable smooth value aggregation, memoization, and temporal operators. Local derivatives of binary log-sum-exp with respect to the arguments a and b are sigmoid(beta*(a-b)) and sigmoid(beta*(b-a)), respectively; negation has weight -1. Reverse propagation sums adjoint contributions from repeated uses of cached nodes and from shared Until prefixes. The coordinate derivatives of compiled effective atomic margin functions are evaluated via the existing Function derivative and TimeDomain observation interfaces. Contributions at equal relative delays are accumulated in the coordinate vector. Ordinary monitoring does not record tape edges. No new dependency on a controller or dynamical system is required; the caller applies the chain rule through its rollout or parameters.

Finite differentiable atomic margins and a finite conventional objective are required. Structural infinite constants can be neutral or absorbing; nonfinite atomic margins or nonfinite final objectives are rejected. The user must ensure differentiability of atomic functions. Validated adjoints and atom derivatives are enclosed with interval arithmetic; repeated occurrences and uncertainty can lead to overestimation. Start-interval queries enclose derivatives uniformly over shifted observation intervals. The existing recursive evaluation budget covers traversal, while the tape and coordinate computations incur additional work proportional to the recorded operations and encountered coordinates.

Regression tests include analytic atomic and temporal gradients, functional atoms, negation, shared nodes, nonzero start times, sparse sample times, finite-difference checks of nested Until and Release, comparison of approximate and validated derivatives on exact states, uncertainty, continuous grids and interval starts, and invalid queries. Python exposes the same overloads and pair representation.


## P06 — Consolidation

Formula handles share immutable DAG nodes. The monitor already memoizes node/time queries, but structural operations must also avoid expanding repeated subformulas into a tree. The conservative horizon is computed once from child horizons when each immutable node is constructed. Variable collection visits each distinct node once. Structural identity visits each pair of compared nodes once, including separately allocated but equivalent DAGs. Negation normal form memoizes transformations by source node and polarity and preserves sharing in the transformed result. No idempotence simplification is performed: duplicate operands still count in smooth semantics. Textual printing remains an expanded formula representation and can be large. A regression with forty binary sharing levels exercises the structural queries, transformed sharing, and monitoring without exponential expansion.

Numerical consolidation: log-sum-exp and its local sigmoid weights compute the scaled difference beta*(a-b) by subtracting first for operands of the same sign, but scaling first for opposite signs. This avoids overflow of the unscaled difference when beta is small. Validated local weights use monotonicity in both margins and evaluate at opposite endpoints with outward-rounded arithmetic. When two maximum operands refer to the same active tape node, their exact combined derivative is one; the tape preserves this identity instead of summing two interval-valued sigmoid weights. The value computation still counts both operands, so smooth robustness is not simplified idempotently. Regressions exercise exact margins +/-2^1023 and beta=2^-1022 (scaled difference four), both temporal min and max, and twenty shared uncertain maximum levels with exact unit derivative. This does not imply arbitrary-precision evaluation: other overflow, underflow, dependency overestimation and nonrepresentable objectives remain limitations of FloatDP.

Interface consolidation: validated finite sampled signals and integer-step signals expose range(RationalInterval) and evaluate_range(function,RationalInterval) over the observations in a closed window within the finite domain. A window containing no observation is rejected rather than represented as a nonempty compact set. A one-observation state range retains its original abstract compact-set representation; the generic multiple-observation fallback returns a bounding-box hull. Scalar ranges aggregate the virtual per-sample observation enclosures directly, which can retain information lost by evaluating a nonlinear function on the state hull. These queries neither interpolate nor certify intermediate states. Approximate continuous signals expose a virtual scalar observation operation at a point, reused by the monitor and its gradient; approximate finite point queries validate dimension and finiteness consistently. Python time conversions preserve arbitrary-size native integers via the exact Integer type rather than narrowing to int64, accept Ariadne Integer for rational times, reject native booleans as times, and expose named arguments for default sampled monitoring. C++ and Python regressions exercise closed windows, singleton and empty windows, integer-step ranges and large exact times.


## Qualitative short-circuit monitoring

The satisfaction-only policy shares formula recursion, temporal traversal, predicate classification and memoization with quantitative monitoring. Boolean and temporal aggregates stop only at their absorbing truth value; validated indeterminate evidence never triggers that stop. Inclusive Until stops at a certified witness or when the prefix is definitely false and all earlier witness candidates have been accounted for, including continuous cells. Release applies the dual rule. Standard and smooth robustness still evaluate the full aggregation; horizon validation remains mandatory before evaluation. Skipped observations are not evaluated (including any errors they would have raised). This is a signal-level optimization, not an Orbit quantifier or coverage certificate.

## Partial observation horizons

Validated direct standard monitoring no longer requires a complete conservative formula horizon. Missing atomic observations contribute indeterminate truth and the entire extended-real robustness interval. Kleene and interval min/max propagation retain decisive prefix evidence (including inclusive Until and dual Release). Continuous traversal includes the exact observation boundaries, even inside a nominal grid cell; cells extending into unobserved time are not passed to the range oracle. Discrete clocks retain the integer lattice, including empty fractional windows. For irregular sampled signals, future timestamps and their count are unknown, so a missing suffix contributes unknown evidence rather than a fictitious sample or vacuity. A query outside an irregular sampled domain has unknown evidence; an off-sample query within that domain is still invalid. Approximate Boolean/numeric results and smooth gradients require their complete domains. Validated direct smooth robustness and smoothing-bias enclosures conservatively return the entire interval on an incomplete horizon rather than asserting a finite-grid objective with missing data. Trace overloads retain their existing complete-window indexing contract. Invalid times, invalid signal domains and evaluation-budget failures remain errors.

## Python smoke-test scope

The Python test suite intentionally consists of one end-to-end binding smoke test: construct a formula and sampled signals in both paradigms, then invoke satisfaction and standard robustness. Detailed semantic, numerical, temporal-domain, error-handling and gradient regressions belong to the C++ test suite. Python tutorials remain independent of this reduced test scope. Do not duplicate the C++ semantic regression matrix in Python.

## Quantified signal families

Use Signal consistently in the STL abstraction, reserving trajectory and
orbit terminology for physical interpretation and external adapters.
The existing SampledSignalInterface, DiscreteTimeSignalInterface and
ContinuousTimeSignalInterface are observation oracles; a validated
oracle may already enclose many signals. SignalFamilyInterface<Signal>
adds the distinct responsibility of presenting alternative oracles and
evidence for one target physical family. Its validated aliases are
SampledSignalFamilyInterface, DiscreteTimeSignalFamilyInterface and
ContinuousTimeSignalFamilyInterface. No existing signal interface is
renamed. Evolution-specific types or dependencies do not enter STL.

A provider may enumerate an outer cover lazily. Only a completed
cover, all of whose pieces definitely refute the formula, proves
existential falsity. A complete empty cover proves an empty family.
Outer pieces may include spurious alternatives and do not certify
physical existence. The SignalWitnessCandidateInterface permits
certifying nonempty candidate subfamilies and refining unresolved
candidates; the certified oracle must enclose the entire candidate,
not just a convenient representative. Refinement need not cover its
parent, since failed witness search proves no absence. Existential
truth requires a certified nonempty candidate and definite formula
satisfaction on its oracle. Universal satisfaction is exactly the
three-valued negation of existential negation.

The STL monitor owns the breadth-first refinement strategy and shared
work limits. It uses its existing qualitative monitor for each oracle,
including partial observation semantics when the provider's target
signals are defined on the intended domain. A budget exhausted before
proof yields indeterminacy. The default limits are 256 covering
oracles, 256 attempted witness candidates and refinement depth eight.
Numerical construction of oracles and candidates, including proof of
nonempty physical initial sources and actual compatibility across
hybrid transitions, belongs to adapters and numerical producers.
No formula recursion or logical aggregation belongs to those adapters.

C++ regressions cover empty versus unresolved families, distinct
alternatives, coverage without nonemptiness, incomplete refuting
covers, witness refinement, work limits, and sampled, integer-step
and continuous oracle types. Python family bindings and native
Evolution/Reasoning adapters are subsequent integration work.

The same generic search is exposed as find_signal_witness for each
signal domain. It returns the original certified candidate handle,
preserving provider identity for diagnostic and numerical provenance
queries. A null handle never proves nonexistence. The existential
quantifier reuses this search rather than implementing a second
refinement strategy. Tests verify the returned identity and the mixed
continuous family with both satisfying and violating witnesses.

The conventional branching-time path-quantifier names A (all) and E
(exists) are inline aliases of the family monitor functions, analogous
to the existing G, F and U temporal formula constructors. They do
not construct nested path-quantified formulas: they quantify over the
supplied family at the requested time. Both names accept the same
options and preserve the same validated three-valued semantics.

The shared candidate budget counts certification attempts across initial and
refined alternatives. Initial candidates are considered before their children;
exhaustion cannot be interpreted as a refutation. A complete refuting cover
may consume exactly the cover budget, whereas a further unvisited piece
prevents a coverage proof. C++ regressions exercise both budget boundaries.

## Python quantified family interface

The three validated signal domains expose their native family and witness
interface types plus concrete Python callback providers, named
SampledSignalFamily, DiscreteTimeSignalFamily, ContinuousTimeSignalFamily
and their corresponding SignalWitnessCandidate classes. A family takes
optional cover and witnesses factories. The cover factory returns
(iterable, complete), where complete is a bool or a zero-argument bool
callback evaluated only after traversal finishes. Witnesses returns an
iterable of candidate objects. None means unavailable evidence, never
certified emptiness. Iteration stops at the native visitor's cancellation.
A candidate takes certify (return a validated signal or None) and optional
refine (return an iterable of candidates). The provider must supply the
same mathematical guarantees as in C++; these callbacks are not an
independent numerical certification algorithm.

Python exports A/E, all/exists, find_signal_witness and the three work
limits for every native domain, including the continuous grid options.
All functions invoke the existing C++ monitor. Signal and candidate
bindings use shared holders so callbacks may produce temporary objects
and search may return the same candidate handle without losing ownership.
Treat certified oracles as read-only. Downstream bindings deriving from
STL signal interfaces must use matching shared holders. Direct cover
visiting is exposed on Python-owned providers only, since a generic native
provider may offer a borrowed stack-local oracle; retaining that object
in Python would be unsafe. Native families still support all monitoring
functions and owning witness visitation. Callbacks run synchronously
under the Python GIL. No Evolution dependencies enter STL.

The Python smoke test now also checks the quantified bindings in each
signal domain, including lazy factories, candidate identity, refinement,
empty versus absent evidence and options. The Python tutorial illustrates
an outer cover with both satisfying and violating certified witnesses.
The detailed numerical and search regressions remain in C++.

## Unrestricted work budgets by default

The earlier default caps (256 covering oracles, 256 candidate attempts,
refinement depth eight and 100000 continuous evaluation requests) are
superseded. All four work limits now default to the maximum representable
SizeType in C++ and Python. No arbitrary budget truncates a finite search
unless explicitly requested. The continuous grid step remains 1/10 by
default: it is a numerical resolution, not a work budget. Explicit limits
retain their previous meanings, including zero cover or witness limits,
zero refinement depth and a strictly positive continuous evaluation
budget. The search and evaluation algorithms are unchanged. Providers with
unbounded enumeration or refinement may not terminate under the new
defaults; callers requiring resource bounds must specify finite budgets.
Regressions exercise a cover and witness search beyond 256 entries and
refinement beyond depth eight, and confirm explicit smaller budgets still
stop the search. Python constructor defaults are sourced directly from C++.


## Trace-owned DP/MP precision (2026-12-27)

Precision is orthogonal to the signal paradigm, time domain and monitoring
semantics. A numerical producer chooses DP or MP (including the actual
bit count), and its trace carries that metadata. An independent STL
producer may choose a precision at construction; an orbit adapter must
inherit the precision of the orbit that supplies its trace. STL has no
Orbit, Evolution or Integration dependency, and monitoring functions
never receive a separate precision selection. Family, cover, candidate,
certification and refinement edges must preserve the same descriptor;
DP53 and MP53 are different arithmetic selections. Exact rational times,
formula syntax and beta remain precision-independent. Function domains
remain DP; exact domain endpoints may be embedded outward into the native
arithmetic. No DP numerical result is promoted into purported MP evidence.

The public paradigm-typed interfaces use discriminated DP/MP evidence
(STLObservation, STLSampleValue and precision-bearing homogeneous result
carriers), retaining the actual values and their bit counts. MonitorEngine
and its policies dispatch once on the input precision and share a single
parametric numerical implementation per operation. Native observation
oracles can preserve correlations without exposing or materializing a
state box; the native MP state vector path represents a point or an
interval box, not arbitrary geometry. Continuous interval callbacks must
enclose every time in the interval, not merely endpoints. Legacy DP
geometry and observation providers remain usable.

The canonical precision-bearing C++ operations are standard_robustness,
smooth_robustness, smooth_robustness_bounds and their trace counterparts,
plus smooth_robustness_gradient. Qualitative and quantified names are
unchanged. std::visit accesses native scalar evidence generically;
stl_observation_precision queries its arithmetic. std::get is checked
native extraction, not conversion. Trace and gradient result carriers
retain the descriptor even when empty. The old DP-returning names are
compatibility wrappers only, until the coordinated migration of existing
Reasoning callers. The Python names remain unchanged and return concrete
native scalar types or sequence-like precision-bearing results. No second
monitoring algorithm or extra Python numerical representation is introduced.

Smoothing beta is checked for positive finite exact value at construction
and for representability in the producer's precision at monitoring time.
Validated smooth bounds and gradient enclosures continue to concern the
same finite-grid objective as their approximate counterparts, not the
full continuous standard objective. Family quantification retains its
UPPER-cover / constructive-LOWER-witness semantics and search budgets;
precision consistency is checked only on visited evidence.

The C++ and Python tutorials use independent exact rational DP/MP128
producers to demonstrate the sub-DP margin 2^-80, native results, continuous
state callbacks and certified witness families. Detailed qualification is
in C++ tests; Python exercises binding contracts with representative
smoke tests. Performance measurement is a separate local campaign.


## Local DP/MP performance campaign

The benchmark_stl_precision target compares DP53, MP53, MP128 and MP256
using identical sampled numerical observation providers for approximate
and validated paradigms. Input vectors are generated from exact dyadics,
not converted from one arithmetic to another. The timed path includes
public type-erased dispatch, monitor algorithms and native result
consumption, but not input generation or DP geometry conversion. Fixed
workloads cover observations, qualitative/standard/smooth monitoring,
robustness traces, gradients, smoothing bounds and validated families.
One warm-up and five batches per case produce CSV median/minimum timings,
observation counts and result signatures; the latter two expose unequal
workloads. Only local Release runs are used for performance comparison.
The executable may compile with the tests target but is not registered
as a CTest test and is not executed in CI. DP53/MP53 is the primary
comparison; higher bit counts are secondary. No measurement is asserted
until the maintainer supplies results. This sampled study does not
establish timings for all continuous or orbit-derived providers.
