"""Monitor a sampled reach-avoid trace and a continuous-time safety property."""
from pyariadne_stl import *

x, y = RealVariable("x"), RealVariable("y")
safe = predicate(sqr(x - 2) + sqr(y) > dec_(0.4225))
goal = predicate(sqr(x - 4) + sqr(y) <= dec_(0.0625))
specification = U(safe, goal, (0, 6))

signal = STLSampledSignal(RealSpace([x, y]))
for t, values in enumerate([(0, 0), (0.8, 0.5), (1.5, 0.9), (2.3, 0.9),
                            (3.1, 0.5), (4, 0), (4.8, 0)]):
    signal.append(t, FloatDPApproximationVector(list(values), dp))

print(specification)
print("Sampled satisfaction:", satisfies(specification, signal, 0))
print("Sampled robustness:", robustness(specification, signal, 0))
smooth_semantics = STLSmoothSemantics(10)
print("Sampled smooth robustness:", robustness(specification, signal, 0, smooth_semantics))

for delay, gradient in robustness_gradient(specification, signal, 0, smooth_semantics):
    print("Sensitivity at delay", delay, ":", gradient)

# A separate constant family x(t) in [1,2], enclosed at all times.
def state_box():
    return FloatDPExactBox([FloatDPExactInterval(FloatDP(1, dp), FloatDP(2, dp))])

continuous = ValidatedContinuousTimeSignal(RealSpace([x]), (0, 2),
    lambda t: state_box(), lambda interval: state_box())
property_formula = G(predicate(RealExpression(x) >= Real(0)), (0, 2))
options = STLContinuousMonitorOptions(Rational(1, 4))
verified = satisfies(property_formula, continuous, 0, options)
print("Continuous satisfaction:", verified)
print("Continuous robustness:", robustness(property_formula, continuous, 0, options))
print("Smooth grid robustness:", robustness(property_formula, continuous, 0, smooth_semantics, options))
print("Smoothing enclosure on grid:", smooth_robustness_enclosure(property_formula, continuous, 0, smooth_semantics, options))
for delay, gradient in robustness_gradient(property_formula, continuous, 0, smooth_semantics, options):
    print("Validated grid sensitivity at delay", delay, ":", gradient)

# Quantify over two physically possible constant signals, x(t)=1 and x(t)=-1.
def constant_signal(value):
    def box():
        endpoint = FloatDP(value, dp)
        return FloatDPExactBox([FloatDPExactInterval(endpoint, endpoint)])
    return ValidatedContinuousTimeSignal(RealSpace([x]), (0, 2),
                                         lambda t: box(), lambda interval: box())

positive, negative = constant_signal(1), constant_signal(-1)
positive_witness = ContinuousTimeSignalWitnessCandidate(lambda: positive)
negative_witness = ContinuousTimeSignalWitnessCandidate(lambda: negative)
family = ContinuousTimeSignalFamily(
    cover=lambda: ([positive, negative], True),
    witnesses=lambda: [positive_witness, negative_witness],
)
print("All constant signals satisfy:", A(property_formula, family, 0, continuous=options))
print("Some constant signal satisfies:", E(property_formula, family, 0, continuous=options))
assert find_signal_witness(property_formula, family, 0, continuous=options) is positive_witness
