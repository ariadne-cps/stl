"""Monitor a sampled reach-avoid trace (not a continuous-time safety proof)."""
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
assert satisfies(specification, signal, 0)
