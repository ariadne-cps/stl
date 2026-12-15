from pyariadne_stl import *


def test_stl_smoke():
    x = RealVariable("x")
    space = RealSpace([x])
    formula = G(predicate(RealExpression(x) >= Real(0)), (0, 1))

    approximate = STLSampledSignal(space)
    validated = ValidatedSTLSampledSignal(space)
    for t in (0, 1):
        approximate.append(t, FloatDPApproximationVector([1], dp))
        validated.append(t, FloatDPBoundsVector([1], dp))

    assert satisfies(formula, approximate, 0)
    assert definitely(satisfies(formula, validated, 0))
    assert robustness(formula, approximate, 0).raw().get_d() > 0
    assert robustness(formula, validated, 0).lower().raw().get_d() > 0
