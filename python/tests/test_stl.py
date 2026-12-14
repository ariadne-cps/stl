import pytest
from pyariadne_stl import *


def test_stl_formula_and_monitor():
    x = RealVariable("x")
    expr = RealExpression(x)
    nonstrict = predicate(expr >= Real(0))
    strict = predicate(expr > Real(0))
    signal = STLSampledSignal(RealSpace([x]))
    for t, value in enumerate([-1, 0, 2]):
        signal.append(t, FloatDPApproximationVector([value], dp))
    assert identical(G(strict, (0, 2)), always(strict, STLTimeInterval(0, 2)))
    assert identical(F(strict, (0, 2)), eventually(strict, (0, 2)))
    assert identical(U(nonstrict, strict, (0, 2)), until(nonstrict, strict, (0, 2)))
    assert identical(R(nonstrict, strict, (0, 2)), release(nonstrict, strict, (0, 2)))
    assert not satisfies(G(nonstrict, (0, 2)), signal, 0)
    assert satisfies(F(strict, (0, 2)), signal, 0)
    assert satisfies(nonstrict, signal, 1)
    assert not satisfies(strict, signal, 1)
    assert robustness(F(strict, (0, 2)), signal, 0).raw().get_d() == 2
    assert len(robustness_trace(F(strict, (0, 1)), signal)) == 2
    assert not satisfies(U(nonstrict, strict, (0, 2)), signal, 0)
    assert satisfies(R(~nonstrict, ~strict, (0, 2)), signal, 0)
    assert satisfies(negation_normal_form(~F(strict, (0, 0))), signal, 0)
    with pytest.raises(ValueError):
        robustness(F(strict, (0, 3)), signal, 0)
    with pytest.raises(TypeError):
        bool(strict)


def test_validated_stl():
    x = RealVariable("x")
    p = predicate(RealExpression(x) >= Real(0))
    signal = ValidatedSTLSampledSignal(RealSpace([x]))
    signal.append(0, FloatDPBoundsVector([1], dp))
    signal.append(1, FloatDPBoundsVector([2], dp))
    r = robustness(G(p, (0, 1)), signal, 0)
    assert r.lower().raw().get_d() == 1
    assert r.upper().raw().get_d() == 1
    assert definitely(satisfies(G(p, (0, 1)), signal, 0))


def test_discrete_signal_interface():
    x = RealVariable("x")
    signal = ApproximateDiscreteTimeSignal(RealSpace([x]), 2, 3,
        lambda k: FloatDPApproximationPoint([FloatDPApproximation(2, dp)]))
    assert satisfies(G(predicate(RealExpression(x) >= Real(2)), (0, 2)), signal, 2)
    assert signal.step(2) == Integer(4)


def test_continuous_signal_interface():
    x = RealVariable("x")
    signal = ApproximateContinuousTimeSignal(RealSpace([x]), (0, 2),
        lambda t: FloatDPApproximationPoint([FloatDPApproximation(1, dp)]))
    assert signal.evaluate(1).dimension() == 1
    with pytest.raises(ValueError):
        signal.evaluate(3)


def test_constant_formula_kinds():
    assert truth().kind() == STLFormulaKind.TrueConstant
    assert falsity().kind() == STLFormulaKind.FalseConstant
    assert identical(negation_normal_form(~truth()), falsity())
    assert identical(negation_normal_form(~falsity()), truth())


def test_continuous_monitor():
    x = RealVariable("x")
    space = RealSpace([x])
    p = predicate(RealExpression(x) >= Real(0))
    options = STLContinuousMonitorOptions(Rational(1, 2), 1000)
    approximate = ApproximateContinuousTimeSignal(space, (0, 2),
        lambda t: FloatDPApproximationPoint([FloatDPApproximation(1, dp)]))
    assert satisfies(G(p, (0, 2)), approximate, 0, options)
    assert robustness(F(p, (0, 2)), approximate, 0, options).raw().get_d() == 1

    def state_box():
        return FloatDPExactBox([FloatDPExactInterval(FloatDP(1, dp), FloatDP(2, dp))])

    validated = ValidatedContinuousTimeSignal(space, (0, 2),
        lambda t: state_box(), lambda interval: state_box())
    assert definitely(satisfies(G(p, (0, 1)), validated, (0, 1), options))
    r = robustness(U(p, p, (0, 1)), validated, 0, options)
    assert r.lower().raw().get_d() == 1
    assert r.upper().raw().get_d() == 2
    r = robustness(G(p, (0, 3)), validated, 0, options)
    assert r.lower().raw().get_d() == -float("inf")
    assert r.upper().raw().get_d() == 2
    with pytest.raises(ValueError):
        STLContinuousMonitorOptions(0)
    with pytest.raises(RuntimeError):
        robustness(G(p, (0, 2)), approximate, 0, STLContinuousMonitorOptions(1, 1))


def test_smooth_robustness():
    import math
    x = RealVariable("x")
    space = RealSpace([x])
    p = predicate(RealExpression(x) >= Real(0))
    approximate = STLSampledSignal(space)
    validated = ValidatedSTLSampledSignal(space)
    for t in range(3):
        approximate.append(t, FloatDPApproximationVector([0], dp))
        validated.append(t, FloatDPBoundsVector([0], dp))
    options = STLSmoothSemantics(1)
    f = F(p, (0, 2))
    g = G(p, (0, 2))
    assert robustness(f, approximate, 0, options).raw().get_d() == pytest.approx(math.log(3))
    assert robustness(g, approximate, 0, options).raw().get_d() == pytest.approx(-math.log(3))
    result_f = smooth_robustness_enclosure(f, validated, 0, options)
    result_g = smooth_robustness_enclosure(g, validated, 0, options)
    assert -1e-12 < result_f.lower().raw().get_d() <= 0
    assert result_f.upper().raw().get_d() == pytest.approx(math.log(3))
    assert result_g.lower().raw().get_d() == pytest.approx(-math.log(3))
    assert 0 <= result_g.upper().raw().get_d() < 1e-12
    assert len(robustness_trace(F(p, (0, 1)), validated, options)) == 2
    with pytest.raises(ValueError):
        STLSmoothSemantics(0)
    with pytest.raises(ValueError):
        robustness(F(p, (0, 3)), approximate, 0, options)


def test_smooth_continuous_grid():
    import math
    x = RealVariable("x")
    space = RealSpace([x])
    p = predicate(RealExpression(x) >= Real(0))
    approximate = ApproximateContinuousTimeSignal(space, (0, 2),
        lambda t: FloatDPApproximationPoint([FloatDPApproximation(1, dp)]))

    def state_box():
        return FloatDPExactBox([FloatDPExactInterval(FloatDP(1, dp), FloatDP(2, dp))])

    validated = ValidatedContinuousTimeSignal(space, (0, 2),
        lambda t: state_box(), lambda interval: state_box())
    grid = STLContinuousMonitorOptions(Rational(1, 2), 1000)
    smooth = STLSmoothSemantics(1)
    f = F(p, (0, 1))
    value = robustness(f, approximate, 0, smooth, grid)
    assert value.raw().get_d() == pytest.approx(1 + math.log(3))
    result = smooth_robustness_enclosure(f, validated, (0, 1), smooth, grid)
    assert 1 - 1e-12 < result.lower().raw().get_d() <= 1
    assert 3.09 < result.upper().raw().get_d() < 3.10

    # A validated query evaluates the same conventional objective as approximate.
    conventional = robustness(f, validated, (0, 1), smooth, grid)
    assert conventional.lower().raw().get_d() == pytest.approx(1 + math.log(3))
    assert conventional.upper().raw().get_d() == pytest.approx(2 + math.log(3))


def test_explicit_semantics():
    import math
    x = RealVariable("x")
    space = RealSpace([x])
    p = predicate(RealExpression(x) >= Real(0))
    a = STLSampledSignal(space)
    v = ValidatedSTLSampledSignal(space)
    for t in (0, 1):
        a.append(t, FloatDPApproximationVector([0], dp))
        v.append(t, FloatDPBoundsVector([0], dp))
    f = F(p, (0, 1))
    standard = STLStandardSemantics()
    smooth = STLSmoothSemantics(1)
    assert robustness(f, a, 0, standard).raw().get_d() == 0
    assert robustness(f, v, 0, standard).upper().raw().get_d() == 0
    actual = robustness(f, v, 0, smooth)
    assert actual.lower().raw().get_d() == pytest.approx(math.log(2))
    assert actual.upper().raw().get_d() == pytest.approx(math.log(2))
    assert smooth_robustness_enclosure(f, v, 0, smooth).lower().raw().get_d() <= 0
    assert len(robustness_trace(f, a, standard)) == 1
    assert len(smooth_robustness_enclosure_trace(f, v, smooth)) == 1


def test_robustness_gradient():
    x, y = RealVariable("x"), RealVariable("y")
    space = RealSpace([x, y])
    p = predicate(sqr(RealExpression(x)) + 2 * RealExpression(y) >= Real(0))
    f = F(p, (0, 1))
    approximate = STLSampledSignal(space)
    validated = ValidatedSTLSampledSignal(space)
    for t in (2, 3):
        approximate.append(t, FloatDPApproximationVector([1, 0], dp))
        validated.append(t, FloatDPBoundsVector([1, 0], dp))
    semantics = STLSmoothSemantics(1)
    grad = robustness_gradient(f, approximate, 2, semantics)
    assert len(grad) == 2
    for k, (delay, value) in enumerate(grad):
        assert delay == Rational(k)
        assert value[0].raw().get_d() == pytest.approx(1)
        assert value[1].raw().get_d() == pytest.approx(1)
    bounds = robustness_gradient(f, validated, 2, semantics)
    assert len(bounds) == 2
    for k, (delay, value) in enumerate(bounds):
        assert delay == Rational(k)
        for j in (0, 1):
            assert value[j].lower().raw().get_d() <= 1 <= value[j].upper().raw().get_d()
    q = predicate(RealExpression(x) >= Real(0))
    assert robustness_gradient(q | q, approximate, 2, semantics)[0][1][0].raw().get_d() == pytest.approx(1)
    assert robustness_gradient(~q, approximate, 2, semantics)[0][1][0].raw().get_d() == pytest.approx(-1)
    continuous = ApproximateContinuousTimeSignal(space, (0, 2),
        lambda t: FloatDPApproximationPoint([FloatDPApproximation(1, dp), FloatDPApproximation(0, dp)]))
    grad = robustness_gradient(f, continuous, 0, semantics, STLContinuousMonitorOptions(1))
    assert len(grad) == 2
    assert grad[0][1][0].raw().get_d() == pytest.approx(1)
    with pytest.raises(ValueError):
        robustness_gradient(truth(), approximate, 2, semantics)


def test_validated_continuous_gradient():
    x = RealVariable("x")
    space = RealSpace([x])
    p = predicate(RealExpression(x) >= Real(0))

    def state_box():
        return FloatDPExactBox([FloatDPExactInterval(FloatDP(1, dp), FloatDP(1, dp))])

    signal = ValidatedContinuousTimeSignal(space, (0, 2),
        lambda t: state_box(), lambda interval: state_box())
    grid = STLContinuousMonitorOptions(Rational(1, 2))
    semantics = STLSmoothSemantics(1)
    for start in (0, (0, 1)):
        grad = robustness_gradient(G(p, (0, 1)), signal, start, semantics, grid)
        assert len(grad) == 3
        for k, (delay, value) in enumerate(grad):
            assert delay == Rational(k, 2)
            assert value[0].lower().raw().get_d() == pytest.approx(1 / 3)
            assert value[0].upper().raw().get_d() == pytest.approx(1 / 3)


def test_exact_large_times_and_keyword_monitoring():
    x = RealVariable("x")
    space = RealSpace([x])
    start = 2 ** 80
    signal = STLSampledSignal(space)
    signal.append(start, FloatDPApproximationVector([1], dp))
    signal.append(start + 1, FloatDPApproximationVector([2], dp))
    p = predicate(RealExpression(x) >= Real(0))
    assert signal.index(start + 1) == 1
    assert robustness(formula=F(p, (0, 1)), signal=signal, time=start).raw().get_d() == 2
    assert len(robustness_trace(formula=p, signal=signal)) == 2
    steps = ApproximateDiscreteTimeSignal(space, -start, 2,
        lambda k: FloatDPApproximationPoint([FloatDPApproximation(1, dp)]))
    assert steps.first_step() == -pow(Integer(2), 80)
    assert str(steps.step(1)) == str(1 - start)
    assert satisfies(formula=G(p, (0, 1)), signal=steps, time=-start)
    assert STLTimeInterval(0, start).contains(start)
    with pytest.raises(TypeError):
        signal.index(True)


def test_validated_finite_ranges():
    x = RealVariable("x")
    space = RealSpace([x])
    signal = ValidatedSTLSampledSignal(space)
    for t, lo, hi in [(0, -2, -1), (2, 1, 2)]:
        signal.append_box(t, FloatDPExactBox([FloatDPExactInterval(FloatDP(lo, dp), FloatDP(hi, dp))]))
    f = predicate(sqr(RealExpression(x)) >= Real(0)).atomic_predicate().margin(space)
    r = signal.evaluate_range(f, (0, 2))
    assert r.lower().raw().get_d() == 1
    assert r.upper().raw().get_d() == 4
    assert signal.range((0, 2)).dimension() == 1
    with pytest.raises(ValueError):
        signal.range((1, 1))
    with pytest.raises(ValueError):
        signal.range((0, 3))

    def state_box():
        return FloatDPExactBox([FloatDPExactInterval(FloatDP(1, dp), FloatDP(2, dp))])

    steps = ValidatedDiscreteTimeSignal(space, 2, 3, lambda k: state_box())
    r = steps.evaluate_range(f, (2, 4))
    assert r.lower().raw().get_d() == 1
    assert r.upper().raw().get_d() == 4
    assert steps.range((2, 4)).dimension() == 1
    approximate = ApproximateContinuousTimeSignal(space, (0, 2),
        lambda t: FloatDPApproximationPoint([FloatDPApproximation(2, dp)]))
    assert approximate.evaluate_range(f, 1).raw().get_d() == 4
