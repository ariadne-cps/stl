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


def test_quantified_family_binding_smoke():
    x = RealVariable("x")
    space = RealSpace([x])
    formula = G(predicate(RealExpression(x) >= Real(0)), (0, 1))

    def box(value):
        return FloatDPExactBox([FloatDPExactInterval(FloatDP(value, dp), FloatDP(value, dp))])

    def sampled(value):
        signal = ValidatedSTLSampledSignal(space)
        for t in (0, 1):
            signal.append_box(t, box(value))
        return signal

    def discrete(value):
        return ValidatedDiscreteTimeSignal(space, 0, 2, lambda k: box(value))

    def continuous(value):
        return ValidatedContinuousTimeSignal(space, (0, 1),
                                             lambda t: box(value), lambda window: box(value))

    for family_type, candidate_type, signal_factory in (
        (SampledSignalFamily, SampledSignalWitnessCandidate, sampled),
        (DiscreteTimeSignalFamily, DiscreteTimeSignalWitnessCandidate, discrete),
        (ContinuousTimeSignalFamily, ContinuousTimeSignalWitnessCandidate, continuous),
    ):
        positive, negative = signal_factory(1), signal_factory(-1)
        child = candidate_type(lambda: positive)
        root = candidate_type(lambda: None, lambda: [child])
        violation = candidate_type(lambda: negative)
        family = family_type(lambda: (iter([positive, negative]), True),
                             lambda: iter([root, violation]))
        assert definitely(E(formula, family, 0))
        assert not possibly(A(formula, family, 0))
        assert definitely(exists(formula, family, 0))
        assert not possibly(all(formula, family, 0))
        assert find_signal_witness(formula, family, 0) is child
        assert root.certify() is None
        assert root.refine()[0] is child
        assert child.certify() is positive

        seen = []
        assert not family.visit_cover(lambda signal: seen.append(signal) or False)
        assert seen[0] is positive
        candidates = []
        family.visit_witness_candidates(lambda candidate: candidates.append(candidate) or False)
        assert candidates[0] is root

        outer = family_type(lambda: ([negative], True))
        assert not possibly(E(formula, outer, 0))
        assert definitely(A(~formula, outer, 0))
        incomplete = family_type(lambda: ([negative], False))
        assert possibly(E(formula, incomplete, 0))
        assert not definitely(E(formula, incomplete, 0))

        empty = family_type(lambda: ([], lambda: True))
        assert not possibly(E(formula, empty, 0))
        assert definitely(A(formula, empty, 0))
        unknown = family_type()
        assert possibly(E(formula, unknown, 0))
        assert not definitely(E(formula, unknown, 0))

        options = STLSignalFamilyMonitorOptions(0, 0, 0)
        assert options.maximum_cover_signals == 0
        assert find_signal_witness(formula, family, 0, options) is None
        options.maximum_witness_candidates = 4
        options.maximum_refinement_depth = 1
        assert find_signal_witness(formula, family, 0, options) is child

        # The certified oracle and returned candidate own their C++ objects,
        # even when created only inside a callback.
        ephemeral = family_type(witnesses=lambda: [candidate_type(lambda: signal_factory(1))])
        returned = find_signal_witness(formula, ephemeral, 0)
        assert definitely(satisfies(formula, returned.certify(), 0))


def test_unrestricted_monitor_defaults():
    x = RealVariable("x")
    signal = ValidatedSTLSampledSignal(RealSpace([x]))
    signal.append(0, FloatDPBoundsVector([1], dp))
    formula = predicate(RealExpression(x) > Real(0))
    options = STLSignalFamilyMonitorOptions()
    assert options.maximum_cover_signals > 256
    assert options.maximum_witness_candidates > 256
    assert options.maximum_refinement_depth > 8
    assert STLContinuousMonitorOptions().maximum_evaluations() > 100000

    cover = SampledSignalFamily(cover=lambda: ([signal] * 257, True))
    assert definitely(A(formula, cover, 0))
    assert not definitely(A(formula, cover, 0, STLSignalFamilyMonitorOptions(256, 0, 0)))

    witness = SampledSignalWitnessCandidate(lambda: signal)
    unresolved = SampledSignalWitnessCandidate(lambda: None)
    candidates = SampledSignalFamily(witnesses=lambda: [unresolved] * 256 + [witness])
    assert find_signal_witness(formula, candidates, 0) is witness
    assert find_signal_witness(formula, candidates, 0, STLSignalFamilyMonitorOptions(0, 256, 8)) is None

    root = witness
    for _ in range(9):
        root = SampledSignalWitnessCandidate(lambda: None, lambda child=root: [child])
    refined = SampledSignalFamily(witnesses=lambda: [root])
    assert find_signal_witness(formula, refined, 0) is witness
    assert find_signal_witness(formula, refined, 0, STLSignalFamilyMonitorOptions(0, 256, 8)) is None



def test_mp_producer_binding_smoke():
    x = RealVariable("x")
    space = RealSpace([x])
    pr = MultiplePrecision(128)
    formula = G(predicate(RealExpression(x) > Real(0)), (0, 1))
    point = FloatMPApproximationVector([1], pr)
    box = FloatMPBoundsVector([1], pr)

    approximate = ApproximateSTLSampledSignal(space, pr)
    validated = ValidatedSTLSampledSignal(space, pr)
    assert validated.precision().bits() == 128
    for t in (0, 1):
        approximate.append(t, point)
        validated.append_native(t, box)
    assert isinstance(approximate.sample_value(0), FloatMPApproximationVector)
    assert isinstance(validated.sample_value(0), FloatMPBoundsVector)
    assert satisfies(formula, approximate, 0)
    assert definitely(satisfies(formula, validated, 0))

    discrete = ValidatedDiscreteTimeSignal(space, 3, 2, lambda k: box, precision=pr)
    assert isinstance(discrete.state_at(3), FloatMPBoundsVector)
    assert definitely(satisfies(formula, discrete, 3))
    continuous = ApproximateContinuousTimeSignal(space, (0, 1), lambda t: point, precision=pr)
    enclosed = ValidatedContinuousTimeSignal(space, (0, 1), lambda t: box,
                                             lambda window: box, precision=pr)
    assert isinstance(continuous.state_at(0), FloatMPApproximationVector)
    assert isinstance(enclosed.state_range((0, 1)), FloatMPBoundsVector)
    assert definitely(satisfies(formula, enclosed, 0))

    candidate = SampledSignalWitnessCandidate(lambda: validated, precision=pr)
    family = SampledSignalFamily(lambda: ([validated], True), lambda: [candidate], precision=pr)
    assert family.precision().bits() == candidate.precision().bits() == 128
    assert definitely(A(formula, family, 0))
    assert find_signal_witness(formula, family, 0) is candidate

    # A DP vector cannot be silently promoted by the MP callback adapter.
    bad = ValidatedDiscreteTimeSignal(space, 0, 2,
                                      lambda k: FloatDPBoundsVector([1], dp), precision=pr)
    try:
        satisfies(formula, bad, 0)
    except TypeError:
        pass
    else:
        raise AssertionError("MP producer accepted a DP callback result")
