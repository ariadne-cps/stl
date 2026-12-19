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
