/***************************************************************************
 *            tests/test_signal.cpp
 *
 *  Copyright  2026  Luca Geretti
 ****************************************************************************/

/*
 *  This file is part of Ariadne STL.
 *
 *  Ariadne STL is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne STL is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne STL. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file tests/test_signal.cpp
 *  @brief Semantic and numerical tests of STL signal.
 */

#include <memory>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

namespace {

class SampledSetOracle : public SampledSignalInterface<ValidatedTag> {
    RealSpace _space;
    std::vector<ValueType> _values;

  public:
    SampledSetOracle(const RealSpace& space, std::vector<ValueType> values)
        : _space(space), _values(std::move(values)) {}
    const RealSpace& space() const override { return _space; }
    SizeType size() const override { return _values.size(); }
    Rational time(SizeType i) const override { return Rational(i); }
    ValueType value(SizeType i) const override { return _values.at(i); }
};

class SampledObservationOracle final : public SampledSetOracle {
    FloatDPBounds _observation;

  public:
    SampledObservationOracle(const RealSpace& space, const ValueType& set, const FloatDPBounds& observation)
        : SampledSetOracle(space, {set}), _observation(observation) {}
    using SampledSetOracle::evaluate_range;
    FloatDPBounds evaluate_range(const EffectiveScalarMultivariateFunction&, SizeType) const override { return _observation; }
};

class ContinuousSetOracle final : public ContinuousTimeSignalInterface<ValidatedTag> {
    RealSpace _space;
    ValueType _value;

  public:
    ContinuousSetOracle(const RealSpace& space, const ValueType& value) : _space(space), _value(value) {}
    const RealSpace& space() const override { return _space; }
    RationalInterval domain() const override { return {Rational(0), Rational(1)}; }
    ValueType evaluate(const Rational&) const override { return _value; }
    ValueType range(const RationalInterval&) const override { return _value; }
};

// Exercise the public precision-neutral interface independently of the
// forthcoming MP storage and monitor implementation.
class NativeObservationOracle final : public SampledSignalInterface<ValidatedTag> {
    RealSpace _space;
    ObservationType _observation;

  protected:
    ObservationType observe_impl(const EffectiveScalarMultivariateFunction&, SizeType) const override {
        return _observation;
    }

  public:
    NativeObservationOracle(const RealSpace& space, STLPrecision precision, const ObservationType& observation)
        : SampledSignalInterface<ValidatedTag>(precision), _space(space), _observation(observation) {}
    const RealSpace& space() const override { return _space; }
    SizeType size() const override { return 1; }
    Rational time(SizeType) const override { return Rational(0); }
    ValueType value(SizeType) const override {
        throw std::logic_error("Native oracle does not provide a legacy DP set");
    }
};

// Observation-only producer of x(t) = t(1-t) on [0,1]. Its interval
// callback encloses the interior extremum, independently of state access.
class MPContinuousObservationOracle final : public ContinuousTimeSignalInterface<ValidatedTag> {
    RealSpace _space;
    MultiplePrecision _pr;

  protected:
    ObservationType observe_impl(const EffectiveScalarMultivariateFunction& f, const Rational& t) const override {
        const Rational x = t * (Rational(1) - t);
        return stl_observation_range(f, Vector<FloatMPBounds>{FloatMPBounds(x, x, _pr)}, _pr);
    }
    ObservationType observe_impl(const EffectiveScalarMultivariateFunction& f, const RationalInterval&) const override {
        const FloatMPBounds enclosure(Rational(0), Rational(1, 4), _pr);
        return stl_observation_range(f, Vector<FloatMPBounds>{enclosure}, _pr);
    }

  public:
    MPContinuousObservationOracle(const RealSpace& space, MultiplePrecision pr)
        : ContinuousTimeSignalInterface<ValidatedTag>(pr), _space(space), _pr(pr) {}
    const RealSpace& space() const override { return _space; }
    RationalInterval domain() const override { return {Rational(0), Rational(1)}; }
    ValueType evaluate(const Rational&) const override { throw std::logic_error("No DP projection"); }
    ValueType range(const RationalInterval&) const override { throw std::logic_error("No DP projection"); }
};

class ReportedDimensionSet final : public ValidatedEuclideanCompactSetInterface {
    ValidatedEuclideanCompactSet _set;
    DimensionType _dimension;

  public:
    ReportedDimensionSet(const ValidatedEuclideanCompactSet& set, DimensionType dimension)
        : _set(set), _dimension(dimension) {}
    ReportedDimensionSet* clone() const override { return new ReportedDimensionSet(*this); }
    DimensionType dimension() const override { return _dimension; }
    ValidatedLowerKleenean inside(const FloatDPExactBox& box) const override { return _set.inside(box); }
    ValidatedLowerKleenean separated(const FloatDPExactBox& box) const override { return _set.separated(box); }
    FloatDPUpperBox bounding_box() const override { return _set.bounding_box(); }
    OutputStream& _write(OutputStream& os) const override { return os << _set; }
};

} // namespace

class Fixture : public Ariadne::Testing::ContextFixture {
  public:
    explicit Fixture(Ariadne::Testing::Context& context) : ContextFixture(context) {}
    void test_numerical_precision() {
        RealVariable x("x");
        RealSpace sp({x});
        const auto f = make_function(sp, RealExpression(x) - 1);
        const STLSampledSignal empty(sp);
        ARIADNE_TESTING_PROVE(std::holds_alternative<DoublePrecision>(empty.precision()));

        Rational delta(1);
        for (SizeType i = 0; i < 80u; ++i) {
            delta = delta / Rational(2);
        }
        const Rational state = Rational(1) + delta;
        const Vector<FloatDPBounds> dp_values{FloatDPBounds(state, state, dp)};
        const auto dp_margin = stl_observation_range(f, dp_values, dp);
        ARIADNE_TESTING_PROVE(dp_margin.lower_raw() <= 0);
        ARIADNE_TESTING_PROVE(dp_margin.upper_raw() > 0);

        using A = STLNumericTraits<ApproximateTag, FloatMP>::ScalarType;
        using V = STLNumericTraits<ValidatedTag, FloatMP>::ScalarType;
        for (const auto precision: {MultiplePrecision(128u), MultiplePrecision(256u)}) {
            const Vector<A> point{A(state, precision)};
            const Vector<V> bounds{V(state, state, precision)};
            const auto approximate = stl_observation_range(f, point, precision);
            const auto validated = stl_observation_range(f, bounds, precision);
            ARIADNE_TESTING_PROVE(approximate.precision() == precision);
            ARIADNE_TESTING_PROVE(validated.precision() == precision);
            ARIADNE_TESTING_PROVE(approximate.raw() == FloatMP(delta, precision));
            ARIADNE_TESTING_PROVE(validated.lower_raw() == FloatMP(delta, precision));
            ARIADNE_TESTING_PROVE(validated.upper_raw() == FloatMP(delta, precision));
        }
        const MultiplePrecision p128(128u), p256(256u);
        const Vector<V> values{V(state, state, p128)};
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)stl_observation_range(f, values, p256));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, stl_require_precision(A(state, p128), p256));
    }

    void test_erased_observation() {
        RealVariable x("x");
        RealSpace sp({x});
        const auto f = make_function(sp, RealExpression(x));
        const auto formula = predicate(RealExpression(x) > 0);
        const MultiplePrecision p128(128u), p256(256u);
        Rational delta(1);
        for (SizeType i = 0; i < 80u; ++i) {
            delta = delta / Rational(2);
        }
        const Rational state = Rational(1) + delta;
        const FloatMPBounds evidence(state, state, p128);
        const NativeObservationOracle native(sp, p128, evidence);
        const SampledSignalInterface<ValidatedTag>& signal = native;
        ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(signal.precision()) == p128);
        const auto observed = signal.observe(f, 0u);
        const auto& bounds = std::get<FloatMPBounds>(observed);
        ARIADNE_TESTING_PROVE(bounds.precision() == p128);
        ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(stl_observation_precision(observed)) == p128);
        ARIADNE_TESTING_PROVE(bounds.lower_raw() == FloatMP(state, p128));
        ARIADNE_TESTING_PROVE(bounds.upper_raw() == FloatMP(state, p128));
        ARIADNE_TESTING_EXPECT_THROWS(std::out_of_range, (void)signal.observe(f, 1u));
        // Both common monitoring paths inherit the oracle precision.
        ARIADNE_TESTING_PROVE(definitely(satisfies(formula, signal, Rational(0))));
        const auto margin = std::get<FloatMPBounds>(standard_robustness(formula, signal, Rational(0)));
        ARIADNE_TESTING_PROVE(margin.precision() == p128);
        ARIADNE_TESTING_PROVE(margin.lower_raw() == FloatMP(state, p128) && margin.upper_raw() == FloatMP(state, p128));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)robustness(formula, signal, Rational(0)));

        const NativeObservationOracle wrong_bits(sp, p256, evidence);
        const NativeObservationOracle wrong_type(sp, p128, FloatDPBounds(1, dp));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)wrong_bits.observe(f, 0u));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)wrong_type.observe(f, 0u));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)satisfies(formula, wrong_bits, Rational(0)));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)satisfies(formula, wrong_type, Rational(0)));
        const RationalInterval instant(Rational(0), Rational(0));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)wrong_bits.observe(f, instant));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)wrong_type.observe(f, instant));

        ValidatedSTLSampledSignal legacy(sp);
        legacy.append(Rational(0), {FloatDPBounds(1, 2, dp)});
        const auto dp_observed = legacy.observe(f, 0u);
        ARIADNE_TESTING_PROVE(std::holds_alternative<DoublePrecision>(stl_observation_precision(dp_observed)));
        ARIADNE_TESTING_EXPECT_SAME(std::get<FloatDPBounds>(dp_observed), FloatDPBounds(1, 2, dp));
    }

    void test_native_sampled_trace() {
        RealVariable x("x");
        const RealSpace space({x});
        const auto f = make_function(space, RealExpression(x) - 1);
        Rational delta(1);
        for (SizeType i = 0; i < 80u; ++i) {
            delta = delta / Rational(2);
        }
        const Rational first = Rational(1) + delta;
        const Rational second = Rational(1) + Rational(2) * delta;
        for (const auto pr: {MultiplePrecision(128u), MultiplePrecision(256u)}) {
            ApproximateSTLSampledSignal approximate(space, pr);
            ValidatedSTLSampledSignal validated(space, pr);
            ARIADNE_TESTING_PROVE(approximate.empty());
            ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(approximate.precision()) == pr);
            approximate.append_native(Rational(0), STLMPState<ApproximateTag>{FloatMPApproximation(first, pr)});
            validated.append_native(Rational(0), STLMPState<ValidatedTag>{FloatMPBounds(first, first, pr)});
            validated.append_native(Rational(2), STLMPState<ValidatedTag>{FloatMPBounds(second, second, pr)});
            const SampledSignalInterface<ApproximateTag>& ap = approximate;
            const SampledSignalInterface<ValidatedTag>& va = validated;
            const auto ap_state = ap.sample_value(0u);
            const auto& point = std::get<STLMPState<ApproximateTag>>(ap_state);
            ARIADNE_TESTING_PROVE(point.get(0).raw() == FloatMP(first, pr));
            const auto ap_obs = std::get<FloatMPApproximation>(ap.observe(f, 0u));
            ARIADNE_TESTING_PROVE(ap_obs.precision() == pr);
            ARIADNE_TESTING_PROVE(ap_obs.raw() == FloatMP(delta, pr));
            const auto va_state = va.sample_value(1u);
            const auto& box = std::get<STLMPState<ValidatedTag>>(va_state);
            ARIADNE_TESTING_PROVE(box.get(0).lower_raw() == FloatMP(second, pr));
            const RationalInterval window(Rational(0), Rational(2));
            const auto hull = std::get<FloatMPBounds>(va.observe(f, window));
            ARIADNE_TESTING_PROVE(hull.precision() == pr);
            ARIADNE_TESTING_PROVE(hull.lower_raw() == FloatMP(delta, pr));
            ARIADNE_TESTING_PROVE(hull.upper_raw() == FloatMP(Rational(2) * delta, pr));
            const auto singleton = std::get<FloatMPBounds>(va.observe(f, RationalInterval(Rational(1), Rational(2))));
            ARIADNE_TESTING_PROVE(singleton.lower_raw() == hull.upper_raw());
            ARIADNE_TESTING_PROVE(singleton.upper_raw() == hull.upper_raw());
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)va.observe(f, RationalInterval(Rational(1), Rational(1))));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)va.evaluate_range(f, window));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)va.value(0u));
            ARIADNE_TESTING_EXPECT_THROWS(std::out_of_range, (void)va.sample_value(2u));
            const STLMPState<ValidatedTag> wrong_bits{FloatMPBounds(1, MultiplePrecision(64u))};
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, validated.append_native(Rational(3), wrong_bits));
            const Vector<FloatDPBounds> wrong_type{FloatDPBounds(1, dp)};
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, validated.append(Rational(3), wrong_type));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, validated.append_native(Rational(2), STLMPState<ValidatedTag>{FloatMPBounds(1, pr)}));
            ARIADNE_TESTING_PROVE(validated.size() == 2);
        }
        // MP53 remains a separate arithmetic selection from DP53.
        const MultiplePrecision p53(53u);
        ValidatedSTLSampledSignal mp53(space, p53);
        mp53.append_native(Rational(0), STLMPState<ValidatedTag>{FloatMPBounds(2, 3, p53)});
        const auto mp53_obs = std::get<FloatMPBounds>(mp53.observe(f, 0u));
        ARIADNE_TESTING_PROVE(mp53_obs.precision() == p53);
        ARIADNE_TESTING_PROVE(mp53_obs.lower_raw() == FloatMP(1, p53));
        ARIADNE_TESTING_PROVE(mp53_obs.upper_raw() == FloatMP(2, p53));
        ValidatedSTLSampledSignal dp_signal(space);
        const STLMPState<ValidatedTag> mp_state{FloatMPBounds(1, p53)};
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, dp_signal.append_native(Rational(0), mp_state));
        ARIADNE_TESTING_PROVE(dp_signal.empty());
    }

    void test_native_sample_state_contracts() {
        const RealVariable x("x");
        const RealSpace space({x});
        const MultiplePrecision precision(128u);
        const FloatMP zero(0, precision), one(1, precision);
        const auto positive_inf = FloatMP::inf(precision);
        ApproximateSTLSampledSignal approximate(space, precision);
        ValidatedSTLSampledSignal validated(space, precision);
        ApproximateSTLSampledSignal dp_signal(space);

        const STLMPState<ApproximateTag> point{FloatMPApproximation(one)};
        const STLMPState<ApproximateTag> nonfinite{FloatMPApproximation(positive_inf)};
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, dp_signal.append_native(0, point), "numerical precision mismatch");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, approximate.append_native(0, nonfinite), "point must be finite");
        ARIADNE_TESTING_PROVE(dp_signal.empty());
        ARIADNE_TESTING_PROVE(approximate.empty());

        for (const auto& bounds: {FloatMPBounds(-positive_inf, zero), FloatMPBounds(zero, positive_inf), FloatMPBounds(one, zero)}) {
            const STLMPState<ValidatedTag> state{bounds};
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, validated.append_native(0, state), "interval sample must be finite and ordered");
            ARIADNE_TESTING_PROVE(validated.empty());
        }
        approximate.append_native(0, point);
        validated.append_native(0, STLMPState<ValidatedTag>{FloatMPBounds(zero, one)});
        ARIADNE_TESTING_PROVE(approximate.size() == 1u);
        ARIADNE_TESTING_PROVE(validated.size() == 1u);
    }

    void test_native_discrete_trace() {
        using Approximate = FunctionalDiscreteTimeSignal<ApproximateTag>;
        using Validated = FunctionalDiscreteTimeSignal<ValidatedTag>;
        const RealVariable x("x");
        const RealSpace space({x});
        const auto f = make_function(space, RealExpression(x) - 1);
        Rational delta(1);
        for (SizeType i = 0; i < 80u; ++i) {
            delta = delta / Rational(2);
        }
        for (const auto pr: {MultiplePrecision(128u), MultiplePrecision(256u)}) {
            const Approximate::NativeEvaluator point = [pr, delta](const Integer& k) {
                const Rational state = Rational(1) + Rational(k) * delta;
                return Approximate::SampleValueType(std::in_place_type<STLMPState<ApproximateTag>>,
                                                    STLMPState<ApproximateTag>{FloatMPApproximation(state, pr)});
            };
            const Validated::NativeEvaluator box = [pr, delta](const Integer& k) {
                const Rational state = Rational(1) + Rational(k) * delta;
                return Validated::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>,
                                                  STLMPState<ValidatedTag>{FloatMPBounds(state, state, pr)});
            };
            const Approximate approximate(space, Integer(2), 3u, pr, point);
            const Validated validated(space, Integer(2), 3u, pr, box);
            const SampledSignalInterface<ApproximateTag>& ap = approximate;
            const SampledSignalInterface<ValidatedTag>& va = validated;
            ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(va.precision()) == pr);
            ARIADNE_TESTING_PROVE(va.time(0u) == Rational(2));
            ARIADNE_TESTING_PROVE(va.time(2u) == Rational(4));
            const auto state = approximate.state_at(Integer(3));
            const auto& values = std::get<STLMPState<ApproximateTag>>(state);
            ARIADNE_TESTING_PROVE(values.get(0).raw() == FloatMP(Rational(1) + Rational(3) * delta, pr));
            const auto observation = std::get<FloatMPApproximation>(ap.observe(f, 1u));
            ARIADNE_TESTING_PROVE(observation.precision() == pr);
            ARIADNE_TESTING_PROVE(observation.raw() == FloatMP(Rational(3) * delta, pr));
            const auto hull = std::get<FloatMPBounds>(va.observe(f, RationalInterval(Rational(2), Rational(4))));
            ARIADNE_TESTING_PROVE(hull.precision() == pr);
            ARIADNE_TESTING_PROVE(hull.lower_raw() == FloatMP(Rational(2) * delta, pr));
            ARIADNE_TESTING_PROVE(hull.upper_raw() == FloatMP(Rational(4) * delta, pr));
            const auto positive = predicate(RealExpression(x) > 1);
            ARIADNE_TESTING_PROVE(satisfies(G(positive, {0, 2}), ap, Rational(2)));
            ARIADNE_TESTING_PROVE(definitely(satisfies(G(positive, {0, 2}), va, Rational(2))));
            const auto discrete_margin = std::get<FloatMPBounds>(standard_robustness(G(positive, {0, 2}), va, Rational(2)));
            ARIADNE_TESTING_PROVE(discrete_margin.precision() == pr);
            ARIADNE_TESTING_PROVE(discrete_margin.lower_raw() == FloatMP(Rational(2) * delta, pr));
            ARIADNE_TESTING_PROVE(discrete_margin.upper_raw() == discrete_margin.lower_raw());
            const auto discrete_approx = std::get<FloatMPApproximation>(standard_robustness(F(positive, {0, 2}), ap, Rational(2)));
            ARIADNE_TESTING_PROVE(discrete_approx.raw() == FloatMP(Rational(4) * delta, pr));
            const auto partial_evidence = satisfies(G(positive, {0, 3}), va, Rational(2));
            ARIADNE_TESTING_PROVE(!definitely(partial_evidence) && possibly(partial_evidence));
            ARIADNE_TESTING_EXPECT_THROWS(std::out_of_range, (void)validated.state_at(Integer(1)));
            ARIADNE_TESTING_EXPECT_THROWS(std::out_of_range, (void)ap.sample_value(3u));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)validated.evaluate(Integer(2)));
            const Validated empty(space, Integer(2), 0u, pr, box);
            ARIADNE_TESTING_PROVE(empty.empty());
            ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(empty.precision()) == pr);

            const Validated wrong_bits(space, Integer(2), 1u, pr, [](const Integer&) {
                return Validated::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>,
                                                  STLMPState<ValidatedTag>{FloatMPBounds(1, MultiplePrecision(64u))});
            });
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)wrong_bits.observe(f, 0u));
            const auto dp_set = stl_compact_set(FloatDPExactBox{FloatDPExactInterval(FloatDP(1, dp), FloatDP(2, dp))});
            const Validated wrong_type(space, Integer(2), 1u, pr, [dp_set](const Integer&) {
                return Validated::SampleValueType(std::in_place_type<Validated::ValueType>, dp_set);
            });
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)wrong_type.sample_value(0u));
            const Approximate malformed(space, Integer(2), 1u, pr, [pr](const Integer&) {
                return Approximate::SampleValueType(std::in_place_type<STLMPState<ApproximateTag>>,
                                                    STLMPState<ApproximateTag>(0u, FloatMPApproximation(0, pr)));
            });
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)malformed.observe(f, 0u));
        }
        const MultiplePrecision p53(53u);
        const Validated native_dp(space, Integer(0), 1u, dp, [](const Integer&) {
            const auto set = stl_compact_set(FloatDPExactBox{FloatDPExactInterval(FloatDP(2, dp), FloatDP(3, dp))});
            return Validated::SampleValueType(std::in_place_type<Validated::ValueType>, set);
        });
        const auto dp_observation = native_dp.observe(f, 0u);
        ARIADNE_TESTING_EXPECT_SAME(std::get<FloatDPBounds>(dp_observation), FloatDPBounds(1, 2, dp));
        const Validated native_mp53(space, Integer(0), 1u, p53, [p53](const Integer&) {
            return Validated::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>,
                                              STLMPState<ValidatedTag>{FloatMPBounds(2, 3, p53)});
        });
        const auto mp_observation = std::get<FloatMPBounds>(native_mp53.observe(f, 0u));
        ARIADNE_TESTING_PROVE(mp_observation.precision() == p53);
        ARIADNE_TESTING_PROVE(mp_observation.lower_raw() == FloatMP(1, p53));
        ARIADNE_TESTING_PROVE(mp_observation.upper_raw() == FloatMP(2, p53));
    }

    void test_native_continuous_trace() {
        using Approximate = FunctionalContinuousTimeSignal<ApproximateTag>;
        using Validated = FunctionalContinuousTimeSignal<ValidatedTag>;
        const RealVariable x("x");
        const RealSpace space({x});
        const auto f = make_function(space, RealExpression(x) - 1);
        const RationalInterval domain(Rational(0), Rational(2));
        Rational delta(1);
        for (SizeType i = 0; i < 80u; ++i) {
            delta = delta / Rational(2);
        }
        for (const auto pr: {MultiplePrecision(128u), MultiplePrecision(256u)}) {
            const Approximate::NativeEvaluator point = [pr, delta](const Rational& t) {
                const Rational x_value = Rational(1) + (Rational(1) + t) * delta;
                return Approximate::SampleValueType(std::in_place_type<STLMPState<ApproximateTag>>,
                                                    STLMPState<ApproximateTag>{FloatMPApproximation(x_value, pr)});
            };
            const Validated::NativeEvaluator box = [pr, delta](const Rational& t) {
                const Rational x_value = Rational(1) + (Rational(1) + t) * delta;
                return Validated::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>,
                                                  STLMPState<ValidatedTag>{FloatMPBounds(x_value, x_value, pr)});
            };
            const Validated::NativeRangeEvaluator range = [pr, delta](const RationalInterval& t) {
                const Rational lower = Rational(1) + (Rational(1) + t.lower_bound()) * delta;
                const Rational upper = Rational(1) + (Rational(1) + t.upper_bound()) * delta;
                return Validated::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>,
                                                  STLMPState<ValidatedTag>{FloatMPBounds(lower, upper, pr)});
            };
            const Approximate approximate(space, domain, pr, point);
            const Validated validated(space, domain, pr, box, range);
            const ContinuousTimeSignalInterface<ApproximateTag>& ap = approximate;
            const ContinuousTimeSignalInterface<ValidatedTag>& va = validated;
            const Rational t(1, 2);
            const auto state = ap.state_at(t);
            const auto& values = std::get<STLMPState<ApproximateTag>>(state);
            ARIADNE_TESTING_PROVE(values.get(0).raw() == FloatMP(Rational(1) + Rational(3, 2) * delta, pr));
            const auto a = std::get<FloatMPApproximation>(ap.observe(f, t));
            ARIADNE_TESTING_PROVE(a.precision() == pr);
            ARIADNE_TESTING_PROVE(a.raw() == FloatMP(Rational(3, 2) * delta, pr));
            const auto v = std::get<FloatMPBounds>(va.observe(f, t));
            ARIADNE_TESTING_PROVE(v.precision() == pr);
            ARIADNE_TESTING_PROVE(v.lower_raw() == a.raw());
            ARIADNE_TESTING_PROVE(v.upper_raw() == a.raw());
            const auto states = va.state_range(domain);
            const auto& interval = std::get<STLMPState<ValidatedTag>>(states);
            ARIADNE_TESTING_PROVE(interval.get(0).upper_raw() == FloatMP(Rational(1) + Rational(3) * delta, pr));
            const auto hull = std::get<FloatMPBounds>(va.observe(f, domain));
            ARIADNE_TESTING_PROVE(hull.precision() == pr);
            ARIADNE_TESTING_PROVE(hull.lower_raw() == FloatMP(delta, pr));
            ARIADNE_TESTING_PROVE(hull.upper_raw() == FloatMP(Rational(3) * delta, pr));
            const auto positive = predicate(RealExpression(x) > 1);
            const STLContinuousMonitorOptions grid(Rational(1, 2));
            ARIADNE_TESTING_PROVE(satisfies(G(positive, {0, 2}), ap, Rational(0), grid));
            ARIADNE_TESTING_PROVE(definitely(satisfies(G(positive, {0, 2}), va, Rational(0), grid)));
            ARIADNE_TESTING_PROVE(definitely(satisfies(G(positive, {0, 1}), va, RationalInterval(Rational(0), Rational(1)), grid)));
            const auto continuous_margin = std::get<FloatMPBounds>(standard_robustness(G(positive, {0, 2}), va, Rational(0), grid));
            ARIADNE_TESTING_PROVE(continuous_margin.precision() == pr);
            ARIADNE_TESTING_PROVE(continuous_margin.lower_raw() == FloatMP(delta, pr) && continuous_margin.upper_raw() == FloatMP(delta, pr));
            const auto continuous_approx = std::get<FloatMPApproximation>(standard_robustness(F(positive, {0, 2}), ap, Rational(0), grid));
            ARIADNE_TESTING_PROVE(continuous_approx.raw() == FloatMP(Rational(3) * delta, pr));
            const auto window_margin = std::get<FloatMPBounds>(standard_robustness(G(positive, {0, 1}), va, RationalInterval(Rational(0), Rational(1)), grid));
            ARIADNE_TESTING_PROVE(window_margin.lower_raw() <= FloatMP(delta, pr) && window_margin.upper_raw() >= FloatMP(Rational(2) * delta, pr));
            ARIADNE_TESTING_PROVE(window_margin.precision() == pr);
            const auto partial_evidence = satisfies(G(positive, {0, 3}), va, Rational(0), grid);
            ARIADNE_TESTING_PROVE(!definitely(partial_evidence) && possibly(partial_evidence));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)va.evaluate(t));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)va.range(domain));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)ap.state_at(Rational(3)));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)va.state_range(RationalInterval(Rational(2), Rational(1))));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)va.observe(f, RationalInterval(Rational(0), Rational(3))));
            const Validated wrong_bits(space, domain, pr, box, [](const RationalInterval&) {
                return Validated::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>,
                                                  STLMPState<ValidatedTag>{FloatMPBounds(1, MultiplePrecision(64u))});
            });
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)wrong_bits.observe(f, domain));
            const Approximate wrong_type(space, domain, pr, [](const Rational&) {
                return Approximate::SampleValueType(std::in_place_type<Approximate::ValueType>,
                                                    FloatDPApproximationPoint(Vector<FloatDPApproximation>{FloatDPApproximation(1, dp)}));
            });
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)wrong_type.observe(f, t));
            const Validated wrong_dimension(space, domain, pr, [pr](const Rational&) { return Validated::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>,
                                                                                                                         STLMPState<ValidatedTag>(0u, FloatMPBounds(0, pr))); }, range);
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)wrong_dimension.state_at(t));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)Validated(space, domain, pr, box, {}));
        }
        const MultiplePrecision p53(53u);
        const MPContinuousObservationOracle oracle(space, p53);
        const auto identity = make_function(space, RealExpression(x));
        const RationalInterval unit(Rational(0), Rational(1));
        const auto interior = std::get<FloatMPBounds>(oracle.observe(identity, unit));
        ARIADNE_TESTING_PROVE(interior.precision() == p53);
        ARIADNE_TESTING_PROVE(interior.lower_raw() == FloatMP(0, p53));
        ARIADNE_TESTING_PROVE(interior.upper_raw() == FloatMP(Rational(1, 4), p53));
        const auto endpoint = std::get<FloatMPBounds>(oracle.observe(identity, Rational(0)));
        ARIADNE_TESTING_PROVE(endpoint.upper_raw() == FloatMP(0, p53));
        const auto positive = predicate(RealExpression(x) > 0);
        const STLContinuousMonitorOptions fine(Rational(1, 2));
        ARIADNE_TESTING_PROVE(definitely(satisfies(F(positive, {0, 1}), oracle, Rational(0), fine)));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(G(!positive, {0, 1}), oracle, Rational(0), fine)));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)oracle.state_range(unit));
    }

    void test_times() {
        RealVariable x("x");
        STLSampledSignal s(RealSpace({x}));
        s.append(0, {FloatDPApproximation(1, dp)});
        s.append(Rational(1, 3), {FloatDPApproximation(2, dp)});
        ARIADNE_TESTING_PROVE(s.size() == 2);
        ARIADNE_TESTING_PROVE(s.index(Rational(1, 3)) == 1);
        Bool rejected = false;
        try {
            s.append(Rational(1, 3), {FloatDPApproximation(4, dp)});
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        ARIADNE_TESTING_PROVE(s.size() == 2);
        rejected = false;
        try {
            (void)s.index(Rational(1, 4));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
    }
    void test_index_boundaries() {
        RealVariable x("x");
        STLSampledSignal s(RealSpace({x}));
        Bool rejected = false;
        try {
            (void)s.index(0);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        s.append(0, {FloatDPApproximation(1, dp)});
        ARIADNE_TESTING_PROVE(s.index(0) == 0);
        rejected = false;
        try {
            (void)s.index(1);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            s.append(-1, {FloatDPApproximation(2, dp)});
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        ARIADNE_TESTING_PROVE(s.size() == 1);
    }
    void test_paradigms() {
        RealVariable x("x");
        RealSpace sp({x});
        FunctionalDiscreteTimeSignal<ApproximateTag> s(sp, Integer(2), 3,
                                                       [](const Integer& k) { return FloatDPApproximationPoint(Vector<FloatDPApproximation>{FloatDPApproximation(k.get_si(), dp)}); });
        auto p = predicate(RealExpression(x) >= 2);
        ARIADNE_TESTING_PROVE(satisfies(G(p, {0, 2}), s, 2));
        ARIADNE_TESTING_PROVE(s.step(2) == Integer(4));
        FunctionalContinuousTimeSignal<ValidatedTag> c(sp, RationalInterval(Rational(0), Rational(2)), [](const Rational&) { return stl_compact_set(FloatDPExactBox{FloatDPExactInterval(FloatDP(1, dp), FloatDP(2, dp))}); }, [](const RationalInterval&) { return stl_compact_set(FloatDPExactBox{FloatDPExactInterval(FloatDP(0, dp), FloatDP(3, dp))}); });
        ARIADNE_TESTING_PROVE(c.domain().lower_bound() == Rational(0));
        ARIADNE_TESTING_PROVE(c.domain().upper_bound() == Rational(2));
        auto f = make_function(sp, RealExpression(x));
        ARIADNE_TESTING_EXPECT_SAME(c.evaluate_range(f, Rational(1)), FloatDPBounds(1, 2, dp));
        ARIADNE_TESTING_EXPECT_SAME(c.evaluate_range(f, RationalInterval(Rational(0), Rational(2))), FloatDPBounds(0, 3, dp));
        Bool rejected = false;
        try {
            (void)c.evaluate_range(f, Rational(3));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            (void)c.evaluate_range(f, RationalInterval(Rational(0), Rational(3)));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
    }
    void test_dimensions() {
        RealVariable x("x"), y("y");
        ValidatedSTLSampledSignal s(RealSpace({x, y}));
        Bool rejected = false;
        try {
            s.append(0, {FloatDPBounds(1, dp)});
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        ARIADNE_TESTING_PROVE(s.empty());
        s.append(0, {FloatDPBounds(1, 2, dp), FloatDPBounds(3, 4, dp)});
        ARIADNE_TESTING_PROVE(s.dimension() == 2);
    }
    void test_validated_sample_windows() {
        RealVariable x("x");
        RealSpace sp({x});
        ValidatedSTLSampledSignal signal(sp);
        signal.append(0, {FloatDPBounds(-2, -1, dp)});
        signal.append(2, {FloatDPBounds(1, 2, dp)});
        const auto time = RationalInterval(Rational(0), Rational(2));
        const auto linear = make_function(sp, RealExpression(x));
        const auto quadratic = make_function(sp, sqr(RealExpression(x)));
        ARIADNE_TESTING_EXPECT_SAME(stl_observation_range(linear, signal.range(time)), FloatDPBounds(-2, 2, dp));
        // Evaluating on individual samples preserves the gap around zero,
        // unlike evaluating the quadratic over the state hull.
        ARIADNE_TESTING_EXPECT_SAME(signal.evaluate_range(quadratic, time), FloatDPBounds(1, 4, dp));
        const auto observed = signal.observe(quadratic, time);
        ARIADNE_TESTING_EXPECT_SAME(std::get<FloatDPBounds>(observed), FloatDPBounds(1, 4, dp));
        const auto singleton = RationalInterval(Rational(1), Rational(2));
        ARIADNE_TESTING_EXPECT_SAME(signal.evaluate_range(linear, singleton), FloatDPBounds(1, 2, dp));
        ARIADNE_TESTING_EXPECT_SAME(stl_observation_range(linear, signal.range(singleton)), FloatDPBounds(1, 2, dp));
        Bool rejected = false;
        try {
            (void)signal.range(RationalInterval(Rational(1), Rational(1)));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            (void)signal.evaluate_range(linear, RationalInterval(Rational(0), Rational(3)));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        const ValidatedSTLSampledSignal empty(sp);
        rejected = false;
        try {
            (void)empty.range(time);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        const FunctionalDiscreteTimeSignal<ValidatedTag> steps(sp, Integer(2), 3,
                                                               [](const Integer& k) {
                                                                   const FloatDP value(k, dp);
                                                                   return stl_compact_set(FloatDPExactBox{FloatDPExactInterval(value, value)});
                                                               });
        const RationalInterval step_window(Rational(2), Rational(4));
        ARIADNE_TESTING_EXPECT_SAME(steps.evaluate_range(linear, step_window), FloatDPBounds(2, 4, dp));
        ARIADNE_TESTING_EXPECT_SAME(stl_observation_range(linear, steps.range(step_window)), FloatDPBounds(2, 4, dp));
    }
    void test_approximate_observation_contract() {
        RealVariable x("x");
        RealSpace sp({x});
        const FunctionalContinuousTimeSignal<ApproximateTag> signal(sp, RationalInterval(Rational(0), Rational(2)),
                                                                    [](const Rational& t) {
                                                                        return FloatDPApproximationPoint(Vector<FloatDPApproximation>{FloatDPApproximation(t, dp)});
                                                                    });
        const auto f = make_function(sp, sqr(RealExpression(x)));
        ARIADNE_TESTING_PROVE(signal.evaluate_range(f, Rational(2)).raw() == 4);
        const FunctionalDiscreteTimeSignal<ApproximateTag> nonfinite(sp, Integer(0), 1,
                                                                     [](const Integer&) {
                                                                         return FloatDPApproximationPoint(Vector<FloatDPApproximation>{FloatDPApproximation(FloatDP::inf(dp))});
                                                                     });
        Bool rejected = false;
        try {
            (void)nonfinite.evaluate(Integer(0));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
    }
    void test_sampled_evaluation() {
        RealVariable x("x");
        RealSpace sp({x});
        STLSampledSignal approximate(sp);
        ValidatedSTLSampledSignal validated(sp);
        ARIADNE_TESTING_PROVE(approximate.empty());
        ARIADNE_TESTING_PROVE(validated.empty());
        approximate.append(0, {FloatDPApproximation(1, dp)});
        approximate.append(Rational(1, 3), {FloatDPApproximation(3, dp)});
        validated.append(0, {FloatDPBounds(1, dp)});
        validated.append(Rational(1, 3), {FloatDPBounds(2, 4, dp)});
        ARIADNE_TESTING_PROVE(!approximate.empty());
        ARIADNE_TESTING_PROVE(!validated.empty());
        const auto point = approximate.evaluate(Rational(1, 3));
        ARIADNE_TESTING_PROVE(point.dimension() == 1);
        ARIADNE_TESTING_PROVE(point[0].raw() == 3);
        const auto set = validated.evaluate(Rational(1, 3));
        const auto f = make_function(sp, RealExpression(x));
        ARIADNE_TESTING_EXPECT_SAME(stl_observation_range(f, set), FloatDPBounds(2, 4, dp));
    }
    template<class P>
    void check_discrete_contract(const RealSpace& sp, const typename FunctionalDiscreteTimeSignal<P>::Evaluator& evaluator,
                                 const typename FunctionalDiscreteTimeSignal<P>::Evaluator& wrong_dimension) {
        using Signal = FunctionalDiscreteTimeSignal<P>;
        Bool rejected = false;
        try {
            (void)Signal(sp, Integer(2), 3, typename Signal::Evaluator{});
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        const MultiplePrecision precision(128u);
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument,
                                              (void)Signal(sp, Integer(2), 3u, precision, typename Signal::NativeEvaluator{}),
                                              "Missing STL step evaluator");
        SizeType calls = 0;
        const Signal signal(sp, Integer(2), 3, [&evaluator, &calls](const Integer& k) {
            ++calls;
            return evaluator(k);
        });
        for (const int k: {1, 5}) {
            rejected = false;
            try {
                (void)signal.evaluate(Integer(k));
            } catch (const std::out_of_range&) {
                rejected = true;
            }
            ARIADNE_TESTING_PROVE(rejected);
        }
        ARIADNE_TESTING_PROVE(calls == 0);
        const auto first = signal.evaluate(Integer(2));
        const auto last = signal.evaluate(Integer(4));
        ARIADNE_TESTING_PROVE(first.dimension() == sp.dimension());
        ARIADNE_TESTING_PROVE(last.dimension() == sp.dimension());
        ARIADNE_TESTING_PROVE(calls == 2);
        ARIADNE_TESTING_EXPECT_THROWS(std::out_of_range, (void)signal.step(signal.size()));
        const Signal malformed(sp, Integer(2), 3, wrong_dimension);
        rejected = false;
        try {
            (void)malformed.evaluate(Integer(2));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
    }
    void test_discrete_contracts() {
        RealVariable x("x");
        RealSpace sp({x});
        check_discrete_contract<ApproximateTag>(
            sp,
            [](const Integer& k) {
                return FloatDPApproximationPoint(Vector<FloatDPApproximation>{FloatDPApproximation(k.get_si(), dp)});
            },
            [](const Integer&) {
                return FloatDPApproximationPoint(Vector<FloatDPApproximation>{FloatDPApproximation(1, dp), FloatDPApproximation(2, dp)});
            });
        check_discrete_contract<ValidatedTag>(
            sp,
            [](const Integer& k) {
                const FloatDP v(k, dp);
                return stl_compact_set(FloatDPExactBox{FloatDPExactInterval(v, v)});
            },
            [](const Integer&) {
                const FloatDP v(1, dp);
                return stl_compact_set(FloatDPExactBox{FloatDPExactInterval(v, v), FloatDPExactInterval(v, v)});
            });
    }
    void test_sampled_input_contracts() {
        const RealVariable x("x"), y("y");
        const RealSpace space({x});
        const RealSpace larger_space({x, y});
        const auto observation = make_function(space, RealExpression(x));
        const auto large_observation = make_function(larger_space, RealExpression(x) + y);
        STLSampledSignal approximate(space);
        ValidatedSTLSampledSignal validated(space);
        const FloatDPApproximationPoint point(Vector<FloatDPApproximation>{FloatDPApproximation(1, dp)});
        const auto set = stl_compact_set(FloatDPExactBox{FloatDPExactInterval(FloatDP(1, dp), FloatDP(2, dp))});
        const auto wrong_set = stl_compact_set(FloatDPExactBox(0));
        const Rational positive_inf = Rational::inf();

        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, approximate.append_point(positive_inf, point));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, validated.append_set(positive_inf, set));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, approximate.append(0, Vector<FloatDPApproximation>{}));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, validated.append_set(0, wrong_set));
        const FloatDPApproximationPoint wrong_point(Vector<FloatDPApproximation>{FloatDPApproximation(1, dp), FloatDPApproximation(2, dp)});
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, approximate.append_point(0, wrong_point));
        const FloatDPApproximationPoint nonfinite(Vector<FloatDPApproximation>{FloatDPApproximation(FloatDP::inf(dp))});
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, approximate.append_point(0, nonfinite));
        ARIADNE_TESTING_PROVE(approximate.empty());
        ARIADNE_TESTING_PROVE(validated.empty());

        approximate.append_point(0, point);
        validated.append_set(0, set);
        validated.append_set(2, set);
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, validated.append_set(2, set));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)approximate.index(positive_inf));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)validated.index(positive_inf));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)validated.index(1));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)validated.index(3));
        ARIADNE_TESTING_EXPECT_THROWS(std::out_of_range, (void)approximate.evaluate_range(observation, 1));
        ARIADNE_TESTING_EXPECT_THROWS(std::out_of_range, (void)validated.evaluate_range(observation, 2));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)approximate.evaluate_range(large_observation, 0));
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::out_of_range, (void)approximate.observe(observation, 1u), "sample index outside signal domain");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)approximate.observe(large_observation, 0u), "observation dimension mismatch");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)validated.observe(large_observation, 0u), "observation dimension mismatch");
        ARIADNE_TESTING_PROVE(approximate.size() == 1);
        ARIADNE_TESTING_PROVE(validated.size() == 2);
    }
    void test_compact_set_contracts() {
        const RealVariable x("x");
        const RealSpace space({x});
        const auto interval = [](int l, int u) { return FloatDPExactInterval(FloatDP(l, dp), FloatDP(u, dp)); };
        const FloatDPExactBox box{interval(1, 2)};
        const auto set = stl_compact_set(box);
        const std::unique_ptr<const SetInterfaceBase<RealVector>> clone(set.reference().clone());
        const auto& cloned_set = dynamic_cast<const ValidatedEuclideanCompactSetInterface&>(*clone);
        ARIADNE_TESTING_PROVE(definitely(cloned_set.inside(FloatDPExactBox{interval(0, 3)})));
        ARIADNE_TESTING_PROVE(definitely(cloned_set.separated(FloatDPExactBox{interval(3, 4)})));
        std::ostringstream printed, expected;
        printed << set;
        expected << box;
        ARIADNE_TESTING_PROVE(printed.str() == expected.str());

        const auto observation = make_function(space, RealExpression(x));
        const auto empty_box = stl_compact_set(FloatDPExactBox(0));
        const ValidatedEuclideanCompactSet wrong_box(ReportedDimensionSet(empty_box, 1));
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)stl_observation_range(observation, empty_box), "observation dimension mismatch");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)stl_observation_range(observation, wrong_box), "bounding box dimension mismatch");
        ValidatedSTLSampledSignal signal(space);
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, signal.append_set(0, wrong_box), "bounding box dimension mismatch");
        ARIADNE_TESTING_PROVE(signal.empty());

        const auto positive_inf = FloatDP::inf(dp);
        for (const auto& invalid: {FloatDPExactInterval(-positive_inf, FloatDP(0, dp)), FloatDPExactInterval(FloatDP(0, dp), positive_inf), interval(2, 1)}) {
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)stl_compact_set(FloatDPExactBox{invalid}), "nonempty bounded state enclosure");
            const Vector<FloatDPBounds> values{FloatDPBounds(invalid.lower_bound(), invalid.upper_bound())};
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, signal.append(0, values), "interval sample must be finite and ordered");
        }
        ARIADNE_TESTING_PROVE(signal.empty());
    }
    void test_sampled_oracle_contracts() {
        const RealVariable x("x");
        const RealSpace space({x});
        const auto f = make_function(space, RealExpression(x));
        const auto set = stl_compact_set(FloatDPExactBox{FloatDPExactInterval(FloatDP(0, dp), FloatDP(1, dp))});
        const auto wrong_dimension = stl_compact_set(FloatDPExactBox(0));
        const ValidatedEuclideanCompactSet wrong_box(ReportedDimensionSet(wrong_dimension, 1));
        const RationalInterval window(Rational(0), Rational(1));
        const SampledSetOracle legacy(space, {set});
        const auto legacy_state = legacy.sample_value(0u);
        const auto& legacy_set = std::get<ValidatedEuclideanCompactSet>(legacy_state);
        ARIADNE_TESTING_EXPECT_SAME(stl_observation_range(f, legacy_set), FloatDPBounds(0, 1, dp));
        const SampledSetOracle first_bad(space, {wrong_dimension, set});
        const SampledSetOracle next_bad(space, {set, wrong_dimension});
        const SampledSetOracle first_box_bad(space, {wrong_box, set});
        const SampledSetOracle next_box_bad(space, {set, wrong_box});
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)first_bad.evaluate_range(f, 0));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)first_bad.range(window));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)next_bad.range(window));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)first_box_bad.range(window));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)next_box_bad.range(window));

        const auto nan = FloatDP::nan(dp);
        const FloatDP zero(0, dp), one(1, dp);
        const RationalInterval instant(Rational(0), Rational(0));
        for (const auto& invalid: {FloatDPBounds(nan, zero), FloatDPBounds(zero, nan), FloatDPBounds(one, zero)}) {
            const SampledObservationOracle oracle(space, set, invalid);
            ARIADNE_TESTING_EXPECT_THROWS(std::domain_error, (void)oracle.evaluate_range(f, instant));
        }
    }
    void test_continuous_oracle_contracts() {
        using Approximate = FunctionalContinuousTimeSignal<ApproximateTag>;
        using Validated = FunctionalContinuousTimeSignal<ValidatedTag>;
        const RealVariable x("x"), y("y");
        const RealSpace space({x});
        const auto f = make_function(space, RealExpression(x));
        const auto wrong_function = make_function(RealSpace({x, y}), RealExpression(x) + y);
        const RationalInterval domain(Rational(0), Rational(1));
        const Approximate::Evaluator point = [](const Rational&) {
            return FloatDPApproximationPoint(Vector<FloatDPApproximation>{FloatDPApproximation(0, dp)});
        };
        const auto good_set = stl_compact_set(FloatDPExactBox{FloatDPExactInterval(FloatDP(0, dp), FloatDP(1, dp))});
        const auto bad_set = stl_compact_set(FloatDPExactBox(0));
        const Validated::Evaluator evaluate = [good_set](const Rational&) { return good_set; };
        const Validated::RangeEvaluator range = [good_set](const RationalInterval&) { return good_set; };
        const auto positive_inf = Rational::inf();
        const RationalInterval reversed(Rational(1), Rational(0));
        const RationalInterval unbounded_below(-positive_inf, Rational(1)), unbounded_above(Rational(0), positive_inf);
        for (const auto& invalid: {unbounded_below, unbounded_above, reversed}) {
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)Approximate(space, invalid, point), "finite nonempty time domain");
        }
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)Approximate(space, domain, {}));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)Validated(space, domain, {}, range));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)Validated(space, domain, evaluate, {}));
        const Approximate approximate(space, domain, point);
        const Validated validated(space, domain, evaluate, range);
        const ContinuousSetOracle legacy(space, good_set);
        const auto legacy_state = legacy.state_at(Rational(0));
        const auto& legacy_set = std::get<ValidatedEuclideanCompactSet>(legacy_state);
        ARIADNE_TESTING_EXPECT_SAME(stl_observation_range(f, legacy_set), FloatDPBounds(0, 1, dp));
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)approximate.observe(wrong_function, Rational(0)), "observation dimension mismatch");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)validated.observe(wrong_function, Rational(0)), "observation dimension mismatch");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)validated.observe(wrong_function, domain), "observation dimension mismatch");
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)approximate.evaluate_range(wrong_function, Rational(0)));
        const Approximate malformed_point(space, domain, [](const Rational&) {
            return FloatDPApproximationPoint(Vector<FloatDPApproximation>{});
        });
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)malformed_point.evaluate(Rational(0)));
        const Validated malformed_set(space, domain, [bad_set](const Rational&) { return bad_set; }, [bad_set](const RationalInterval&) { return bad_set; });
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)malformed_set.evaluate(Rational(0)));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)malformed_set.range(domain));
        const ContinuousSetOracle oracle(space, bad_set);
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)oracle.evaluate_range(f, reversed), "Empty STL time interval");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)oracle.evaluate_range(f, Rational(0)), "signal dimension mismatch");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)oracle.evaluate_range(f, domain), "signal dimension mismatch");
    }
};
int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_signal");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_numerical_precision);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_erased_observation);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_native_sampled_trace);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_native_sample_state_contracts);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_native_discrete_trace);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_native_continuous_trace);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_times);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_index_boundaries);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_dimensions);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_paradigms);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_validated_sample_windows);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_approximate_observation_contract);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_sampled_evaluation);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_discrete_contracts);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_sampled_input_contracts);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_compact_set_contracts);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_sampled_oracle_contracts);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_continuous_oracle_contracts);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
