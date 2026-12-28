/***************************************************************************
 *            tests/test_continuous_monitor.cpp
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

/** @file tests/test_continuous_monitor.cpp
 *  @brief Tests of approximate and rigorous continuous-time STL semantics.
 */

#include <stdexcept>

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

namespace {

RationalInterval time_range(const Rational& a, const Rational& b) {
    return RationalInterval(a, b);
}

ValidatedEuclideanCompactSet interval_set(const Rational& a, const Rational& b) {
    const FloatDPBounds bounds(a, b, dp);
    return stl_compact_set(FloatDPExactBox{FloatDPExactInterval(bounds.lower_raw(), bounds.upper_raw())});
}

FloatDPApproximationPoint point_at(const Rational& t) {
    return FloatDPApproximationPoint(Vector<FloatDPApproximation>{FloatDPApproximation(t.get_d(), dp)});
}

Rational dip(const Rational& t) {
    return t < Rational(1, 2) ? Rational(1) - 4 * t : 4 * t - 3;
}

ValidatedEuclideanCompactSet dip_range(const RationalInterval& t) {
    const Rational a = dip(t.lower_bound());
    const Rational b = dip(t.upper_bound());
    const Rational lo = a < b ? a : b;
    const Rational hi = a > b ? a : b;
    if (t.lower_bound() <= Rational(1, 2) && Rational(1, 2) <= t.upper_bound()) {
        return interval_set(Rational(-1), hi);
    }
    return interval_set(lo, hi);
}

class ContinuousDomainOracle final : public ContinuousTimeSignalInterface<ApproximateTag> {
    RealSpace _space;
    RationalInterval _domain;

  public:
    ContinuousDomainOracle(const RealSpace& space, const RationalInterval& domain)
        : _space(space), _domain(domain) {}
    const RealSpace& space() const override { return _space; }
    RationalInterval domain() const override { return _domain; }
    ValueType evaluate(const Rational& t) const override { return point_at(t); }
};

class ValidatedDomainOracle final : public ContinuousTimeSignalInterface<ValidatedTag> {
    RealSpace _space;
    RationalInterval _domain;

  public:
    ValidatedDomainOracle(const RealSpace& space, const RationalInterval& domain)
        : _space(space), _domain(domain) {}
    const RealSpace& space() const override { return _space; }
    RationalInterval domain() const override { return _domain; }
    ValueType evaluate(const Rational& t) const override { return interval_set(t, t); }
    ValueType range(const RationalInterval& t) const override { return interval_set(t.lower_bound(), t.upper_bound()); }
};

} // namespace

class Fixture : public Ariadne::Testing::ContextFixture {
  public:
    explicit Fixture(Ariadne::Testing::Context& context) : ContextFixture(context) {}

    void test_linear() {
        RealVariable x("x");
        RealSpace sp({x});
        FunctionalContinuousTimeSignal<ApproximateTag> a(sp, time_range(0, 2), point_at);
        FunctionalContinuousTimeSignal<ValidatedTag> v(sp, time_range(0, 2), [](const Rational& t) { return interval_set(t, t); }, [](const RationalInterval& t) { return interval_set(t.lower_bound(), t.upper_bound()); });
        const STLContinuousMonitorOptions options(Rational(1, 2));
        const auto p = predicate(RealExpression(x) >= 0);
        const auto strict = predicate(RealExpression(x) > 0);
        const auto goal = predicate(RealExpression(x) >= 1);
        const auto safe = predicate(RealExpression(x) < 3);
        ARIADNE_TESTING_PROVE(satisfies(G(p, {0, 2}), a, Rational(0), options));
        ARIADNE_TESTING_PROVE(!satisfies(G(strict, {0, 2}), a, Rational(0), options));
        ARIADNE_TESTING_PROVE(definitely(satisfies(G(p, {0, 2}), v, Rational(0), options)));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(G(strict, {0, 2}), v, Rational(0), options)));
        ARIADNE_TESTING_EXPECT_SAME(robustness(G(p, {0, 2}), v, Rational(0), options), FloatDPBounds(0, dp));
        ARIADNE_TESTING_EXPECT_SAME(robustness(F(p, {0, 2}), v, Rational(0), options), FloatDPBounds(2, dp));
        ARIADNE_TESTING_PROVE(robustness(F(p, {0, 2}), a, Rational(0), options).raw() == 2);
        ARIADNE_TESTING_EXPECT_SAME(robustness(U(safe, goal, {1, 2}), v, Rational(0), options), FloatDPBounds(1, dp));
        ARIADNE_TESTING_PROVE(definitely(satisfies(U(safe, goal, {1, 2}), v, Rational(0), options)));
        ARIADNE_TESTING_EXPECT_SAME(robustness(R(!safe, !goal, {1, 2}), v, Rational(0), options), FloatDPBounds(-1, dp));
        ARIADNE_TESTING_EXPECT_SAME(robustness(G(F(goal, {0, 1}), {0, 1}), v, Rational(0), options), FloatDPBounds(0, dp));
        ARIADNE_TESTING_EXPECT_SAME(robustness(F(p, {1, 1}), v, time_range(0, 1), options), FloatDPBounds(1, 2, dp));
        ARIADNE_TESTING_PROVE(definitely(satisfies(F(strict, {1, 1}), v, time_range(0, 1), options)));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(U(strict, goal, {0, 2}), v, Rational(0), options)));
        ARIADNE_TESTING_PROVE(definitely(satisfies(U(p, p, {0, 0}), v, Rational(0), options)));
    }

    void test_intersample_violation() {
        RealVariable x("x");
        RealSpace sp({x});
        FunctionalContinuousTimeSignal<ApproximateTag> a(sp, time_range(0, 1),
                                                         [](const Rational& t) { return point_at(dip(t)); });
        FunctionalContinuousTimeSignal<ValidatedTag> v(sp, time_range(0, 1), [](const Rational& t) { return interval_set(dip(t), dip(t)); }, dip_range);
        const auto safe = predicate(RealExpression(x) > 0);
        const auto avoid = G(safe, {0, 1});
        const auto reach = F(!safe, {0, 1});
        const auto reach_avoid = U(safe, truth(), {1, 1});
        const STLContinuousMonitorOptions coarse(Rational(1));
        const STLContinuousMonitorOptions fine(Rational(1, 2));
        ARIADNE_TESTING_PROVE(satisfies(avoid, a, Rational(0), coarse));
        ARIADNE_TESTING_PROVE(!satisfies(avoid, a, Rational(0), fine));
        ARIADNE_TESTING_PROVE(!definitely(satisfies(avoid, v, Rational(0), coarse)));
        ARIADNE_TESTING_EXPECT_SAME(robustness(avoid, v, Rational(0), coarse), FloatDPBounds(-1, 1, dp));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(avoid, v, Rational(0), fine)));
        ARIADNE_TESTING_EXPECT_SAME(robustness(avoid, v, Rational(0), fine), FloatDPBounds(-1, dp));
        ARIADNE_TESTING_PROVE(!satisfies(reach, a, Rational(0), coarse));
        ARIADNE_TESTING_PROVE(definitely(satisfies(reach, v, Rational(0), fine)));
        ARIADNE_TESTING_PROVE(satisfies(reach_avoid, a, Rational(0), coarse));
        ARIADNE_TESTING_PROVE(!definitely(satisfies(reach_avoid, v, Rational(0), coarse)));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(reach_avoid, v, Rational(0), fine)));
    }

    void test_until_between_grid_points() {
        RealVariable x("x");
        RealSpace sp({x});
        FunctionalContinuousTimeSignal<ValidatedTag> v(sp, time_range(0, 1), [](const Rational& t) { return interval_set(t, t); }, [](const RationalInterval& t) { return interval_set(t.lower_bound(), t.upper_bound()); });
        // The inclusive prefix margin is 1-t and the goal margin is t.
        // Their minimum has its maximum 1/2 at the interior witness t=1/2.
        auto safe = predicate(RealExpression(x) < 1);
        auto goal = predicate(RealExpression(x) > 0);
        const auto f = U(safe, goal, {0, 1});
        const STLContinuousMonitorOptions coarse(Rational(1));
        const STLContinuousMonitorOptions fine(Rational(1, 2));
        ARIADNE_TESTING_EXPECT_SAME(robustness(f, v, Rational(0), coarse), FloatDPBounds(0, 1, dp));
        const auto coarse_evidence = satisfies(f, v, Rational(0), coarse);
        ARIADNE_TESTING_PROVE(!definitely(coarse_evidence) && possibly(coarse_evidence));
        ARIADNE_TESTING_EXPECT_SAME(robustness(f, v, Rational(0), fine), FloatDPBounds(Rational(1, 2), dp));
        ARIADNE_TESTING_PROVE(definitely(satisfies(f, v, Rational(0), fine)));
        ARIADNE_TESTING_EXPECT_SAME(robustness(R(!safe, !goal, {0, 1}), v, Rational(0), coarse), FloatDPBounds(-1, 0, dp));

        // The inclusive prefix already violates the strict constraint at
        // the start. Its zero margin is still the best possible witness.
        const auto strict_at_start = U(predicate(RealExpression(x) < 0), truth(), {0, 1});
        ARIADNE_TESTING_PROVE(!possibly(satisfies(strict_at_start, v, Rational(0), coarse)));
        ARIADNE_TESTING_EXPECT_SAME(robustness(strict_at_start, v, Rational(0), coarse), FloatDPBounds(0, dp));
    }

    void test_mp_until_between_grid_points() {
        using Signal = FunctionalContinuousTimeSignal<ValidatedTag>;
        const RealVariable x("x");
        const RealSpace space({x});
        const MultiplePrecision precision(128u);
        const Rational delta = pow(Rational(2), Int(-80));
        const auto point = [=](const Rational& t) -> Signal::SampleValueType {
            return STLMPState<ValidatedTag>{FloatMPBounds(Rational(1) + delta * t, precision)};
        };
        const auto range = [=](const RationalInterval& time) -> Signal::SampleValueType {
            return STLMPState<ValidatedTag>{FloatMPBounds(Rational(1) + delta * time.lower_bound(),
                                                          Rational(1) + delta * time.upper_bound(), precision)};
        };
        const Signal signal(space, time_range(0, 1), precision, point, range);
        const auto safe = predicate(RealExpression(x) < Real(Rational(1) + delta));
        const auto goal = predicate(RealExpression(x) > 1);
        const auto formula = U(safe, goal, {0, 1});
        const STLContinuousMonitorOptions coarse(Rational(1)), fine(Rational(1, 2));
        const auto coarse_margin = std::get<FloatMPBounds>(standard_robustness(formula, signal, Rational(0), coarse));
        const auto fine_margin = std::get<FloatMPBounds>(standard_robustness(formula, signal, Rational(0), fine));
        ARIADNE_TESTING_PROVE(coarse_margin.precision() == precision && fine_margin.precision() == precision);
        ARIADNE_TESTING_PROVE(coarse_margin.lower_raw() == 0 && coarse_margin.upper_raw() == FloatMP(delta, precision));
        const FloatMP witness_margin(delta / Rational(2), precision);
        ARIADNE_TESTING_PROVE(fine_margin.lower_raw() == witness_margin && fine_margin.upper_raw() == witness_margin);
        const auto coarse_evidence = satisfies(formula, signal, Rational(0), coarse);
        ARIADNE_TESTING_PROVE(!definitely(coarse_evidence) && possibly(coarse_evidence));
        ARIADNE_TESTING_PROVE(definitely(satisfies(formula, signal, Rational(0), fine)));
    }

    void test_family_uncertainty() {
        RealVariable x("x");
        RealSpace sp({x});
        // Family containing the two constant trajectories x=-1 and x=1.
        // Every enclosure intersects the goal, but not every trajectory reaches it.
        FunctionalContinuousTimeSignal<ValidatedTag> v(sp, time_range(0, 2), [](const Rational&) { return interval_set(-1, 1); }, [](const RationalInterval&) { return interval_set(-1, 1); });
        auto p = predicate(RealExpression(x) > 0);
        const STLContinuousMonitorOptions options(Rational(1, 2));
        auto f = F(p, {0, 2});
        const auto evidence = satisfies(f, v, Rational(0), options);
        ARIADNE_TESTING_PROVE(!definitely(evidence) && possibly(evidence));
        ARIADNE_TESTING_EXPECT_SAME(robustness(f, v, Rational(0), options), FloatDPBounds(-1, 1, dp));
        const auto until_evidence = satisfies(U(truth(), p, {0, 2}), v, Rational(0), options);
        ARIADNE_TESTING_PROVE(!definitely(until_evidence) && possibly(until_evidence));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(F(predicate(RealExpression(x) > 2), {0, 2}), v, Rational(0), options)));
    }

    void test_limits() {
        RealVariable x("x");
        RealSpace sp({x});
        FunctionalContinuousTimeSignal<ApproximateTag> a(sp, time_range(0, 2), point_at);
        auto f = G(predicate(RealExpression(x) >= 0), {0, 2});
        Bool rejected = false;
        try {
            (void)robustness(f, a, Rational(1));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            (void)STLContinuousMonitorOptions(Rational(0));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            (void)STLContinuousMonitorOptions(Rational(1), 0);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            (void)robustness(f, a, Rational(0), STLContinuousMonitorOptions(Rational(1), 1));
        } catch (const std::runtime_error&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
    }

    void test_query_validation() {
        const RealVariable x("x");
        const RealSpace space({x});
        const auto formula = predicate(RealExpression(x) >= 0);
        const auto positive_inf = Rational::inf();
        const RationalInterval domain(Rational(0), Rational(1));
        const RationalInterval unbounded_below(-positive_inf, Rational(1)), unbounded_above(Rational(0), positive_inf);
        const RationalInterval reversed(Rational(1), Rational(0));
        const FunctionalContinuousTimeSignal<ValidatedTag> validated(space, domain, [](const Rational& t) { return interval_set(t, t); }, [](const RationalInterval& t) { return interval_set(t.lower_bound(), t.upper_bound()); });
        const ContinuousDomainOracle legacy(space, domain);
        const auto legacy_state = legacy.state_at(Rational(1, 2));
        const auto& legacy_point = std::get<FloatDPApproximationPoint>(legacy_state);
        ARIADNE_TESTING_PROVE(legacy_point.dimension() == 1u);
        ARIADNE_TESTING_PROVE(legacy_point[0].raw() == FloatDP(0.5_x, dp));
        for (const auto& invalid: {unbounded_below, unbounded_above, reversed}) {
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)robustness(formula, validated, invalid), "Invalid STL monitoring time");
            const ContinuousDomainOracle oracle(space, invalid);
            const ValidatedDomainOracle enclosure_oracle(space, invalid);
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)robustness(formula, oracle, Rational(0)), "Invalid STL continuous signal domain");
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)robustness(formula, enclosure_oracle, Rational(0)), "Invalid STL continuous signal domain");
        }
        const auto unavailable = robustness(formula, validated, Rational(-1));
        ARIADNE_TESTING_PROVE(unavailable.lower_raw() == -FloatDP::inf(dp));
        ARIADNE_TESTING_PROVE(unavailable.upper_raw() == FloatDP::inf(dp));
    }

    void test_partial_validated_horizon() {
        const RealVariable x("x");
        const RealSpace space({x});
        // End at 39, not at a multiple of the monitor step.
        const ValidatedDomainOracle signal(space, time_range(0, 39));
        const STLContinuousMonitorOptions options(Rational(10));
        const auto safe = predicate(RealExpression(x) >= 0);
        const auto bad_at_end = predicate(RealExpression(x) < 39);
        const auto goal_at_end = predicate(RealExpression(x) >= 39);
        const auto unknown = [](const ValidatedKleenean& v) { return !definitely(v) && possibly(v); };
        ARIADNE_TESTING_PROVE(unknown(satisfies(G(safe, {0, 40}), signal, Rational(0), options)));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(G(bad_at_end, {0, 40}), signal, Rational(0), options)));
        ARIADNE_TESTING_PROVE(definitely(satisfies(F(goal_at_end, {0, 40}), signal, Rational(0), options)));
        ARIADNE_TESTING_PROVE(unknown(satisfies(F(predicate(RealExpression(x) > 40), {0, 40}), signal, Rational(0), options)));
        ARIADNE_TESTING_PROVE(definitely(satisfies(U(safe, goal_at_end, {0, 40}), signal, Rational(0), options)));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(U(bad_at_end, truth(), {40, 40}), signal, Rational(0), options)));
        ARIADNE_TESTING_PROVE(definitely(satisfies(R(!bad_at_end, falsity(), {40, 40}), signal, Rational(0), options)));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(G(F(goal_at_end, {0, 0}), {0, 40}), signal, Rational(0), options)));
        ARIADNE_TESTING_PROVE(unknown(satisfies(safe, signal, time_range(38, 40), options)));
        ARIADNE_TESTING_PROVE(unknown(satisfies(safe, signal, Rational(40), options)));
        const auto g = robustness(G(bad_at_end, {0, 40}), signal, Rational(0), options);
        const auto e = robustness(F(goal_at_end, {0, 40}), signal, Rational(0), options);
        ARIADNE_TESTING_PROVE(g.lower_raw() == -FloatDP::inf(dp) && g.upper_raw() == 0);
        ARIADNE_TESTING_PROVE(e.lower_raw() == 0 && e.upper_raw() == FloatDP::inf(dp));
    }

    void test_short_circuit() {
        const RealVariable x("x");
        const RealSpace space({x});
        SizeType observations = 0;
        const FunctionalContinuousTimeSignal<ApproximateTag> signal(space, time_range(0, 1),
                                                                    [&observations](const Rational& t) {
                                                                        ++observations;
                                                                        return point_at(t);
                                                                    });
        const auto positive = predicate(RealExpression(x) > 0);
        const auto nonnegative = predicate(RealExpression(x) >= 0);
        const STLContinuousMonitorOptions options(Rational(1, 2));
        ARIADNE_TESTING_PROVE(!satisfies(G(positive, {0, 1}), signal, Rational(0), options));
        ARIADNE_TESTING_PROVE(observations == 1u);
        observations = 0;
        ARIADNE_TESTING_PROVE(satisfies(F(nonnegative, {0, 1}), signal, Rational(0), options));
        ARIADNE_TESTING_PROVE(observations == 1u);
        observations = 0;
        ARIADNE_TESTING_PROVE(!satisfies(falsity() && positive, signal, Rational(0), options));
        ARIADNE_TESTING_PROVE(observations == 0u);
        ARIADNE_TESTING_PROVE(satisfies(truth() || positive, signal, Rational(0), options));
        ARIADNE_TESTING_PROVE(observations == 0u);
        ARIADNE_TESTING_PROVE(satisfies(U(nonnegative, truth(), {0, 1}), signal, Rational(0), options));
        ARIADNE_TESTING_PROVE(observations == 1u);
        observations = 0;
        ARIADNE_TESTING_PROVE(!satisfies(R(!nonnegative, falsity(), {0, 1}), signal, Rational(0), options));
        ARIADNE_TESTING_PROVE(observations == 1u);
        observations = 0;
        ARIADNE_TESTING_PROVE(robustness(G(positive, {0, 1}), signal, Rational(0), options).raw() == 0);
        ARIADNE_TESTING_PROVE(observations == 3u);

        SizeType points = 0, cells = 0;
        const FunctionalContinuousTimeSignal<ValidatedTag> validated(space, time_range(0, 1), [&points](const Rational& t) {
                ++points;
                return t == 0 ? interval_set(-1, 1) : interval_set(-1, -1); }, [&cells](const RationalInterval&) {
                ++cells;
                return interval_set(-1, 1); });
        ARIADNE_TESTING_PROVE(!possibly(satisfies(G(positive, {0, 1}), validated, Rational(0), options)));
        ARIADNE_TESTING_PROVE(points == 2u);
        ARIADNE_TESTING_PROVE(cells == 1u);
    }

    void test_cell_short_circuit() {
        const RealVariable x("x");
        const RealSpace space({x});
        SizeType points = 0u, cells = 0u;
        // The interval oracle gives a tighter enclosure of the same
        // trajectories than the point oracle.
        const FunctionalContinuousTimeSignal<ValidatedTag> signal(space, time_range(0, 1), [&points](const Rational&) {
                                                                      ++points;
                                                                      return interval_set(-1, 2); }, [&cells](const RationalInterval&) {
                                                                      ++cells;
                                                                      return interval_set(1, 2); });
        const auto goal = predicate(RealExpression(x) >= 1);
        const STLContinuousMonitorOptions options(Rational(1));
        ARIADNE_TESTING_PROVE(definitely(satisfies(F(goal, {0, 1}), signal, Rational(0), options)));
        ARIADNE_TESTING_PROVE(points == 1u && cells == 1u);

        points = 0u;
        cells = 0u;
        ARIADNE_TESTING_PROVE(definitely(satisfies(U(truth(), goal, {0, 1}), signal, Rational(0), options)));
        ARIADNE_TESTING_PROVE(points == 1u && cells == 1u);
    }

    void test_shared_continuous_observation() {
        const RealVariable x("x");
        const RealSpace space({x});
        SizeType observations = 0;
        const FunctionalContinuousTimeSignal<ApproximateTag> signal(space, time_range(0, 1),
                                                                    [&observations](const Rational& t) {
                                                                        ++observations;
                                                                        return point_at(t);
                                                                    });
        const auto atom = predicate(RealExpression(x) >= 0);
        const auto formula = atom || atom;
        ARIADNE_TESTING_PROVE(robustness(formula, signal, Rational(1)).raw() == 1);
        ARIADNE_TESTING_PROVE(observations == 1);
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_continuous_monitor");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_linear);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_intersample_violation);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_until_between_grid_points);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_mp_until_between_grid_points);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_family_uncertainty);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_limits);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_query_validation);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_partial_validated_horizon);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_short_circuit);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_cell_short_circuit);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_shared_continuous_observation);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
