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

#include <sstream>
#include <stdexcept>

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

class Fixture : public Ariadne::Testing::ContextFixture {
  public:
    explicit Fixture(Ariadne::Testing::Context& context) : ContextFixture(context) {}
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
        SizeType calls = 0;
        const Signal signal(sp, Integer(2), 3, [&evaluator, &calls](const Integer& k) {
            ++calls;
            return evaluator(k);
        });
        for (const int k : {1, 5}) {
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

};
int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_signal");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_times);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_index_boundaries);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_dimensions);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_paradigms);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_validated_sample_windows);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_approximate_observation_contract);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_sampled_evaluation);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_discrete_contracts);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
