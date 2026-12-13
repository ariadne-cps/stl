/***************************************************************************
 *            tests/test_smooth_gradient.cpp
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

/** @file tests/test_smooth_gradient.cpp
 *  @brief Analytic and numerical tests of smooth STL sensitivities.
 */

#include <cmath>
#include <stdexcept>
#include <vector>

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

class Fixture : public Ariadne::Testing::ContextFixture {
  public:
    explicit Fixture(Ariadne::Testing::Context& context) : ContextFixture(context) {}

    void test_atomic_and_shared_nodes() {
        RealVariable x("x"), y("y");
        RealSpace sp({x, y});
        STLSampledSignal a(sp);
        ValidatedSTLSampledSignal v(sp);
        a.append(2, {FloatDPApproximation(1, dp), FloatDPApproximation(2, dp)});
        v.append(2, {FloatDPBounds(1, dp), FloatDPBounds(2, dp)});
        const auto p = predicate(sqr(RealExpression(x)) + 3 * RealExpression(y) >= 0);
        const STLSmoothSemantics semantics(1);
        const auto shared = robustness_gradient(p || p, a, 2, semantics);
        ARIADNE_TESTING_PROVE(shared.size() == 1);
        ARIADNE_TESTING_PROVE(shared[0].first == Rational(0));
        ARIADNE_TESTING_PROVE(std::abs(shared[0].second[0].raw().get_d() - 2) < 1e-12);
        ARIADNE_TESTING_PROVE(std::abs(shared[0].second[1].raw().get_d() - 3) < 1e-12);
        const auto enclosed = robustness_gradient(!p, v, 2, semantics);
        ARIADNE_TESTING_PROVE(enclosed.size() == 1);
        ARIADNE_TESTING_EXPECT_SAME(enclosed[0].second[0], FloatDPBounds(-2, dp));
        ARIADNE_TESTING_EXPECT_SAME(enclosed[0].second[1], FloatDPBounds(-3, dp));
        const auto neutral = robustness_gradient(p && truth(), a, 2, semantics);
        ARIADNE_TESTING_PROVE(std::abs(neutral[0].second[1].raw().get_d() - 3) < 1e-12);
        const auto functional = predicate(p.atomic_predicate().margin(sp), STLComparison::GreaterEqual);
        const auto functional_gradient = robustness_gradient(functional, a, 2, semantics);
        ARIADNE_TESTING_PROVE(std::abs(functional_gradient[0].second[0].raw().get_d() - 2) < 1e-12);
    }

    void test_temporal_weights() {
        RealVariable x("x");
        RealSpace sp({x});
        STLSampledSignal a(sp);
        ValidatedSTLSampledSignal v(sp);
        for (int i = 0; i < 3; ++i) {
            a.append(2 + 2 * i, {FloatDPApproximation(1, dp)});
            v.append(2 + 2 * i, {FloatDPBounds(1, dp)});
        }
        const auto p = predicate(RealExpression(x) >= 0);
        const STLSmoothSemantics semantics(2);
        for (const auto& f: {F(p, {0, 2}), G(p, {0, 2})}) {
            const auto grad = robustness_gradient(f, a, 2, semantics);
            const auto bounds = robustness_gradient(f, v, 2, semantics);
            ARIADNE_TESTING_PROVE(grad.size() == 2);
            ARIADNE_TESTING_PROVE(bounds.size() == 2);
            for (SizeType i = 0; i < grad.size(); ++i) {
                ARIADNE_TESTING_PROVE(grad[i].first == Rational(2 * i));
                ARIADNE_TESTING_PROVE(std::abs(grad[i].second[0].raw().get_d() - 0.5) < 1e-12);
                ARIADNE_TESTING_PROVE(bounds[i].second[0].lower_raw().get_d() <= 0.5);
                ARIADNE_TESTING_PROVE(bounds[i].second[0].upper_raw().get_d() >= 0.5);
            }
        }
        const auto late = robustness_gradient(F(p, {2, 2}), a, 2, semantics);
        ARIADNE_TESTING_PROVE(late.size() == 1);
        ARIADNE_TESTING_PROVE(late[0].first == Rational(2));
        ARIADNE_TESTING_PROVE(late[0].second[0].raw() == 1);
    }

    void test_finite_differences() {
        RealVariable x("x");
        RealSpace sp({x});
        const auto p = predicate(RealExpression(x) >= 0);
        const auto q = predicate(sqr(RealExpression(x)) <= 4);
        const auto f = G(U(q, p, {1, 2}), {0, 1}) || !F(p, {0, 3});
        const auto dual = R(!q, !p, {1, 2});
        const STLSmoothSemantics semantics(2);
        const std::vector<double> samples{-0.5, 0.25, 1.0, 0.75};
        const auto make_signal = [&sp](const std::vector<double>& values) {
            STLSampledSignal signal(sp);
            for (SizeType i = 0; i < values.size(); ++i) {
                signal.append(Rational(i), {FloatDPApproximation(values[i], dp)});
            }
            return signal;
        };
        const auto signal = make_signal(samples);
        ValidatedSTLSampledSignal v(sp);
        v.append(0, {FloatDPBounds(-0.5_x, dp)});
        v.append(1, {FloatDPBounds(0.25_x, dp)});
        v.append(2, {FloatDPBounds(1, dp)});
        v.append(3, {FloatDPBounds(0.75_x, dp)});
        for (const auto& formula: {f, dual}) {
            const auto grad = robustness_gradient(formula, signal, 0, semantics);
            const auto validated = robustness_gradient(formula, v, 0, semantics);
            ARIADNE_TESTING_PROVE(grad.size() == validated.size());
            const double epsilon = 1e-5;
            for (SizeType k = 0; k < samples.size(); ++k) {
                auto plus = samples;
                auto minus = samples;
                plus[k] += epsilon;
                minus[k] -= epsilon;
                const double high = robustness(formula, make_signal(plus), 0, semantics).raw().get_d();
                const double low = robustness(formula, make_signal(minus), 0, semantics).raw().get_d();
                double sensitivity = 0;
                for (const auto& entry: grad) {
                    if (entry.first == Rational(k)) {
                        sensitivity = entry.second[0].raw().get_d();
                    }
                }
                ARIADNE_TESTING_PROVE(std::abs(sensitivity - (high - low) / (2 * epsilon)) < 1e-7);
            }
            for (SizeType k = 0; k < grad.size(); ++k) {
                ARIADNE_TESTING_PROVE(grad[k].first == validated[k].first);
                const double sensitivity = grad[k].second[0].raw().get_d();
                ARIADNE_TESTING_PROVE(std::abs(validated[k].second[0].lower_raw().get_d() - sensitivity) < 1e-10);
                ARIADNE_TESTING_PROVE(std::abs(validated[k].second[0].upper_raw().get_d() - sensitivity) < 1e-10);
            }
        }
    }

    void test_validated_uncertainty_and_continuous_grid() {
        RealVariable x("x");
        RealSpace sp({x});
        ValidatedSTLSampledSignal v(sp);
        v.append(0, {FloatDPBounds(-1, 2, dp)});
        const auto quadratic = predicate(sqr(RealExpression(x)) >= 0);
        const STLSmoothSemantics semantics(1);
        const auto g = robustness_gradient(quadratic, v, 0, semantics);
        ARIADNE_TESTING_PROVE(g[0].second[0].lower_raw() <= -2);
        ARIADNE_TESTING_PROVE(g[0].second[0].upper_raw() >= 4);
        const auto box = []() {
            return stl_compact_set(FloatDPExactBox{FloatDPExactInterval(FloatDP(1, dp), FloatDP(1, dp))});
        };
        const RationalInterval domain(Rational(0), Rational(2));
        FunctionalContinuousTimeSignal<ApproximateTag> a(sp, domain,
                                                         [](const Rational&) { return FloatDPApproximationPoint(Vector<FloatDPApproximation>{FloatDPApproximation(1, dp)}); });
        FunctionalContinuousTimeSignal<ValidatedTag> b(sp, domain, [box](const Rational&) { return box(); }, [box](const RationalInterval&) { return box(); });
        const auto p = predicate(RealExpression(x) >= 0);
        const auto f = F(p, {0, 1});
        const STLContinuousMonitorOptions grid(Rational(1, 2));
        const auto grad = robustness_gradient(f, a, Rational(0), semantics, grid);
        const auto bounds = robustness_gradient(f, b, RationalInterval(Rational(0), Rational(1)), semantics, grid);
        const auto point_bounds = robustness_gradient(f, b, Rational(0), semantics, grid);
        ARIADNE_TESTING_PROVE(grad.size() == 3);
        ARIADNE_TESTING_PROVE(bounds.size() == 3);
        ARIADNE_TESTING_PROVE(point_bounds.size() == 3);
        for (SizeType i = 0; i < grad.size(); ++i) {
            ARIADNE_TESTING_PROVE(grad[i].first == Rational(Integer(i), Integer(2)));
            ARIADNE_TESTING_PROVE(std::abs(grad[i].second[0].raw().get_d() - 1.0 / 3.0) < 1e-12);
            const auto target = FloatDPBounds(Rational(1, 3), dp);
            ARIADNE_TESTING_PROVE(bounds[i].second[0].lower_raw() <= target.lower_raw());
            ARIADNE_TESTING_PROVE(bounds[i].second[0].upper_raw() >= target.upper_raw());
            ARIADNE_TESTING_PROVE(point_bounds[i].first == bounds[i].first);
            ARIADNE_TESTING_EXPECT_SAME(point_bounds[i].second[0], bounds[i].second[0]);
        }
        Bool rejected = false;
        try {
            (void)robustness_gradient(truth(), a, Rational(0), semantics);
        } catch (const std::domain_error&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            (void)robustness_gradient(f, a, Rational(2), semantics, grid);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            (void)robustness_gradient(f, a, Rational(0), semantics, STLContinuousMonitorOptions(Rational(1), 1));
        } catch (const std::runtime_error&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
    }
    void test_extreme_scaled_difference() {
        RealVariable x("x");
        RealSpace sp({x});
        // Opposite exact powers of two: the difference is 2^1024,
        // beyond FloatDP, but its product with beta is exactly four.
        const Rational magnitude = pow(Rational(2), Int(1023));
        const STLSmoothSemantics semantics(pow(Rational(2), Int(-1022)));
        STLSampledSignal a(sp);
        ValidatedSTLSampledSignal v(sp);
        a.append(0, {FloatDPApproximation(-magnitude, dp)});
        a.append(1, {FloatDPApproximation(magnitude, dp)});
        v.append(0, {FloatDPBounds(-magnitude, dp)});
        v.append(1, {FloatDPBounds(magnitude, dp)});
        const auto p = predicate(RealExpression(x) >= 0);
        const double small_weight = 1.0 / (1.0 + std::exp(4.0));
        for (const auto& f: {F(p, {0, 1}), G(p, {0, 1})}) {
            const bool maximum = f.kind() == STLFormulaKind::Eventually;
            const auto g = robustness_gradient(f, a, 0, semantics);
            const auto enclosure = robustness_gradient(f, v, 0, semantics);
            ARIADNE_TESTING_PROVE(g.size() == 2);
            ARIADNE_TESTING_PROVE(enclosure.size() == 2);
            for (SizeType i = 0; i < g.size(); ++i) {
                const bool small = maximum ? i == 0 : i == 1;
                const double expected = small ? small_weight : 1.0 - small_weight;
                const auto exact = sigmoid(FloatDPBounds(small ? -4 : 4, dp));
                ARIADNE_TESTING_PROVE(std::abs(g[i].second[0].raw().get_d() - expected) < 1e-12);
                ARIADNE_TESTING_PROVE(enclosure[i].second[0].lower_raw() <= exact.lower_raw());
                ARIADNE_TESTING_PROVE(enclosure[i].second[0].upper_raw() >= exact.upper_raw());
                ARIADNE_TESTING_PROVE(std::abs(enclosure[i].second[0].lower_raw().get_d() - expected) < 1e-12);
                ARIADNE_TESTING_PROVE(std::abs(enclosure[i].second[0].upper_raw().get_d() - expected) < 1e-12);
            }
        }
    }

    void test_shared_uncertain_adjoint() {
        RealVariable x("x");
        ValidatedSTLSampledSignal signal(RealSpace({x}));
        signal.append(0, {FloatDPBounds(-10, 10, dp)});
        auto f = predicate(RealExpression(x) >= 0);
        // Every duplicated soft maximum adds log(2)/beta to its input.
        // Its derivative is identically one, regardless of state uncertainty.
        for (int i = 0; i < 20; ++i) {
            f = f || f;
        }
        const auto g = robustness_gradient(f, signal, 0, STLSmoothSemantics(1));
        ARIADNE_TESTING_PROVE(g.size() == 1);
        ARIADNE_TESTING_EXPECT_SAME(g[0].second[0], FloatDPBounds(1, dp));
    }
    void test_structural_constants_and_cancellation() {
        const RealVariable x("x");
        const RealSpace space({x});
        STLSampledSignal approximate(space);
        ValidatedSTLSampledSignal validated(space);
        approximate.append(0, {FloatDPApproximation(0, dp)});
        validated.append(0, {FloatDPBounds(0, dp)});
        const STLSmoothSemantics semantics(1);
        const auto p = predicate(RealExpression(x) >= 0);
        for (const auto& formula: {p || falsity(), falsity() || p, p && truth(), truth() && p}) {
            const auto approximate_gradient = robustness_gradient(formula, approximate, 0, semantics);
            const auto validated_gradient = robustness_gradient(formula, validated, 0, semantics);
            ARIADNE_TESTING_PROVE(approximate_gradient.size() == 1);
            ARIADNE_TESTING_PROVE(validated_gradient.size() == 1);
            ARIADNE_TESTING_PROVE(approximate_gradient.at(0).second[0].raw() == 1);
            ARIADNE_TESTING_EXPECT_SAME(validated_gradient.at(0).second[0], FloatDPBounds(1, dp));
        }
        const auto cancellation = p || !p;
        const auto approximate_gradient = robustness_gradient(cancellation, approximate, 0, semantics);
        const auto validated_gradient = robustness_gradient(cancellation, validated, 0, semantics);
        ARIADNE_TESTING_PROVE(approximate_gradient.at(0).second[0].raw() == 0);
        ARIADNE_TESTING_EXPECT_SAME(validated_gradient.at(0).second[0], FloatDPBounds(0, dp));
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)robustness_gradient(truth() || falsity(), approximate, 0, semantics), "finite robustness");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)robustness_gradient(p || truth(), validated, 0, semantics), "finite robustness");
    }
    void test_overflow_after_aggregation() {
        const RealVariable x("x");
        const RealSpace space({x});
        STLSampledSignal approximate(space);
        ValidatedSTLSampledSignal validated(space);
        approximate.append(0, {FloatDPApproximation(0, dp)});
        validated.append(0, {FloatDPBounds(0, dp)});
        const STLSmoothSemantics tiny_beta(pow(Rational(2), Int(-1073)));
        const auto p = predicate(RealExpression(x) >= 0);
        const auto formula = p || p;
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)robustness_gradient(formula, approximate, 0, tiny_beta), "Nonfinite STL smooth gradient intermediate");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)robustness_gradient(formula, validated, 0, tiny_beta), "Nonfinite STL smooth gradient intermediate");
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_smooth_gradient");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_atomic_and_shared_nodes);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_temporal_weights);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_finite_differences);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_validated_uncertainty_and_continuous_grid);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_extreme_scaled_difference);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_shared_uncertain_adjoint);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_structural_constants_and_cancellation);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_overflow_after_aggregation);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
