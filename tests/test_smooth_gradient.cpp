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
#include <utility>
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
    void test_mp_gradients() {
        const RealVariable x("x");
        const RealSpace space({x});
        const Rational delta = pow(Rational(2), Int(-80));
        const Rational above = Rational(1) + delta;
        const Rational below = Rational(1) - delta;
        const auto atom = predicate(RealExpression(x) >= 1);
        const auto quadratic = predicate(sqr(RealExpression(x)) >= 0);
        const STLSmoothSemantics semantics(pow(Rational(2), Int(80)));
        using AG = STLRobustnessGradient<ApproximateTag>;
        using VG = STLRobustnessGradient<ValidatedTag>;
        for (const auto pr: {MultiplePrecision(128u), MultiplePrecision(256u)}) {
            ApproximateSTLSampledSignal a(space, pr);
            ValidatedSTLSampledSignal v(space, pr);
            a.append_native(2, STLMPState<ApproximateTag>{FloatMPApproximation(above, pr)});
            a.append_native(4, STLMPState<ApproximateTag>{FloatMPApproximation(below, pr)});
            v.append_native(2, STLMPState<ValidatedTag>{FloatMPBounds(above, above, pr)});
            v.append_native(4, STLMPState<ValidatedTag>{FloatMPBounds(below, below, pr)});
            const auto q = smooth_robustness_gradient(quadratic || quadratic, a, 2, STLSmoothSemantics(1));
            auto qv = smooth_robustness_gradient(!quadratic, v, 2, STLSmoothSemantics(1));
            const auto& qa = std::get<AG::Entries<FloatMP>>(q.values());
            const auto& qb = std::get<VG::Entries<FloatMP>>(qv.values());
            const FloatMP derivative(Rational(2) * above, pr);
            ARIADNE_TESTING_PROVE(qa.size() == 1u && qb.size() == 1u);
            ARIADNE_TESTING_PROVE(qa.at(0).first == Rational(0));
            ARIADNE_TESTING_PROVE(qa.at(0).second.get(0).raw() == derivative);
            ARIADNE_TESTING_PROVE(qb.at(0).second.get(0).lower_raw() == -derivative);
            ARIADNE_TESTING_PROVE(qb.at(0).second.get(0).upper_raw() == -derivative);
            const auto detached_precision = std::move(qv).precision();
            ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(detached_precision) == pr);
            for (const auto& formula: {F(atom, {0, 2}), G(atom, {0, 2})}) {
                const bool maximum = formula.kind() == STLFormulaKind::Eventually;
                const auto approximate = smooth_robustness_gradient(formula, a, 2, semantics);
                const auto validated = smooth_robustness_gradient(formula, v, 2, semantics);
                ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(approximate.precision()) == pr);
                ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(validated.precision()) == pr);
                const auto& av = std::get<AG::Entries<FloatMP>>(approximate.values());
                const auto& vv = std::get<VG::Entries<FloatMP>>(validated.values());
                ARIADNE_TESTING_PROVE(av.size() == 2u && vv.size() == 2u);
                for (SizeType i = 0; i < 2u; ++i) {
                    const bool positive = maximum ? i == 0u : i == 1u;
                    const auto reference = sigmoid(FloatMPBounds(positive ? 2 : -2, pr));
                    const FloatMP tolerance(pow(Rational(2), Int(-110)), pr);
                    const auto widened = reference + FloatMPBounds(-tolerance, tolerance);
                    const auto ap = av.at(i).second.get(0);
                    const auto va = vv.at(i).second.get(0);
                    ARIADNE_TESTING_PROVE(av.at(i).first == Rational(2 * i));
                    ARIADNE_TESTING_PROVE(vv.at(i).first == av.at(i).first);
                    ARIADNE_TESTING_PROVE(ap.precision() == pr && va.precision() == pr);
                    ARIADNE_TESTING_PROVE(ap.raw() >= widened.lower_raw() && ap.raw() <= widened.upper_raw());
                    ARIADNE_TESTING_PROVE(va.lower_raw() <= reference.upper_raw() && va.upper_raw() >= reference.lower_raw());
                    ARIADNE_TESTING_PROVE(va.lower_raw() >= widened.lower_raw() && va.upper_raw() <= widened.upper_raw());
                }
            }
            ValidatedSTLSampledSignal uncertain(space, pr);
            uncertain.append_native(0, STLMPState<ValidatedTag>{FloatMPBounds(-10, 10, pr)});
            auto shared = atom;
            for (int i = 0; i < 20; ++i) {
                shared = shared || shared;
            }
            const auto exact = smooth_robustness_gradient(shared, uncertain, 0, STLSmoothSemantics(1));
            const auto& entries = std::get<VG::Entries<FloatMP>>(exact.values());
            const auto one = entries.at(0).second.get(0);
            ARIADNE_TESTING_PROVE(one.lower_raw() == FloatMP(1, pr) && one.upper_raw() == FloatMP(1, pr));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)robustness_gradient(atom, a, 2, semantics));
            ARIADNE_TESTING_EXPECT_THROWS(std::domain_error, (void)smooth_robustness_gradient(truth(), v, 2, semantics));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)smooth_robustness_gradient(F(atom, {0, 3}), v, 2, semantics));
        }
    }

    void test_mp_gradient_time_domains() {
        const RealVariable x("x");
        const RealSpace space({x});
        const auto atom = predicate(RealExpression(x) >= 0);
        const auto formula = F(atom, {0, 1});
        const STLSmoothSemantics semantics(1);
        const MultiplePrecision pr(128u);
        using V = FunctionalContinuousTimeSignal<ValidatedTag>;
        using A = FunctionalContinuousTimeSignal<ApproximateTag>;
        using VG = STLRobustnessGradient<ValidatedTag>;
        using AG = STLRobustnessGradient<ApproximateTag>;
        const RationalInterval domain(Rational(0), Rational(2));
        const auto point = [pr](const Rational&) {
            return A::SampleValueType(std::in_place_type<STLMPState<ApproximateTag>>, STLMPState<ApproximateTag>{FloatMPApproximation(1, pr)});
        };
        const auto box = [pr](const Rational&) {
            return V::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>, STLMPState<ValidatedTag>{FloatMPBounds(1, pr)});
        };
        const auto range = [pr](const RationalInterval&) {
            return V::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>, STLMPState<ValidatedTag>{FloatMPBounds(1, pr)});
        };
        const A a(space, domain, pr, point);
        const V v(space, domain, pr, box, range);
        const STLContinuousMonitorOptions grid(Rational(1, 2));
        const auto ag = smooth_robustness_gradient(formula, a, Rational(0), semantics, grid);
        const auto vg = smooth_robustness_gradient(formula, v, RationalInterval(Rational(0), Rational(1)), semantics, grid);
        const auto pg = smooth_robustness_gradient(formula, v, Rational(0), semantics, grid);
        const auto& av = std::get<AG::Entries<FloatMP>>(ag.values());
        const auto& vv = std::get<VG::Entries<FloatMP>>(vg.values());
        const auto& pv = std::get<VG::Entries<FloatMP>>(pg.values());
        ARIADNE_TESTING_PROVE(av.size() == 3u && vv.size() == 3u && pv.size() == 3u);
        const auto third = FloatMPBounds(Rational(1, 3), pr);
        const FloatMP tolerance(pow(Rational(2), Int(-110)), pr);
        const auto widened = third + FloatMPBounds(-tolerance, tolerance);
        for (SizeType i = 0; i < 3u; ++i) {
            const auto ap = av.at(i).second.get(0);
            const auto va = vv.at(i).second.get(0);
            const auto pa = pv.at(i).second.get(0);
            ARIADNE_TESTING_PROVE(av.at(i).first == Rational(Integer(i), Integer(2)));
            ARIADNE_TESTING_PROVE(vv.at(i).first == av.at(i).first && pv.at(i).first == av.at(i).first);
            ARIADNE_TESTING_PROVE(ap.precision() == pr && va.precision() == pr && pa.precision() == pr);
            ARIADNE_TESTING_PROVE(ap.raw() >= widened.lower_raw() && ap.raw() <= widened.upper_raw());
            ARIADNE_TESTING_PROVE(va.lower_raw() <= third.upper_raw() && va.upper_raw() >= third.lower_raw());
            ARIADNE_TESTING_PROVE(va.lower_raw() >= widened.lower_raw() && va.upper_raw() <= widened.upper_raw());
            ARIADNE_TESTING_PROVE(pa.lower_raw() == va.lower_raw() && pa.upper_raw() == va.upper_raw());
        }
        // MP53 remains distinguishable from DP53; the discrete signal uses
        // exactly the same sampled monitoring engine.
        const MultiplePrecision p53(53u);
        using D = FunctionalDiscreteTimeSignal<ValidatedTag>;
        const D discrete(space, Integer(3), 2u, p53, [p53](const Integer&) {
            return D::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>, STLMPState<ValidatedTag>{FloatMPBounds(1, p53)});
        });
        const auto dg = smooth_robustness_gradient(formula, discrete, Rational(3), semantics);
        const auto& dv = std::get<VG::Entries<FloatMP>>(dg.values());
        ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(dg.precision()) == p53);
        ARIADNE_TESTING_PROVE(dv.size() == 2u);
        for (SizeType i = 0; i < 2u; ++i) {
            const auto weight = dv.at(i).second.get(0);
            ARIADNE_TESTING_PROVE(dv.at(i).first == Rational(i));
            ARIADNE_TESTING_PROVE(weight.lower_raw() <= FloatMP(Rational(1, 2), p53) && weight.upper_raw() >= FloatMP(Rational(1, 2), p53));
        }
        const VG empty(pr, VG::Values(std::in_place_type<VG::Entries<FloatMP>>));
        ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(empty.precision()) == pr);
        ARIADNE_TESTING_PROVE(std::get<VG::Entries<FloatMP>>(empty.values()).empty());
        const VG::Entries<FloatMP> wrong_bits{
            {Rational(0), Vector<FloatMPBounds>{FloatMPBounds(1, p53)}}
        };
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)VG(pr, VG::Values(wrong_bits)));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)VG(pr, VG::Values(VG::Entries<FloatDP>{})));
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
    ARIADNE_TESTING_ADD_TEST(Fixture, test_mp_gradients);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_mp_gradient_time_domains);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_overflow_after_aggregation);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
