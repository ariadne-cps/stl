/***************************************************************************
 *            tests/test_smooth_monitor.cpp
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

/** @file tests/test_smooth_monitor.cpp
 *  @brief Tests of approximate and validated smooth STL robustness.
 */

#include <cmath>
#include <stdexcept>

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

class Fixture : public Ariadne::Testing::ContextFixture {
  public:
    explicit Fixture(Ariadne::Testing::Context& context) : ContextFixture(context) {}

    void test_paradigms() {
        RealVariable x("x");
        RealSpace sp({x});
        STLSampledSignal a(sp);
        ValidatedSTLSampledSignal v(sp);
        for (int i = 0; i < 3; ++i) {
            a.append(i, {FloatDPApproximation(0, dp)});
            v.append(i, {FloatDPBounds(0, dp)});
        }
        const auto p = predicate(RealExpression(x) >= 0);
        const STLSmoothSemantics options(1);
        const auto f = F(p, {0, 2});
        const auto g = G(p, {0, 2});
        const auto reference = log(FloatDPBounds(3, dp));
        const auto af = robustness(f, a, 0, options);
        const auto ag = robustness(g, a, 0, options);
        ARIADNE_TESTING_PROVE(std::abs(af.raw().get_d() - std::log(3.0)) < 1e-12);
        ARIADNE_TESTING_PROVE(std::abs(ag.raw().get_d() + std::log(3.0)) < 1e-12);
        const auto cf = robustness(f, v, 0, options);
        const auto cg = robustness(g, v, 0, options);
        ARIADNE_TESTING_PROVE(cf.lower_raw().get_d() > 1.09);
        ARIADNE_TESTING_PROVE(cf.upper_raw().get_d() < 1.10);
        ARIADNE_TESTING_PROVE(cf.lower_raw() <= reference.upper_raw());
        ARIADNE_TESTING_PROVE(cf.upper_raw() >= reference.lower_raw());
        ARIADNE_TESTING_PROVE(cg.lower_raw().get_d() > -1.10);
        ARIADNE_TESTING_PROVE(cg.upper_raw().get_d() < -1.09);
        ARIADNE_TESTING_PROVE(cg.lower_raw() <= -reference.lower_raw());
        ARIADNE_TESTING_PROVE(cg.upper_raw() >= -reference.upper_raw());
        const auto vf = smooth_robustness_enclosure(f, v, 0, options);
        const auto vg = smooth_robustness_enclosure(g, v, 0, options);
        // F gives [0, log(3)] and G gives [-log(3), 0], up to outward rounding.
        ARIADNE_TESTING_PROVE(vf.lower_raw() <= 0);
        ARIADNE_TESTING_PROVE(vf.lower_raw().get_d() > -1e-12);
        ARIADNE_TESTING_PROVE(vf.upper_raw() >= reference.lower_raw());
        ARIADNE_TESTING_PROVE(vf.upper_raw().get_d() < 1.10);
        ARIADNE_TESTING_PROVE(vg.lower_raw() <= -reference.lower_raw());
        ARIADNE_TESTING_PROVE(vg.lower_raw().get_d() > -1.10);
        ARIADNE_TESTING_PROVE(vg.upper_raw() >= 0);
        ARIADNE_TESTING_PROVE(vg.upper_raw().get_d() < 1e-12);
        ARIADNE_TESTING_PROVE(robustness_trace(F(p, {0, 1}), a, options).size() == 2);
        ARIADNE_TESTING_PROVE(robustness_trace(F(p, {0, 1}), v, options).size() == 2);
        ARIADNE_TESTING_PROVE(smooth_robustness_enclosure_trace(F(p, {0, 1}), v, options).size() == 2);
    }

    void test_bounds_and_duality() {
        RealVariable x("x");
        RealSpace sp({x});
        STLSampledSignal a(sp);
        ValidatedSTLSampledSignal v(sp);
        for (int i = 0; i < 3; ++i) {
            a.append(i, {FloatDPApproximation(i, dp)});
            v.append(i, {FloatDPBounds(i, dp)});
        }
        const auto safe = predicate(RealExpression(x) < 3);
        const auto goal = predicate(RealExpression(x) >= 1);
        const auto f = U(safe, goal, {1, 2});
        const STLSmoothSemantics options(2);
        const auto hard = robustness(f, a, 0).raw();
        const auto conventional = robustness(f, a, 0, options);
        const auto actual = robustness(f, v, 0, options);
        ARIADNE_TESTING_PROVE(std::abs(actual.lower_raw().get_d() - conventional.raw().get_d()) < 1e-12);
        ARIADNE_TESTING_PROVE(std::abs(actual.upper_raw().get_d() - conventional.raw().get_d()) < 1e-12);
        const auto enclosure = smooth_robustness_enclosure(f, v, 0, options);
        ARIADNE_TESTING_PROVE(enclosure.lower_raw() < hard);
        ARIADNE_TESTING_PROVE(enclosure.upper_raw() > hard);
        ARIADNE_TESTING_PROVE(enclosure.lower_raw() <= conventional.raw());
        ARIADNE_TESTING_PROVE(enclosure.upper_raw() >= conventional.raw());
        const auto dual = R(!safe, !goal, {1, 2});
        ARIADNE_TESTING_PROVE(std::abs(robustness(dual, a, 0, options).raw().get_d() + conventional.raw().get_d()) < 1e-12);
        const auto released = smooth_robustness_enclosure(dual, v, 0, options);
        const auto negated = smooth_robustness_enclosure(!f, v, 0, options);
        ARIADNE_TESTING_PROVE(std::abs(released.lower_raw().get_d() + enclosure.upper_raw().get_d()) < 1e-12);
        ARIADNE_TESTING_PROVE(std::abs(released.upper_raw().get_d() + enclosure.lower_raw().get_d()) < 1e-12);
        ARIADNE_TESTING_PROVE(std::abs(negated.lower_raw().get_d() + enclosure.upper_raw().get_d()) < 1e-12);
        ARIADNE_TESTING_PROVE(std::abs(negated.upper_raw().get_d() + enclosure.lower_raw().get_d()) < 1e-12);
        const auto nested = G(F(goal, {0, 1}), {0, 1}) || (safe && goal);
        const auto nested_hard = robustness(nested, a, 0).raw();
        const auto nested_smooth = robustness(nested, a, 0, options).raw();
        const auto nested_bounds = smooth_robustness_enclosure(nested, v, 0, options);
        ARIADNE_TESTING_PROVE(nested_bounds.lower_raw() <= nested_hard);
        ARIADNE_TESTING_PROVE(nested_bounds.upper_raw() >= nested_hard);
        ARIADNE_TESTING_PROVE(nested_bounds.lower_raw() <= nested_smooth);
        ARIADNE_TESTING_PROVE(nested_bounds.upper_raw() >= nested_smooth);
        const STLSmoothSemantics sharper(100);
        ARIADNE_TESTING_PROVE(std::abs(robustness(f, a, 0, sharper).raw().get_d() - hard.get_d()) < 0.05);
    }

    void test_uncertainty_and_stability() {
        RealVariable x("x");
        RealSpace sp({x});
        ValidatedSTLSampledSignal v(sp);
        v.append(0, {FloatDPBounds(-1, 2, dp)});
        const auto p = predicate(RealExpression(x) >= 0);
        const STLSmoothSemantics options(1);
        const auto enclosed = smooth_robustness_enclosure(p || p, v, 0, options);
        ARIADNE_TESTING_PROVE(enclosed.lower_raw() <= -1);
        ARIADNE_TESTING_PROVE(enclosed.upper_raw().get_d() > 2.69);
        ARIADNE_TESTING_PROVE(enclosed.upper_raw().get_d() < 2.70);
        STLSampledSignal a(sp);
        a.append(0, {FloatDPApproximation(1000, dp)});
        const auto stable = robustness(p || !p, a, 0, STLSmoothSemantics(100));
        ARIADNE_TESTING_PROVE(is_finite(stable.raw()));
        ARIADNE_TESTING_PROVE(stable.raw().get_d() > 999.9);
        a.append(2, {FloatDPApproximation(1000, dp)});
        ARIADNE_TESTING_PROVE(is_inf(robustness(G(p, {1, 1}), a, 0, options).raw()));
        ARIADNE_TESTING_PROVE(robustness(G(p, {1, 1}), a, 0).raw() > 0);
        ARIADNE_TESTING_PROVE(robustness(F(p, {1, 1}), a, 0, options).raw() < 0);
        ARIADNE_TESTING_PROVE(robustness(F(p, {0, 0}), a, 0, options).raw() == 1000);
        ARIADNE_TESTING_PROVE(robustness(truth(), a, 0, options).raw() > 0);
        ARIADNE_TESTING_PROVE(robustness(falsity(), a, 0, options).raw() < 0);
    }

    void test_continuous_grid() {
        RealVariable x("x");
        RealSpace sp({x});
        const RationalInterval domain(Rational(0), Rational(2));
        FunctionalContinuousTimeSignal<ApproximateTag> a(sp, domain,
                                                         [](const Rational&) { return FloatDPApproximationPoint(Vector<FloatDPApproximation>{FloatDPApproximation(1, dp)}); });
        const auto enclosure = []() {
            return stl_compact_set(FloatDPExactBox{FloatDPExactInterval(FloatDP(1, dp), FloatDP(2, dp))});
        };
        FunctionalContinuousTimeSignal<ValidatedTag> v(sp, domain, [enclosure](const Rational&) { return enclosure(); }, [enclosure](const RationalInterval&) { return enclosure(); });
        const auto p = predicate(RealExpression(x) >= 0);
        const auto f = F(p, {0, 1});
        const STLSmoothSemantics options(1);
        const STLContinuousMonitorOptions grid(Rational(1, 2));
        const auto value = robustness(f, a, Rational(0), options, grid);
        ARIADNE_TESTING_PROVE(std::abs(value.raw().get_d() - (1 + std::log(3.0))) < 1e-12);
        const auto actual = robustness(f, v, RationalInterval(Rational(0), Rational(1)), options, grid);
        ARIADNE_TESTING_PROVE(std::abs(actual.lower_raw().get_d() - (1 + std::log(3.0))) < 1e-12);
        ARIADNE_TESTING_PROVE(std::abs(actual.upper_raw().get_d() - (2 + std::log(3.0))) < 1e-12);
        const auto bounds = smooth_robustness_enclosure(f, v, RationalInterval(Rational(0), Rational(1)), options, grid);
        ARIADNE_TESTING_PROVE(bounds.lower_raw() <= 1);
        ARIADNE_TESTING_PROVE(bounds.lower_raw().get_d() > 1 - 1e-12);
        ARIADNE_TESTING_PROVE(bounds.upper_raw().get_d() > 3.09);
        ARIADNE_TESTING_PROVE(bounds.upper_raw().get_d() < 3.10);
        ARIADNE_TESTING_EXPECT_SAME(robustness(f, v, Rational(0), options, grid), actual);
        ARIADNE_TESTING_EXPECT_SAME(smooth_robustness_enclosure(f, v, Rational(0), options, grid), bounds);
        Bool rejected = false;
        try {
            (void)robustness(f, a, Rational(2), options, grid);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            (void)robustness(f, a, Rational(0), options, STLContinuousMonitorOptions(Rational(1), 1));
        } catch (const std::runtime_error&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            (void)STLSmoothSemantics(Rational(0));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
    }
    void test_extreme_scaled_difference() {
        RealVariable x("x");
        RealSpace sp({x});
        const Rational magnitude = pow(Rational(2), Int(1023));
        const STLSmoothSemantics semantics(pow(Rational(2), Int(-1022)));
        STLSampledSignal a(sp);
        ValidatedSTLSampledSignal v(sp);
        a.append(0, {FloatDPApproximation(-magnitude, dp)});
        a.append(1, {FloatDPApproximation(magnitude, dp)});
        v.append(0, {FloatDPBounds(-magnitude, dp)});
        v.append(1, {FloatDPBounds(magnitude, dp)});
        const auto p = predicate(RealExpression(x) >= 0);
        const double expected = 1.0 + std::log1p(std::exp(-4.0)) / 2.0;
        const auto reference = FloatDPBounds(1, dp) + softplus(FloatDPBounds(-4, dp)) / FloatDPBounds(2, dp);
        for (const auto& f: {F(p, {0, 1}), G(p, {0, 1})}) {
            const bool maximum = f.kind() == STLFormulaKind::Eventually;
            const auto value = robustness(f, a, 0, semantics) / FloatDPApproximation(magnitude, dp);
            const auto bounds = robustness(f, v, 0, semantics) / FloatDPBounds(magnitude, dp);
            const auto target = maximum ? reference : -reference;
            const double expected_signed = maximum ? expected : -expected;
            ARIADNE_TESTING_PROVE(std::abs(value.raw().get_d() - expected_signed) < 1e-12);
            ARIADNE_TESTING_PROVE(bounds.lower_raw() <= target.lower_raw());
            ARIADNE_TESTING_PROVE(bounds.upper_raw() >= target.upper_raw());
            ARIADNE_TESTING_PROVE(std::abs(bounds.lower_raw().get_d() - expected_signed) < 1e-12);
            ARIADNE_TESTING_PROVE(std::abs(bounds.upper_raw().get_d() - expected_signed) < 1e-12);
        }
    }
    void test_beta_limits_and_full_trace() {
        const RealVariable x("x");
        ValidatedSTLSampledSignal signal(RealSpace({x}));
        signal.append(0, {FloatDPBounds(1, dp)});
        signal.append(2, {FloatDPBounds(2, dp)});
        const auto formula = predicate(RealExpression(x) >= 0);
        for (const auto& beta: {pow(Rational(2), Int(1024)), pow(Rational(2), Int(-1075))}) {
            const STLSmoothSemantics semantics(beta);
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)robustness(formula, signal, 0, semantics), "outside the positive FloatDP range");
            const MultiplePrecision pr(128u);
            ValidatedSTLSampledSignal mp_signal(RealSpace({x}), pr);
            mp_signal.append_native(0, STLMPState<ValidatedTag>{FloatMPBounds(0, pr)});
            mp_signal.append_native(1, STLMPState<ValidatedTag>{FloatMPBounds(0, pr)});
            const auto result = std::get<FloatMPBounds>(smooth_robustness(F(formula, {0, 1}), mp_signal, 0, semantics));
            const auto reference = log(FloatMPBounds(2, pr)) / FloatMPBounds(beta, pr);
            ARIADNE_TESTING_PROVE(result.precision() == pr);
            ARIADNE_TESTING_PROVE(is_finite(result.lower_raw()) && is_finite(result.upper_raw()));
            ARIADNE_TESTING_PROVE(result.lower_raw() > 0);
            ARIADNE_TESTING_PROVE(result.lower_raw() <= reference.upper_raw() && result.upper_raw() >= reference.lower_raw());
        }
        const auto trace = smooth_robustness_enclosure_trace(formula, signal, STLSmoothSemantics(1));
        ARIADNE_TESTING_PROVE(trace.size() == 2);
        ARIADNE_TESTING_EXPECT_SAME(trace.at(0), FloatDPBounds(1, dp));
        ARIADNE_TESTING_EXPECT_SAME(trace.at(1), FloatDPBounds(2, dp));
        const auto incomplete = smooth_robustness_enclosure(F(formula, {0, 3}), signal, 0, STLSmoothSemantics(1));
        ARIADNE_TESTING_PROVE(incomplete.lower_raw() == -FloatDP::inf(dp));
        ARIADNE_TESTING_PROVE(incomplete.upper_raw() == FloatDP::inf(dp));
    }
    void test_mp_smooth() {
        const RealVariable x("x");
        const RealSpace space({x});
        const auto atom = predicate(RealExpression(x) > 1);
        const auto eventually = F(atom, {0, 1});
        const auto always = G(atom, {0, 1});
        const Rational delta = pow(Rational(2), Int(-80));
        const Rational beta = pow(Rational(2), Int(80));
        const STLSmoothSemantics semantics(beta);
        for (const auto pr: {MultiplePrecision(128u), MultiplePrecision(256u)}) {
            ApproximateSTLSampledSignal a(space, pr);
            ValidatedSTLSampledSignal v(space, pr);
            const Rational above = Rational(1) + delta;
            const Rational below = Rational(1) - delta;
            a.append_native(0, STLMPState<ApproximateTag>{FloatMPApproximation(above, pr)});
            a.append_native(1, STLMPState<ApproximateTag>{FloatMPApproximation(below, pr)});
            v.append_native(0, STLMPState<ValidatedTag>{FloatMPBounds(above, above, pr)});
            v.append_native(1, STLMPState<ValidatedTag>{FloatMPBounds(below, below, pr)});
            const auto am = std::get<FloatMPApproximation>(smooth_robustness(eventually, a, 0, semantics));
            const auto vm = std::get<FloatMPBounds>(smooth_robustness(eventually, v, 0, semantics));
            const auto gm = std::get<FloatMPBounds>(smooth_robustness(always, v, 0, semantics));
            const auto enclosure = std::get<FloatMPBounds>(smooth_robustness_bounds(eventually, v, 0, semantics));
            const auto reference = (FloatMPBounds(1, pr) + softplus(FloatMPBounds(-2, pr))) / FloatMPBounds(beta, pr);
            const FloatMP eps(delta, pr);
            const FloatMP tolerance(pow(Rational(2), Int(-180)), pr);
            ARIADNE_TESTING_PROVE(am.precision() == pr && vm.precision() == pr && enclosure.precision() == pr);
            ARIADNE_TESTING_PROVE(vm.lower_raw() <= reference.upper_raw() && vm.upper_raw() >= reference.lower_raw());
            const auto widened = reference + FloatMPBounds(-tolerance, tolerance);
            ARIADNE_TESTING_PROVE(am.raw() >= widened.lower_raw() && am.raw() <= widened.upper_raw());
            ARIADNE_TESTING_PROVE(gm.lower_raw() <= -reference.lower_raw() && gm.upper_raw() >= -reference.upper_raw());
            ARIADNE_TESTING_PROVE(enclosure.lower_raw() <= eps && enclosure.upper_raw() >= vm.lower_raw());
            const auto missing = std::get<FloatMPBounds>(smooth_robustness(F(atom, {0, 2}), v, 0, semantics));
            ARIADNE_TESTING_PROVE(missing.precision() == pr);
            ARIADNE_TESTING_PROVE(missing.lower_raw() == -FloatMP::inf(pr) && missing.upper_raw() == FloatMP::inf(pr));
            const auto mt = smooth_robustness_trace(eventually, a, semantics);
            const auto bt = smooth_robustness_bounds_trace(eventually, v, semantics);
            ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(mt.precision()) == pr);
            ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(bt.precision()) == pr);
            const auto& mv = std::get<std::vector<FloatMPApproximation>>(mt.values());
            const auto& bv = std::get<std::vector<FloatMPBounds>>(bt.values());
            ARIADNE_TESTING_PROVE(mv.size() == 1u && bv.size() == 1u);
            ARIADNE_TESTING_PROVE(mv.at(0).raw() == am.raw());
            ARIADNE_TESTING_PROVE(bv.at(0).lower_raw() == enclosure.lower_raw() && bv.at(0).upper_raw() == enclosure.upper_raw());
            const ValidatedSTLSampledSignal empty(space, pr);
            const auto et = smooth_robustness_trace(atom, empty, semantics);
            ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(et.precision()) == pr);
            ARIADNE_TESTING_PROVE(std::get<std::vector<FloatMPBounds>>(et.values()).empty());
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)robustness(atom, v, 0, semantics));
        }
        // The continuous validated result describes the finite relative-delay
        // grid, not a certificate for the continuous standard objective.
        const MultiplePrecision pr(53u);
        using V = FunctionalContinuousTimeSignal<ValidatedTag>;
        const RationalInterval domain(Rational(0), Rational(1));
        const auto box = [pr](const Rational&) {
            return V::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>, STLMPState<ValidatedTag>{FloatMPBounds(2, pr)});
        };
        const auto range = [pr](const RationalInterval&) {
            return V::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>, STLMPState<ValidatedTag>{FloatMPBounds(2, pr)});
        };
        const V v(space, domain, pr, box, range);
        const auto value = std::get<FloatMPBounds>(smooth_robustness(eventually, v, Rational(0), STLSmoothSemantics(1), STLContinuousMonitorOptions(Rational(1))));
        const auto reference = FloatMPBounds(1, pr) + log(FloatMPBounds(2, pr));
        ARIADNE_TESTING_PROVE(value.precision() == pr);
        ARIADNE_TESTING_PROVE(value.lower_raw() <= reference.upper_raw() && value.upper_raw() >= reference.lower_raw());
    }

    void test_validated_strict_singleton() {
        const RealVariable x("x");
        ValidatedSTLSampledSignal signal(RealSpace({x}));
        signal.append(0, {FloatDPBounds(0, dp)});
        const auto strict = predicate(RealExpression(x) > 0);
        const STLSmoothSemantics semantics(1);
        ARIADNE_TESTING_EXPECT_SAME(smooth_robustness_enclosure(F(strict, {0, 0}), signal, 0, semantics), FloatDPBounds(0, dp));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(F(strict, {0, 0}), signal, 0)));
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_smooth_monitor");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_paradigms);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_bounds_and_duality);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_uncertainty_and_stability);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_continuous_grid);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_extreme_scaled_difference);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_beta_limits_and_full_trace);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_mp_smooth);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_validated_strict_singleton);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
