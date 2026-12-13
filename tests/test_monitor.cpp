/***************************************************************************
 *            tests/test_monitor.cpp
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

/** @file tests/test_monitor.cpp
 *  @brief Semantic and numerical tests of STL monitor.
 */

#include <sstream>
#include <stdexcept>

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

class Fixture : public Ariadne::Testing::ContextFixture {
  public:
    explicit Fixture(Ariadne::Testing::Context& context) : ContextFixture(context) {}
    void test_empty_and_singleton() {
        RealVariable x("x");
        RealSpace sp({x});
        STLSampledSignal s(sp);
        ValidatedSTLSampledSignal v(sp);
        auto p = predicate(RealExpression(x) >= 0);
        auto f = G(p, {0, 0});
        ARIADNE_TESTING_PROVE(satisfaction_trace(f, s).empty());
        ARIADNE_TESTING_PROVE(robustness_trace(f, s).empty());
        ARIADNE_TESTING_PROVE(satisfaction_trace(f, v).empty());
        ARIADNE_TESTING_PROVE(robustness_trace(f, v).empty());
        Bool rejected = false;
        try {
            (void)satisfies(f, s, 0);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        s.append(0, {FloatDPApproximation(1, dp)});
        v.append(0, {FloatDPBounds(1, dp)});
        ARIADNE_TESTING_PROVE(satisfies(f, s, 0));
        ARIADNE_TESTING_PROVE(definitely(satisfies(f, v, 0)));
        ARIADNE_TESTING_PROVE(satisfies(U(p, p, {0, 0}), s, 0));
        ARIADNE_TESTING_PROVE(satisfaction_trace(f, s).size() == 1);
        ARIADNE_TESTING_PROVE(robustness_trace(f, v).size() == 1);
    }
    void test_classical() {
        RealVariable x("x");
        STLSampledSignal s(RealSpace({x}));
        for (int i = 0; i < 4; ++i) {
            s.append(i, {FloatDPApproximation(i - 1, dp)});
        }
        auto p = predicate(RealExpression(x) >= 0);
        auto strict = predicate(RealExpression(x) > 0);
        ARIADNE_TESTING_PROVE(!satisfies(G(p, {0, 3}), s, 0));
        ARIADNE_TESTING_PROVE(satisfies(F(strict, {0, 3}), s, 0));
        ARIADNE_TESTING_PROVE(robustness(G(p, {0, 3}), s, 0).raw() == -1);
        ARIADNE_TESTING_PROVE(robustness(F(p, {0, 3}), s, 0).raw() == 2);
        ARIADNE_TESTING_PROVE(satisfies(p, s, 1));
        ARIADNE_TESTING_PROVE(!satisfies(strict, s, 1));
        ARIADNE_TESTING_PROVE(satisfies(truth(), s, 0));
        ARIADNE_TESTING_PROVE(!satisfies(falsity(), s, 0));
        ARIADNE_TESTING_PROVE(is_inf(robustness(truth(), s, 0).raw()));
        ARIADNE_TESTING_PROVE(is_inf(robustness(falsity(), s, 0).raw()));
        ARIADNE_TESTING_PROVE(!satisfies(!p, s, 1));
        ARIADNE_TESTING_PROVE(satisfies(p || !p, s, 1));
        ARIADNE_TESTING_PROVE(!satisfies(p && !p, s, 1));
        ARIADNE_TESTING_PROVE(satisfies(G(F(p, {0, 1}), {0, 2}), s, 0));
        ARIADNE_TESTING_PROVE(robustness(G(F(p, {0, 1}), {0, 2}), s, 0).raw() == 0);
        ARIADNE_TESTING_PROVE(robustness_trace(F(p, {0, 2}), s).size() == 2);
    }
    void test_until() {
        RealVariable x("x"), y("y");
        STLSampledSignal s(RealSpace({x, y}));
        s.append(0, {FloatDPApproximation(2, dp), FloatDPApproximation(-2, dp)});
        s.append(1, {FloatDPApproximation(1, dp), FloatDPApproximation(3, dp)});
        s.append(2, {FloatDPApproximation(-1, dp), FloatDPApproximation(4, dp)});
        auto safe = predicate(RealExpression(x) > 0);
        auto goal = predicate(RealExpression(y) >= 0);
        auto f = U(safe, goal, {0, 2});
        ARIADNE_TESTING_PROVE(satisfies(f, s, 0));
        ARIADNE_TESTING_PROVE(robustness(f, s, 0).raw() == 1);
        ARIADNE_TESTING_PROVE(!satisfies(U(safe, goal, {2, 2}), s, 0));
        ARIADNE_TESTING_PROVE(robustness(U(safe, goal, {2, 2}), s, 0).raw() == -1);
        ARIADNE_TESTING_PROVE(!satisfies(U(safe, falsity(), {0, 2}), s, 0));
        ARIADNE_TESTING_PROVE(satisfies(R(!safe, !goal, {0, 2}), s, 0) == !satisfies(f, s, 0));
        ARIADNE_TESTING_PROVE(robustness(R(!safe, !goal, {0, 2}), s, 0).raw() == -1);
        ARIADNE_TESTING_PROVE(robustness(negation_normal_form(!f), s, 0).raw() == -1);
    }
    void test_irregular_and_incomplete() {
        RealVariable x("x");
        STLSampledSignal s(RealSpace({x}));
        s.append(0, {FloatDPApproximation(-1, dp)});
        s.append(Rational(1, 3), {FloatDPApproximation(2, dp)});
        s.append(2, {FloatDPApproximation(-1, dp)});
        auto p = predicate(RealExpression(x) > 0);
        ARIADNE_TESTING_PROVE(satisfies(F(p, {Rational(1, 3), Rational(1, 3)}), s, 0));
        ARIADNE_TESTING_PROVE(!satisfies(F(p, {1, 1}), s, 0));
        ARIADNE_TESTING_PROVE(satisfies(G(p, {1, 1}), s, 0));
        Bool rejected = false;
        try {
            (void)robustness(F(p, {0, 3}), s, 0);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            (void)satisfies(p, s, 1);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
    }
    void test_validated() {
        RealVariable x("x");
        ValidatedSTLSampledSignal s(RealSpace({x}));
        s.append(0, {FloatDPBounds(-1, 2, dp)});
        s.append(1, {FloatDPBounds(2, 3, dp)});
        s.append(2, {FloatDPBounds(0, dp)});
        auto strict = predicate(RealExpression(x) > 0);
        auto nonstrict = predicate(RealExpression(x) >= 0);
        const auto r = robustness(G(strict, {0, 2}), s, 0);
        ARIADNE_TESTING_EXPECT_SAME(r, FloatDPBounds(-1, 0, dp));
        ARIADNE_TESTING_EXPECT_SAME(robustness(G(strict, {0, 2}), s, 0, STLStandardSemantics()), r);
        ARIADNE_TESTING_PROVE(robustness_trace(nonstrict, s, STLStandardSemantics()).size() == 3);
        ARIADNE_TESTING_PROVE(!possibly(satisfies(G(strict, {0, 2}), s, 0)));
        ARIADNE_TESTING_PROVE(definitely(satisfies(F(strict, {0, 2}), s, 0)));
        ARIADNE_TESTING_PROVE(!definitely(satisfies(strict, s, 0)) && possibly(satisfies(strict, s, 0)));
        ARIADNE_TESTING_PROVE(definitely(satisfies(nonstrict, s, 2)));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(strict, s, 2)));
        ARIADNE_TESTING_EXPECT_SAME(robustness(F(strict, {0, 2}), s, 0), FloatDPBounds(2, 3, dp));
        ARIADNE_TESTING_PROVE(satisfaction_trace(nonstrict, s).size() == 3);
    }
};
int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_monitor");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_classical);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_empty_and_singleton);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_until);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_irregular_and_incomplete);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_validated);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
