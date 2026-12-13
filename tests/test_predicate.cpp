/***************************************************************************
 *            tests/test_predicate.cpp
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

/** @file tests/test_predicate.cpp
 *  @brief Semantic and numerical tests of STL predicate.
 */

#include <sstream>
#include <stdexcept>

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

class Fixture : public Ariadne::Testing::ContextFixture {
  public:
    explicit Fixture(Ariadne::Testing::Context& context) : ContextFixture(context) {}
    void test_symbolic() {
        RealVariable x("x"), y("y");
        auto p = STLAtomicPredicate(RealExpression(x) + 2 * y <= 5);
        auto f = p.margin(RealSpace({y, x}));
        ARIADNE_TESTING_PROVE(p.comparison() == STLComparison::LessEqual);
        ARIADNE_TESTING_PROVE(p.variables().size() == 2);
        ARIADNE_TESTING_EXPECT_SAME(f(Vector<FloatDPBounds>{FloatDPBounds(1, dp), FloatDPBounds(2, dp)}), FloatDPBounds(1, dp));
        ARIADNE_TESTING_PROVE(identical(p, p.complement().complement()));
    }
    void test_functional() {
        RealVariable x("x");
        RealSpace sp({x});
        auto f = make_function(sp, RealExpression(x));
        STLAtomicPredicate p(f, STLComparison::Less);
        ARIADNE_TESTING_PROVE(!p.is_symbolic());
        ARIADNE_TESTING_EXPECT_SAME(p.margin(sp)(Vector<FloatDPBounds>{FloatDPBounds(3, dp)}), FloatDPBounds(-3, dp));
        Bool rejected = false;
        try {
            (void)p.margin(RealSpace());
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
    }
    void test_positional_representation() {
        const RealVariable x("x");
        const RealSpace space({x});
        const auto function = make_function(space, RealExpression(x));
        const STLAtomicPredicate predicate(function, STLComparison::Less);

        ARIADNE_TESTING_PROVE(predicate.variables().empty());
        ARIADNE_TESTING_PROVE(identical(predicate.complement(), STLAtomicPredicate(function, STLComparison::GreaterEqual)));
        ARIADNE_TESTING_PROVE(identical(predicate, STLAtomicPredicate(function, STLComparison::Less)));
        ARIADNE_TESTING_PROVE(!identical(predicate, STLAtomicPredicate(make_function(space, RealExpression(x) + 1), STLComparison::Less)));
        ARIADNE_TESTING_PROVE(!identical(predicate, STLAtomicPredicate(RealExpression(x), STLComparison::Less)));

        std::ostringstream printed, expected;
        printed << predicate;
        expected << '(' << function << " < 0)";
        ARIADNE_TESTING_PROVE(printed.str() == expected.str());
    }
    void test_invalid_inputs() {
        const RealVariable x("x"), y("y");
        const RealExpression expression(x);
        const auto compound = (expression > 0) && (expression < 1);
        const STLAtomicPredicate atom(expression, STLComparison::Greater);
        const auto function = make_function(RealSpace({x}), expression);
        const auto unknown_comparison = static_cast<STLComparison>(-1);

        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)STLAtomicPredicate(compound), "single real inequality");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)STLAtomicPredicate(expression, unknown_comparison), "Unknown STL comparison");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)STLAtomicPredicate(function, unknown_comparison), "Unknown STL comparison");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)atom.margin(RealSpace({y})), "variable missing from signal space");
    }
};
int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_predicate");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_symbolic);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_functional);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_positional_representation);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_invalid_inputs);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
