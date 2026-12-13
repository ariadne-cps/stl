/***************************************************************************
 *            tests/test_formula.cpp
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

/** @file tests/test_formula.cpp
 *  @brief Semantic and numerical tests of STL formula.
 */

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

#include <stdexcept>
#include <sstream>

using namespace Ariadne;

class Fixture : public Ariadne::Testing::ContextFixture {
  public:
    explicit Fixture(Ariadne::Testing::Context& context) : ContextFixture(context) {}
    void test_constants() {
        ARIADNE_TESTING_PROVE(truth().kind() == STLFormulaKind::TrueConstant);
        ARIADNE_TESTING_PROVE(falsity().kind() == STLFormulaKind::FalseConstant);
        ARIADNE_TESTING_PROVE(identical(negation_normal_form(!truth()), falsity()));
        ARIADNE_TESTING_PROVE(identical(negation_normal_form(!falsity()), truth()));
    }
    void test_operators() {
        RealVariable x("x");
        auto a = predicate(RealExpression(x) > 0);
        auto b = predicate(RealExpression(x) >= 1);
        auto f = G(F(a, {1, 2}), {0, 3}) && U(a, b, {1, 4});
        ARIADNE_TESTING_PROVE(f.horizon() == Rational(5));
        ARIADNE_TESTING_PROVE(f.variables().size() == 1);
        ARIADNE_TESTING_PROVE(identical(G(a, {1, 2}), always(a, {1, 2})));
        ARIADNE_TESTING_PROVE(identical(F(a, {1, 2}), eventually(a, {1, 2})));
        ARIADNE_TESTING_PROVE(identical(U(a, b, {1, 2}), until(a, b, {1, 2})));
        ARIADNE_TESTING_PROVE(identical(R(a, b, {1, 2}), release(a, b, {1, 2})));
        ARIADNE_TESTING_PROVE(identical(implies(a, b), !a || b));
        std::ostringstream out;
        out << f;
        ARIADNE_TESTING_PROVE(!out.str().empty());
    }
    void test_normal_form() {
        RealVariable x("x");
        auto a = predicate(RealExpression(x) > 0);
        auto b = predicate(RealExpression(x) >= 1);
        auto f = negation_normal_form(!U(a, b, {0, 3}));
        auto expected = R(predicate(a.atomic_predicate().complement()), predicate(b.atomic_predicate().complement()), {0, 3});
        ARIADNE_TESTING_PROVE(identical(f, expected));
        ARIADNE_TESTING_PROVE(f.horizon() == Rational(3));
    }
};
int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_formula");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_constants);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_operators);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_normal_form);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
