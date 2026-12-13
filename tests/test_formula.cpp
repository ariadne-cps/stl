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

#include <sstream>
#include <stdexcept>

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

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
    void test_shared_formula_graph() {
        RealVariable x("x");
        const auto atom = predicate(RealExpression(x) >= 0);
        auto f = atom;
        auto equivalent = predicate(RealExpression(x) >= 0);
        auto distinct = predicate(RealExpression(x) > 0);
        // 40 binary levels share the same operand, rather than building
        // a tree of over a trillion distinct occurrences.
        for (int i = 0; i < 40; ++i) {
            f = f || f;
            equivalent = equivalent || equivalent;
            distinct = distinct || distinct;
        }
        f = G(f, {0, 1});
        equivalent = G(equivalent, {0, 1});
        distinct = G(distinct, {0, 1});
        ARIADNE_TESTING_PROVE(f.horizon() == Rational(1));
        ARIADNE_TESTING_PROVE(f.variables().size() == 1);
        ARIADNE_TESTING_PROVE(identical(f, equivalent));
        ARIADNE_TESTING_PROVE(!identical(f, distinct));
        const auto normal = negation_normal_form(!f);
        ARIADNE_TESTING_PROVE(normal.kind() == STLFormulaKind::Eventually);
        auto level = normal.child(0);
        for (int i = 0; i < 40; ++i) {
            ARIADNE_TESTING_PROVE(level.kind() == STLFormulaKind::And);
            ARIADNE_TESTING_PROVE(level.child(0).node_identity() == level.child(1).node_identity());
            // Copy before replacing the owning handle.
            const STLFormula next = level.child(0);
            level = next;
        }
        ARIADNE_TESTING_PROVE(level.atomic_predicate().comparison() == STLComparison::Less);
        const auto mixed = negation_normal_form(atom || !atom);
        ARIADNE_TESTING_PROVE(mixed.child(0).atomic_predicate().comparison() == STLComparison::GreaterEqual);
        ARIADNE_TESTING_PROVE(mixed.child(1).atomic_predicate().comparison() == STLComparison::Less);
        STLSampledSignal signal(RealSpace({x}));
        signal.append(0, {FloatDPApproximation(1, dp)});
        signal.append(1, {FloatDPApproximation(2, dp)});
        ARIADNE_TESTING_PROVE(satisfies(f, signal, 0));
        ARIADNE_TESTING_PROVE(!satisfies(normal, signal, 0));
        ARIADNE_TESTING_PROVE(robustness(f, signal, 0).raw() == 1);
    }
};
int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_formula");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_constants);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_operators);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_normal_form);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_shared_formula_graph);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
