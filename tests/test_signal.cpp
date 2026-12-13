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

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

#include <stdexcept>
#include <sstream>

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
        try { s.append(Rational(1, 3), {FloatDPApproximation(4, dp)}); }
        catch (const std::invalid_argument&) { rejected = true; }
        ARIADNE_TESTING_PROVE(rejected);
        ARIADNE_TESTING_PROVE(s.size() == 2);
        rejected = false;
        try { (void)s.index(Rational(1, 4)); } catch (const std::invalid_argument&) { rejected = true; }
        ARIADNE_TESTING_PROVE(rejected);
    }
    void test_dimensions() {
        RealVariable x("x"), y("y");
        ValidatedSTLSampledSignal s(RealSpace({x, y}));
        Bool rejected = false;
        try { s.append(0, {FloatDPBounds(1, dp)}); }
        catch (const std::invalid_argument&) { rejected = true; }
        ARIADNE_TESTING_PROVE(rejected);
        ARIADNE_TESTING_PROVE(s.empty());
        s.append(0, {FloatDPBounds(1, 2, dp), FloatDPBounds(3, 4, dp)});
        ARIADNE_TESTING_PROVE(s.dimension() == 2);
    }
};
int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_signal");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_times);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_dimensions);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
