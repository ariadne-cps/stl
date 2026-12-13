/***************************************************************************
 *            tests/test_time_interval.cpp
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

/** @file tests/test_time_interval.cpp
 *  @brief Semantic and numerical tests of STL time_interval.
 */

#include <sstream>
#include <stdexcept>

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

class Fixture : public Ariadne::Testing::ContextFixture {
  public:
    explicit Fixture(Ariadne::Testing::Context& context) : ContextFixture(context) {}
    void test_exact() {
        const STLTimeInterval i(Rational(1, 3), Rational(2, 3));
        ARIADNE_TESTING_PROVE(i.width() == Rational(1, 3));
        ARIADNE_TESTING_PROVE(i.contains(Rational(1, 3)));
        ARIADNE_TESTING_PROVE(i.contains(Rational(2, 3)));
        ARIADNE_TESTING_PROVE(!i.contains(0));
        ARIADNE_TESTING_PROVE(STLTimeInterval(2, 2).contains(2));
    }
    void test_invalid() {
        for (const auto& endpoints: std::vector<std::pair<Rational, Rational>>{
                 {              -1,               0},
                 {               2,               1},
                 {-Rational::inf(),               1},
                 {               0, Rational::inf()},
                 { Rational::nan(),               1},
                 {               0, Rational::nan()}
        }) {
            Bool rejected = false;
            try {
                (void)STLTimeInterval(endpoints.first, endpoints.second);
            } catch (const std::invalid_argument&) {
                rejected = true;
            }
            ARIADNE_TESTING_PROVE(rejected);
        }
    }
};
int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_time_interval");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_exact);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_invalid);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
