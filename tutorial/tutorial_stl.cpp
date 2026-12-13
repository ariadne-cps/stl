/***************************************************************************
 *            tutorial/tutorial_stl.cpp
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

/** @file tutorial/tutorial_stl.cpp
 *  @brief Monitor sampled reach-avoid and continuous-time safety specifications.
 */

#include "ariadne-stl.hpp"

#include <iostream>

using namespace Ariadne;

int main() {
    RealVariable x("x"), y("y");
    const auto safe = predicate(sqr(x - 2) + sqr(y) > Real(Rational(169, 400)));
    const auto goal = predicate(sqr(x - 4) + sqr(y) <= Real(Rational(1, 16)));
    const auto specification = U(safe, goal, {0, 6});

    STLSampledSignal signal(RealSpace({x, y}));
    signal.append(0, {FloatDPApproximation(0, dp), FloatDPApproximation(0, dp)});
    signal.append(1, {FloatDPApproximation(0.8, dp), FloatDPApproximation(0.5, dp)});
    signal.append(2, {FloatDPApproximation(1.5, dp), FloatDPApproximation(0.9, dp)});
    signal.append(3, {FloatDPApproximation(2.3, dp), FloatDPApproximation(0.9, dp)});
    signal.append(4, {FloatDPApproximation(3.1, dp), FloatDPApproximation(0.5, dp)});
    signal.append(5, {FloatDPApproximation(4, dp), FloatDPApproximation(0, dp)});
    signal.append(6, {FloatDPApproximation(4.8, dp), FloatDPApproximation(0, dp)});

    std::cout << specification << '\n';
    std::cout << "Sampled satisfaction: " << satisfies(specification, signal, 0) << '\n';
    std::cout << "Sampled robustness: " << robustness(specification, signal, 0) << '\n';
    const STLSmoothSemantics smooth_semantics(Rational(10));
    std::cout << "Sampled smooth robustness: " << robustness(specification, signal, 0, smooth_semantics) << '\n';
    for (const auto& entry : robustness_gradient(specification, signal, 0, smooth_semantics)) {
        std::cout << "Sensitivity at delay " << entry.first << ": " << entry.second << '\n';
    }
    // A separate exact trajectory x(t)=t on [0,2].
    // The interval callback encloses every state between the endpoints.
    const auto enclosure = [](const Rational& lower, const Rational& upper) {
        const FloatDPBounds bounds(lower, upper, dp);
        return stl_compact_set(FloatDPExactBox{FloatDPExactInterval(bounds.lower_raw(), bounds.upper_raw())});
    };
    const FunctionalContinuousTimeSignal<ValidatedTag> continuous(
        RealSpace({x}), RationalInterval(Rational(0), Rational(2)),
        [enclosure](const Rational& t) { return enclosure(t, t); },
        [enclosure](const RationalInterval& t) { return enclosure(t.lower_bound(), t.upper_bound()); });
    const auto property = G(predicate(RealExpression(x) >= 0), {0, 2});
    const STLContinuousMonitorOptions options(Rational(1, 4));
    const auto verified = satisfies(property, continuous, Rational(0), options);
    std::cout << "Continuous satisfaction: " << verified << '\n';
    std::cout << "Continuous robustness: " << robustness(property, continuous, Rational(0), options) << '\n';
    std::cout << "Smooth grid robustness: " << robustness(property, continuous, Rational(0), smooth_semantics, options) << '\n';
    std::cout << "Smoothing enclosure on grid: " << smooth_robustness_enclosure(property, continuous, Rational(0), smooth_semantics, options) << '\n';
    for (const auto& entry : robustness_gradient(property, continuous, Rational(0), smooth_semantics, options)) {
        std::cout << "Validated grid sensitivity at delay " << entry.first << ": " << entry.second << '\n';
    }
}
