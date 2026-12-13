/***************************************************************************
 *            stl/gradient.hpp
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

/** @file stl/gradient.hpp
 *  @brief State sensitivities of conventional smooth STL robustness.
 */

#ifndef ARIADNE_STL_GRADIENT_HPP
#define ARIADNE_STL_GRADIENT_HPP

#include <utility>

#include "stl/monitor.hpp"

namespace Ariadne {

// All overloads return sorted (exact relative delay, coordinate vector) pairs.
// The coordinate order is the signal space. Omitted times have zero sensitivity.
// Atomic margins must be differentiable and finite and the objective finite.
// Validated derivatives enclose the same objective as approximate derivatives,
// not derivatives of the nonsmooth standard robustness or of smoothing bounds.

/** @brief Evaluate derivatives of conventional smooth robustness. */
std::vector<std::pair<Rational, Vector<FloatDPApproximation>>> robustness_gradient(
    const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const Rational&,
    const STLSmoothSemantics&);

/** @brief Enclose derivatives of conventional smooth robustness. */
std::vector<std::pair<Rational, Vector<FloatDPBounds>>> robustness_gradient(
    const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&,
    const STLSmoothSemantics&);

/** @brief Evaluate derivatives of conventional smooth robustness on the finite relative-delay grid. */
std::vector<std::pair<Rational, Vector<FloatDPApproximation>>> robustness_gradient(
    const STLFormula&, const ContinuousTimeSignalInterface<ApproximateTag>&, const Rational&,
    const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

/** @brief Enclose derivatives of conventional smooth robustness on the finite relative-delay grid. */
std::vector<std::pair<Rational, Vector<FloatDPBounds>>> robustness_gradient(
    const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const Rational&,
    const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

/** @brief Enclose derivatives of conventional smooth robustness on the finite relative-delay grid uniformly over the start interval. */
std::vector<std::pair<Rational, Vector<FloatDPBounds>>> robustness_gradient(
    const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const RationalInterval&,
    const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

} // namespace Ariadne

#endif // ARIADNE_STL_GRADIENT_HPP
