/***************************************************************************
 *            stl/semantics.hpp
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

/** @file stl/semantics.hpp
 *  @brief Mathematical choices for STL quantitative semantics.
 */

#ifndef ARIADNE_STL_SEMANTICS_HPP
#define ARIADNE_STL_SEMANTICS_HPP

#include "numeric/rational.hpp"

namespace Ariadne {

/** @brief Standard min/max quantitative STL semantics. */
struct STLStandardSemantics {};

/** @brief Conventional log-sum-exp quantitative STL semantics.
 *
 * The same mathematical objective is used in approximate and validated
 * arithmetic. For continuous signals the temporal objective is on a finite
 * relative-delay grid selected separately by the monitoring options.
 */
class STLSmoothSemantics {
    Rational _beta;

  public:
    /** @brief Construct an exact finite positive inverse temperature; representability is checked at the trace's precision when monitoring. */
    explicit STLSmoothSemantics(Rational beta = Rational(10));
    /** @brief Return the exact inverse temperature. */
    const Rational& beta() const { return _beta; }
};

} // namespace Ariadne

#endif // ARIADNE_STL_SEMANTICS_HPP
