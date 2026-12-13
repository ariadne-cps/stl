/***************************************************************************
 *            stl/time_interval.hpp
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

/** @file stl/time_interval.hpp
 *  @brief Exact bounded temporal intervals.
 */

#ifndef ARIADNE_STL_TIME_INTERVAL_HPP
#define ARIADNE_STL_TIME_INTERVAL_HPP

#include <stdexcept>
#include <ostream>

#include "numeric/rational.hpp"

namespace Ariadne {

/** @brief A finite closed interval of nonnegative exact rational delays. */
class STLTimeInterval {
    Rational _lower, _upper;

  public:
    /** @brief Construct [lower, upper]; reject negative, reversed or nonfinite endpoints. */
    STLTimeInterval(Rational lower, Rational upper)
        : _lower(lower), _upper(upper) {
        if (!is_finite(lower) || !is_finite(upper) || lower < 0 || upper < lower) {
            throw std::invalid_argument("Invalid STL time interval");
        }
    }

    /** @brief Return the lower endpoint. */
    const Rational& lower() const { return _lower; }
    /** @brief Return the upper endpoint. */
    const Rational& upper() const { return _upper; }
    /** @brief Return the interval width. */
    Rational width() const { return _upper - _lower; }
    /** @brief Test membership in the closed interval. */
    Bool contains(const Rational& t) const { return _lower <= t && t <= _upper; }
    /** @brief Test equality of endpoints. */
    friend Bool operator==(const STLTimeInterval& a, const STLTimeInterval& b) {
        return a._lower == b._lower && a._upper == b._upper;
    }
    /** @brief Write the closed interval. */
    friend std::ostream& operator<<(std::ostream& os, const STLTimeInterval& i) {
        return os << '[' << i._lower << ',' << i._upper << ']';
    }
};

} // namespace Ariadne

#endif // ARIADNE_STL_TIME_INTERVAL_HPP
