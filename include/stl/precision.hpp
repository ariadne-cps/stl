/***************************************************************************
 *            stl/precision.hpp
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

/** @file stl/precision.hpp
 *  @brief Numerical traits and checked precision for STL observations.
 */

#ifndef ARIADNE_STL_PRECISION_HPP
#define ARIADNE_STL_PRECISION_HPP

#include <stdexcept>

#include "numeric/numeric.hpp"

namespace Ariadne {

/** @brief Numerical types selected independently by paradigm and floating type. */
template<class P, class F = FloatDP>
struct STLNumericTraits;

/** @brief Approximate scalar arithmetic at the selected precision. */
template<class F>
struct STLNumericTraits<ApproximateTag, F> {
    using FloatingType = F;
    using PrecisionType = typename F::PrecisionType;
    using ScalarType = Approximation<F>;
};

/** @brief Validated scalar arithmetic at the selected precision. */
template<class F>
struct STLNumericTraits<ValidatedTag, F> {
    using FloatingType = F;
    using PrecisionType = typename F::PrecisionType;
    using ScalarType = Bounds<F>;
};

/** @brief Reject a numerical value whose actual precision differs from the declared one.
 *  @details In MP the bit count is part of the contract, not just the scalar type.
 *  This operation never converts a value.
 */
template<class X>
void stl_require_precision(const X& value, typename X::PrecisionType precision) {
    if (!(value.precision() == precision)) {
        throw std::invalid_argument("STL numerical precision mismatch");
    }
}

} // namespace Ariadne

#endif // ARIADNE_STL_PRECISION_HPP
