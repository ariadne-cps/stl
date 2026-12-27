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
#include <type_traits>
#include <variant>

#include "numeric/numeric.hpp"

namespace Ariadne {

/** @brief Runtime arithmetic selection, retaining the actual MP bit count. */
using STLPrecision = std::variant<DoublePrecision, MultiplePrecision>;

/** @brief Require identical arithmetic, including the actual MP bit count.
 *  @details DP53 and MP53 are distinct. No implicit conversion is performed.
 */
inline void stl_require_same_precision(const STLPrecision& actual, const STLPrecision& expected) {
    if (actual.index() != expected.index()) {
        throw std::invalid_argument("STL numerical precision mismatch");
    }
    if (const auto* pr = std::get_if<MultiplePrecision>(&actual)) {
        if (!(*pr == std::get<MultiplePrecision>(expected))) {
            throw std::invalid_argument("STL numerical precision mismatch");
        }
    }
}

/** @brief Reject use of a legacy DP-only interface for an MP computation. */
inline void stl_require_dp(const STLPrecision& precision) {
    if (!std::holds_alternative<DoublePrecision>(precision)) {
        throw std::invalid_argument("STL operation requires the DP compatibility interface");
    }
}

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

/** @brief Native scalar observation with the concrete evidence retained by value.
 *  @details The paradigm is public; the floating type is selected at runtime.
 *  Extraction with std::get never rounds or changes the stored evidence.
 */
template<class P>
using STLObservation = std::variant<typename STLNumericTraits<P, FloatDP>::ScalarType,
                                    typename STLNumericTraits<P, FloatMP>::ScalarType>;

/** @brief Query the concrete arithmetic and bit count of a scalar observation.
 *  @details The descriptor is obtained from the stored evidence, not from
 *  a requested extraction precision. This operation never converts a value.
 */
template<class... X>
STLPrecision stl_observation_precision(const std::variant<X...>& observation) {
    return std::visit([](const auto& value) -> STLPrecision { return value.precision(); }, observation);
}

/** @brief Check both the floating type and actual precision of a native observation. */
template<class... X>
void stl_require_observation_precision(const std::variant<X...>& observation, const STLPrecision& precision) {
    std::visit([&](const auto& value) {
        using PR = typename std::decay_t<decltype(value)>::PrecisionType;
        const auto* expected = std::get_if<PR>(&precision);
        if (!expected) {
            throw std::invalid_argument("STL numerical precision mismatch");
        }
        stl_require_precision(value, *expected);
    },
               observation);
}

/** @brief Shared precision metadata for the public signal interfaces. */
class STLSignalPrecision {
    STLPrecision _precision;

  protected:
    explicit STLSignalPrecision(STLPrecision precision = dp) : _precision(precision) {}

  public:
    using PrecisionType = STLPrecision;
    /** @brief Arithmetic of this signal, even before any observations exist. */
    const STLPrecision& precision() const { return _precision; }
};

} // namespace Ariadne

#endif // ARIADNE_STL_PRECISION_HPP
