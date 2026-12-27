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

// Use smooth_robustness_gradient for precision-independent monitoring.
// robustness_gradient is the DP-only compatibility interface and rejects MP.
// All overloads return sorted (exact relative delay, coordinate vector) pairs.
// The coordinate order is the signal space. Omitted times have zero sensitivity.
// Atomic margins must be differentiable and finite and the objective finite.
// Validated derivatives enclose the same objective as approximate derivatives,
// not derivatives of the nonsmooth standard robustness or of smoothing bounds.

/** @brief Precision-bearing state sensitivities at exact relative times.
 *  @details The homogeneous native vector representation and actual MP bit
 *  count are retained, even for an empty result. No precision conversion.
 */
template<class P>
class STLRobustnessGradient {
  public:
    template<class F>
    using Entries = std::vector<std::pair<Rational, Vector<typename STLNumericTraits<P, F>::ScalarType>>>;
    using Values = std::variant<Entries<FloatDP>, Entries<FloatMP>>;

  private:
    STLPrecision _precision;
    Values _values;

  public:
    STLRobustnessGradient(STLPrecision precision, Values values)
        : _precision(precision), _values(std::move(values)) {
        std::visit([&](const auto& data) {
            using V = typename std::decay_t<decltype(data)>::value_type::second_type;
            using X = std::decay_t<decltype(std::declval<const V&>().get(SizeType(0)))>;
            using PR = typename X::PrecisionType;
            const auto* pr = std::get_if<PR>(&_precision);
            if (!pr) {
                throw std::invalid_argument("STL robustness gradient precision mismatch");
            }
            for (const auto& entry: data) {
                const auto& vector = entry.second;
                stl_require_precision(vector.zero_element(), *pr);
                for (SizeType i = 0; i < vector.size(); ++i) {
                    stl_require_precision(vector.get(i), *pr);
                }
            }
        },
                   _values);
    }
    const STLPrecision& precision() const& { return _precision; }
    STLPrecision precision() && { return _precision; }
    const Values& values() const& { return _values; }
    Values values() && { return std::move(_values); }
};

/** @brief Conventional smooth robustness sensitivities at the trace's precision. */
STLRobustnessGradient<ApproximateTag> smooth_robustness_gradient(
    const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const Rational&,
    const STLSmoothSemantics&);

/** @brief Conventional smooth robustness sensitivities at the trace's precision. */
STLRobustnessGradient<ValidatedTag> smooth_robustness_gradient(
    const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&,
    const STLSmoothSemantics&);

/** @brief Conventional smooth robustness sensitivities at the trace's precision. */
STLRobustnessGradient<ApproximateTag> smooth_robustness_gradient(
    const STLFormula&, const ContinuousTimeSignalInterface<ApproximateTag>&, const Rational&,
    const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

/** @brief Conventional smooth robustness sensitivities at the trace's precision. */
STLRobustnessGradient<ValidatedTag> smooth_robustness_gradient(
    const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const Rational&,
    const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

/** @brief Conventional smooth robustness sensitivities at the trace's precision. */
STLRobustnessGradient<ValidatedTag> smooth_robustness_gradient(
    const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const RationalInterval&,
    const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

/** @brief Legacy DP-only derivatives of conventional smooth robustness. */
std::vector<std::pair<Rational, Vector<FloatDPApproximation>>> robustness_gradient(
    const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const Rational&,
    const STLSmoothSemantics&);

/** @brief DP compatibility: enclose derivatives of conventional smooth robustness. */
std::vector<std::pair<Rational, Vector<FloatDPBounds>>> robustness_gradient(
    const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&,
    const STLSmoothSemantics&);

/** @brief DP compatibility: evaluate derivatives of conventional smooth robustness on the finite relative-delay grid. */
std::vector<std::pair<Rational, Vector<FloatDPApproximation>>> robustness_gradient(
    const STLFormula&, const ContinuousTimeSignalInterface<ApproximateTag>&, const Rational&,
    const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

/** @brief DP compatibility: enclose derivatives of conventional smooth robustness on the finite relative-delay grid. */
std::vector<std::pair<Rational, Vector<FloatDPBounds>>> robustness_gradient(
    const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const Rational&,
    const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

/** @brief DP compatibility: enclose derivatives of conventional smooth robustness on the finite relative-delay grid uniformly over the start interval. */
std::vector<std::pair<Rational, Vector<FloatDPBounds>>> robustness_gradient(
    const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const RationalInterval&,
    const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

} // namespace Ariadne

#endif // ARIADNE_STL_GRADIENT_HPP
