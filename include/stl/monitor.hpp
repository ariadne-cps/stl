/***************************************************************************
 *            stl/monitor.hpp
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

/** @file stl/monitor.hpp
 *  @brief Qualitative and quantitative monitoring of sampled signals.
 */

#ifndef ARIADNE_STL_MONITOR_HPP
#define ARIADNE_STL_MONITOR_HPP

#include <vector>

#include "stl/formula.hpp"
#include "stl/signal.hpp"

namespace Ariadne {

/** @brief Evaluate Boolean satisfaction on approximate sample values (not a proof). */
Bool satisfies(const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const Rational&);
/** @brief Enclose Boolean satisfaction for all admissible sampled signals. */
ValidatedKleenean satisfies(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&);
/** @brief Evaluate the approximate sampled STL robustness. */
FloatDPApproximation robustness(const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const Rational&);
/** @brief Enclose the standard robustness of all admissible sampled signals. */
FloatDPBounds robustness(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&);

/** @brief Evaluate satisfaction at all sample times with sufficient future horizon. */
std::vector<Bool> satisfaction_trace(const STLFormula&, const SampledSignalInterface<ApproximateTag>&);
/** @brief Enclose satisfaction at all sample times with sufficient future horizon. */
std::vector<ValidatedKleenean> satisfaction_trace(const STLFormula&, const SampledSignalInterface<ValidatedTag>&);
/** @brief Evaluate robustness at all sample times with sufficient future horizon. */
std::vector<FloatDPApproximation> robustness_trace(const STLFormula&, const SampledSignalInterface<ApproximateTag>&);
/** @brief Enclose robustness at all sample times with sufficient future horizon. */
std::vector<FloatDPBounds> robustness_trace(const STLFormula&, const SampledSignalInterface<ValidatedTag>&);

} // namespace Ariadne

#endif // ARIADNE_STL_MONITOR_HPP
