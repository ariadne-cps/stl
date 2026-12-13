/***************************************************************************
 *            stl/smooth_monitor.hpp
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

/** @file stl/smooth_monitor.hpp
 *  @brief Smooth quantitative STL semantics in approximate and validated arithmetic.
 */

#ifndef ARIADNE_STL_SMOOTH_MONITOR_HPP
#define ARIADNE_STL_SMOOTH_MONITOR_HPP

#include "stl/monitor.hpp"

namespace Ariadne {

/** @brief Smoothing parameters independent of the computational paradigm. */
class STLSmoothMonitorOptions {
    Rational _beta;

  public:
    /** @brief Construct a finite positive inverse temperature. */
    explicit STLSmoothMonitorOptions(Rational beta = Rational(10));
    /** @brief Return the exact inverse temperature. */
    const Rational& beta() const { return _beta; }
};

/** @brief Evaluate conventional smooth robustness on a finite approximate sampled signal. */
FloatDPApproximation smooth_robustness(const STLFormula&, const SampledSignalInterface<ApproximateTag>&,
                                       const Rational&, const STLSmoothMonitorOptions& = STLSmoothMonitorOptions());
/** @brief Enclose standard and conventional smooth robustness using the lower and upper smooth bounds. */
FloatDPBounds smooth_robustness(const STLFormula&, const SampledSignalInterface<ValidatedTag>&,
                                const Rational&, const STLSmoothMonitorOptions& = STLSmoothMonitorOptions());

/** @brief Evaluate smooth robustness at all sampled times having sufficient future horizon. */
std::vector<FloatDPApproximation> smooth_robustness_trace(const STLFormula&, const SampledSignalInterface<ApproximateTag>&,
                                                         const STLSmoothMonitorOptions& = STLSmoothMonitorOptions());
/** @brief Enclose standard and conventional smooth robustness at all sampled times with sufficient future horizon. */
std::vector<FloatDPBounds> smooth_robustness_trace(const STLFormula&, const SampledSignalInterface<ValidatedTag>&,
                                                  const STLSmoothMonitorOptions& = STLSmoothMonitorOptions());

/** @brief Evaluate the smooth semantics on the finite relative-delay grid of a continuous signal. */
FloatDPApproximation smooth_robustness(const STLFormula&, const ContinuousTimeSignalInterface<ApproximateTag>&,
                                       const Rational&, const STLSmoothMonitorOptions& = STLSmoothMonitorOptions(),
                                       const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Enclose standard and conventional smooth grid robustness, not full continuous-time extrema. */
FloatDPBounds smooth_robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&,
                                const Rational&, const STLSmoothMonitorOptions& = STLSmoothMonitorOptions(),
                                const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Enclose standard and conventional smooth grid robustness uniformly over an interval of start times. */
FloatDPBounds smooth_robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&,
                                const RationalInterval&, const STLSmoothMonitorOptions& = STLSmoothMonitorOptions(),
                                const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

} // namespace Ariadne

#endif // ARIADNE_STL_SMOOTH_MONITOR_HPP
