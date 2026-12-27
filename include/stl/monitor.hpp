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
 *  @brief Qualitative and quantitative monitoring of sampled and continuous signals.
 */

#ifndef ARIADNE_STL_MONITOR_HPP
#define ARIADNE_STL_MONITOR_HPP

#include <limits>
#include <vector>

#include "stl/formula.hpp"
#include "stl/semantics.hpp"
#include "stl/signal.hpp"
#include "stl/signal_family.hpp"

namespace Ariadne {

// Public precision-bearing monitoring API: satisfies/satisfaction_trace,
// standard_robustness, smooth_robustness, smooth_robustness_bounds and
// their quantitative trace counterparts. These functions inherit the signal
// precision. The DP-returning robustness, robustness_trace and
// smooth_robustness_enclosure overloads below are compatibility wrappers;
// they reject MP input and do not round MP results to DP.

/** @brief Evaluate Boolean satisfaction on approximate sample values (not a proof). */
Bool satisfies(const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const Rational&);
/** @brief Enclose satisfaction for all admissible sampled signals; missing observations are indeterminate. */
ValidatedKleenean satisfies(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&);
/** @brief DP compatibility: evaluate the approximate sampled STL robustness. */
FloatDPApproximation robustness(const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const Rational&);
/** @brief DP compatibility: enclose standard robustness; missing observations contribute the entire extended-real interval. */
FloatDPBounds robustness(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&);

/** @brief Evaluate satisfaction at all sample times with sufficient future horizon. */
std::vector<Bool> satisfaction_trace(const STLFormula&, const SampledSignalInterface<ApproximateTag>&);
/** @brief Enclose satisfaction at all sample times with sufficient future horizon. */
std::vector<ValidatedKleenean> satisfaction_trace(const STLFormula&, const SampledSignalInterface<ValidatedTag>&);
/** @brief DP compatibility: evaluate robustness at all sample times with sufficient future horizon. */
std::vector<FloatDPApproximation> robustness_trace(const STLFormula&, const SampledSignalInterface<ApproximateTag>&);
/** @brief DP compatibility: enclose robustness at all sample times with sufficient future horizon. */
std::vector<FloatDPBounds> robustness_trace(const STLFormula&, const SampledSignalInterface<ValidatedTag>&);

/** @brief Resolution and work limit for bounded continuous-time monitoring.
 *
 * The step limits the width of relative-time partition cells, not the state
 * uncertainty. Validated results remain rigorous at any positive step.
 * By default no practical evaluation budget is imposed.
 */
class STLContinuousMonitorOptions {
    Rational _maximum_step;
    SizeType _maximum_evaluations;

  public:
    /** @brief Construct options with a positive finite step and positive evaluation budget. */
    explicit STLContinuousMonitorOptions(Rational maximum_step = Rational(1, 10), SizeType maximum_evaluations = std::numeric_limits<SizeType>::max());
    /** @brief Maximum width of a relative-time partition cell. */
    const Rational& maximum_step() const { return _maximum_step; }
    /** @brief Maximum number of recursive evaluation requests, including cache hits. */
    SizeType maximum_evaluations() const { return _maximum_evaluations; }
};

/** @brief Approximate continuous-time satisfaction, estimated using a relative-time grid. */
Bool satisfies(const STLFormula&, const ContinuousTimeSignalInterface<ApproximateTag>&, const Rational&,
               const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Rigorous satisfaction at one instant; unavailable observations are indeterminate. */
ValidatedKleenean satisfies(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const Rational&,
                            const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief DP compatibility: approximate continuous-time robustness, estimated using a relative-time grid. */
FloatDPApproximation robustness(const STLFormula&, const ContinuousTimeSignalInterface<ApproximateTag>&, const Rational&,
                                const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief DP compatibility: rigorous enclosure of continuous-time robustness, allowing incomplete observation horizons. */
FloatDPBounds robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const Rational&,
                         const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

/** @brief Uniform qualitative evidence over all start times and all enclosed trajectories. */
ValidatedKleenean satisfies(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const RationalInterval&,
                            const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief DP compatibility: enclose robustness uniformly over all start times and all enclosed trajectories. */
FloatDPBounds robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const RationalInterval&,
                         const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

/** @brief Quantitative trace result with one native arithmetic representation.
 *  @details The precision descriptor is retained even for an empty result.
 *  Both the vector alternative and all actual MP bit counts must agree with it.
 */
template<class P>
class STLRobustnessTrace {
  public:
    using Values = std::variant<std::vector<typename STLNumericTraits<P, FloatDP>::ScalarType>,
                                std::vector<typename STLNumericTraits<P, FloatMP>::ScalarType>>;

  private:
    STLPrecision _precision;
    Values _values;

  public:
    STLRobustnessTrace(STLPrecision precision, Values values)
        : _precision(precision), _values(std::move(values)) {
        std::visit([&](const auto& data) {
            using X = typename std::decay_t<decltype(data)>::value_type;
            using PR = typename X::PrecisionType;
            const auto* pr = std::get_if<PR>(&_precision);
            if (!pr) {
                throw std::invalid_argument("STL robustness trace precision mismatch");
            }
            for (const auto& value: data) {
                stl_require_precision(value, *pr);
            }
        },
                   _values);
    }
    const STLPrecision& precision() const& { return _precision; }
    STLPrecision precision() && { return _precision; }
    const Values& values() const& { return _values; }
    Values values() && { return std::move(_values); }
};

/** @brief Standard robustness retaining the sampled trace's original arithmetic. */
STLObservation<ApproximateTag> standard_robustness(const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const Rational&);
/** @brief Standard validated robustness at the sampled trace's precision. */
STLObservation<ValidatedTag> standard_robustness(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&);
/** @brief Standard approximate continuous robustness on the relative-time grid. */
STLObservation<ApproximateTag> standard_robustness(const STLFormula&, const ContinuousTimeSignalInterface<ApproximateTag>&, const Rational&,
                                                   const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Standard validated continuous robustness including interior time cells. */
STLObservation<ValidatedTag> standard_robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const Rational&,
                                                 const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Uniform standard robustness over all start times and admissible trajectories. */
STLObservation<ValidatedTag> standard_robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const RationalInterval&,
                                                 const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Standard approximate robustness at every sample with sufficient future horizon. */
STLRobustnessTrace<ApproximateTag> standard_robustness_trace(const STLFormula&, const SampledSignalInterface<ApproximateTag>&);
/** @brief Standard validated robustness at every sample with sufficient future horizon. */
STLRobustnessTrace<ValidatedTag> standard_robustness_trace(const STLFormula&, const SampledSignalInterface<ValidatedTag>&);

/** @brief Conventional smooth robustness at the trace's precision. */
STLObservation<ApproximateTag> smooth_robustness(const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const Rational&,
                                                 const STLSmoothSemantics& = STLSmoothSemantics());
/** @brief Conventional smooth robustness at the trace's precision. */
STLObservation<ValidatedTag> smooth_robustness(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&,
                                               const STLSmoothSemantics& = STLSmoothSemantics());
/** @brief Enclose standard and conventional smooth robustness of the evaluated grid, including smoothing bias. */
STLObservation<ValidatedTag> smooth_robustness_bounds(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&,
                                                      const STLSmoothSemantics& = STLSmoothSemantics());
/** @brief Conventional smooth robustness at the trace's precision. */
STLObservation<ApproximateTag> smooth_robustness(const STLFormula&, const ContinuousTimeSignalInterface<ApproximateTag>&, const Rational&,
                                                 const STLSmoothSemantics& = STLSmoothSemantics(),
                                                 const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Conventional smooth robustness at the trace's precision. */
STLObservation<ValidatedTag> smooth_robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const Rational&,
                                               const STLSmoothSemantics& = STLSmoothSemantics(),
                                               const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Enclose standard and conventional smooth robustness of the evaluated grid, including smoothing bias. */
STLObservation<ValidatedTag> smooth_robustness_bounds(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const Rational&,
                                                      const STLSmoothSemantics& = STLSmoothSemantics(),
                                                      const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Conventional smooth robustness at the trace's precision. */
STLObservation<ValidatedTag> smooth_robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const RationalInterval&,
                                               const STLSmoothSemantics& = STLSmoothSemantics(),
                                               const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Enclose standard and conventional smooth robustness of the evaluated grid, including smoothing bias. */
STLObservation<ValidatedTag> smooth_robustness_bounds(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const RationalInterval&,
                                                      const STLSmoothSemantics& = STLSmoothSemantics(),
                                                      const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Conventional smooth robustness trace retaining the input precision. */
STLRobustnessTrace<ApproximateTag> smooth_robustness_trace(const STLFormula&, const SampledSignalInterface<ApproximateTag>&,
                                                           const STLSmoothSemantics& = STLSmoothSemantics());
/** @brief Conventional smooth robustness trace retaining the input precision. */
STLRobustnessTrace<ValidatedTag> smooth_robustness_trace(const STLFormula&, const SampledSignalInterface<ValidatedTag>&,
                                                         const STLSmoothSemantics& = STLSmoothSemantics());
/** @brief Bias-inclusive robustness enclosures retaining the input precision. */
STLRobustnessTrace<ValidatedTag> smooth_robustness_bounds_trace(const STLFormula&, const SampledSignalInterface<ValidatedTag>&,
                                                                const STLSmoothSemantics& = STLSmoothSemantics());

/** @brief Work limits for quantified monitoring of a physical signal family.
 *  @details The witness budget is shared across initial and refined
 *  candidates. Depth zero checks only the initial candidates.
 *  Defaults impose no practical work limits. Explicit finite limits are
 *  advisable when candidate refinement or enumeration may not terminate.
 */
struct STLSignalFamilyMonitorOptions {
    SizeType maximum_cover_signals = std::numeric_limits<SizeType>::max();
    SizeType maximum_witness_candidates = std::numeric_limits<SizeType>::max();
    SizeType maximum_refinement_depth = std::numeric_limits<SizeType>::max();
};

/** @brief Find a certified nonempty candidate whose signals all satisfy the formula.
 *  @details A null handle proves nothing about absence. The returned candidate
 *  retains its provider identity and can be used to recover numerical provenance.
 */
SampledSignalFamilyInterface::WitnessHandle find_signal_witness(
    const STLFormula&, const SampledSignalFamilyInterface&, const Rational&,
    const STLSignalFamilyMonitorOptions& = {});
/** @brief Search for a certified integer-step witness candidate. */
DiscreteTimeSignalFamilyInterface::WitnessHandle find_signal_witness(
    const STLFormula&, const DiscreteTimeSignalFamilyInterface&, const Rational&,
    const STLSignalFamilyMonitorOptions& = {});
/** @brief Search for a certified continuous-time witness candidate. */
ContinuousTimeSignalFamilyInterface::WitnessHandle find_signal_witness(
    const STLFormula&, const ContinuousTimeSignalFamilyInterface&, const Rational&,
    const STLSignalFamilyMonitorOptions& = {},
    const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

/** @brief Existential satisfaction: a certified witness proves truth, a complete refuting cover proves falsity. */
ValidatedKleenean exists(const STLFormula&, const SampledSignalFamilyInterface&, const Rational&,
                         const STLSignalFamilyMonitorOptions& = {});
/** @brief Universal satisfaction, the logical dual of existential negation. */
ValidatedKleenean all(const STLFormula&, const SampledSignalFamilyInterface&, const Rational&,
                      const STLSignalFamilyMonitorOptions& = {});
/** @brief Existential satisfaction over an integer-step signal family. */
ValidatedKleenean exists(const STLFormula&, const DiscreteTimeSignalFamilyInterface&, const Rational&,
                         const STLSignalFamilyMonitorOptions& = {});
/** @brief Universal satisfaction over an integer-step signal family. */
ValidatedKleenean all(const STLFormula&, const DiscreteTimeSignalFamilyInterface&, const Rational&,
                      const STLSignalFamilyMonitorOptions& = {});
/** @brief Existential satisfaction over continuous physical-time signals. */
ValidatedKleenean exists(const STLFormula&, const ContinuousTimeSignalFamilyInterface&, const Rational&,
                         const STLSignalFamilyMonitorOptions& = {},
                         const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief Universal satisfaction over continuous physical-time signals. */
ValidatedKleenean all(const STLFormula&, const ContinuousTimeSignalFamilyInterface&, const Rational&,
                      const STLSignalFamilyMonitorOptions& = {},
                      const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());

/** @brief Universal path quantifier for sampled signal families. */
inline ValidatedKleenean A(const STLFormula& f, const SampledSignalFamilyInterface& family, const Rational& t,
                           const STLSignalFamilyMonitorOptions& options = {}) {
    return all(f, family, t, options);
}
/** @brief Existential path quantifier for sampled signal families. */
inline ValidatedKleenean E(const STLFormula& f, const SampledSignalFamilyInterface& family, const Rational& t,
                           const STLSignalFamilyMonitorOptions& options = {}) {
    return exists(f, family, t, options);
}
/** @brief Universal path quantifier for integer-step signal families. */
inline ValidatedKleenean A(const STLFormula& f, const DiscreteTimeSignalFamilyInterface& family, const Rational& t,
                           const STLSignalFamilyMonitorOptions& options = {}) {
    return all(f, family, t, options);
}
/** @brief Existential path quantifier for integer-step signal families. */
inline ValidatedKleenean E(const STLFormula& f, const DiscreteTimeSignalFamilyInterface& family, const Rational& t,
                           const STLSignalFamilyMonitorOptions& options = {}) {
    return exists(f, family, t, options);
}
/** @brief Universal path quantifier for continuous-time signal families. */
inline ValidatedKleenean A(const STLFormula& f, const ContinuousTimeSignalFamilyInterface& family, const Rational& t,
                           const STLSignalFamilyMonitorOptions& options = {},
                           const STLContinuousMonitorOptions& continuous = STLContinuousMonitorOptions()) {
    return all(f, family, t, options, continuous);
}
/** @brief Existential path quantifier for continuous-time signal families. */
inline ValidatedKleenean E(const STLFormula& f, const ContinuousTimeSignalFamilyInterface& family, const Rational& t,
                           const STLSignalFamilyMonitorOptions& options = {},
                           const STLContinuousMonitorOptions& continuous = STLContinuousMonitorOptions()) {
    return exists(f, family, t, options, continuous);
}

// DP-only compatibility overloads with explicit quantitative semantics.
// New precision-independent callers should use standard_robustness,
// smooth_robustness and the corresponding precision-bearing trace functions.
/** @brief DP compatibility: evaluate standard robustness with explicit semantics. */
FloatDPApproximation robustness(const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const Rational&,
                                const STLStandardSemantics&);
/** @brief DP compatibility: evaluate or enclose conventional smooth robustness. */
FloatDPApproximation robustness(const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const Rational&,
                                const STLSmoothSemantics&);
/** @brief DP compatibility: evaluate standard robustness with explicit semantics. */
FloatDPApproximation robustness(const STLFormula&, const ContinuousTimeSignalInterface<ApproximateTag>&, const Rational&,
                                const STLStandardSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief DP compatibility: evaluate or enclose conventional smooth robustness on the finite relative-delay grid. */
FloatDPApproximation robustness(const STLFormula&, const ContinuousTimeSignalInterface<ApproximateTag>&, const Rational&,
                                const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief DP compatibility: evaluate standard robustness with explicit semantics. */
FloatDPBounds robustness(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&,
                         const STLStandardSemantics&);
/** @brief DP compatibility: evaluate or enclose conventional smooth robustness. */
FloatDPBounds robustness(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&,
                         const STLSmoothSemantics&);
/** @brief DP compatibility: enclose both standard and smooth robustness, including smoothing bias. */
FloatDPBounds smooth_robustness_enclosure(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const Rational&,
                                          const STLSmoothSemantics& = STLSmoothSemantics());
/** @brief DP compatibility: evaluate standard robustness with explicit semantics. */
FloatDPBounds robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const Rational&,
                         const STLStandardSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief DP compatibility: evaluate or enclose conventional smooth robustness on the finite relative-delay grid. */
FloatDPBounds robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const Rational&,
                         const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief DP compatibility: enclose both standard and smooth robustness of the finite grid, including smoothing bias. */
FloatDPBounds smooth_robustness_enclosure(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const Rational&,
                                          const STLSmoothSemantics& = STLSmoothSemantics(), const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief DP compatibility: evaluate standard robustness with explicit semantics. */
FloatDPBounds robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const RationalInterval&,
                         const STLStandardSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief DP compatibility: evaluate or enclose conventional smooth robustness on the finite relative-delay grid. */
FloatDPBounds robustness(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const RationalInterval&,
                         const STLSmoothSemantics&, const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief DP compatibility: enclose both standard and smooth robustness of the finite grid, including smoothing bias. */
FloatDPBounds smooth_robustness_enclosure(const STLFormula&, const ContinuousTimeSignalInterface<ValidatedTag>&, const RationalInterval&,
                                          const STLSmoothSemantics& = STLSmoothSemantics(), const STLContinuousMonitorOptions& = STLContinuousMonitorOptions());
/** @brief DP compatibility: evaluate a sampled robustness trace with explicit quantitative semantics. */
std::vector<FloatDPApproximation> robustness_trace(const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const STLStandardSemantics&);
/** @brief DP compatibility: evaluate a sampled robustness trace with explicit quantitative semantics. */
std::vector<FloatDPApproximation> robustness_trace(const STLFormula&, const SampledSignalInterface<ApproximateTag>&, const STLSmoothSemantics&);
/** @brief DP compatibility: evaluate a sampled robustness trace with explicit quantitative semantics. */
std::vector<FloatDPBounds> robustness_trace(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const STLStandardSemantics&);
/** @brief DP compatibility: evaluate a sampled robustness trace with explicit quantitative semantics. */
std::vector<FloatDPBounds> robustness_trace(const STLFormula&, const SampledSignalInterface<ValidatedTag>&, const STLSmoothSemantics&);
/** @brief DP compatibility: enclose standard and smooth robustness of each complete sampled window. */
std::vector<FloatDPBounds> smooth_robustness_enclosure_trace(const STLFormula&, const SampledSignalInterface<ValidatedTag>&,
                                                             const STLSmoothSemantics& = STLSmoothSemantics());

} // namespace Ariadne

#endif // ARIADNE_STL_MONITOR_HPP
