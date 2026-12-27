/***************************************************************************
 *            stl/signal.hpp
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

/** @file stl/signal.hpp
 *  @brief Signal interfaces for approximate and validated monitoring.
 */

#ifndef ARIADNE_STL_SIGNAL_HPP
#define ARIADNE_STL_SIGNAL_HPP

#include <functional>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "function/function.hpp"
#include "geometry/box.hpp"
#include "geometry/point.hpp"
#include "geometry/set.hpp"
#include "interval/interval.hpp"
#include "stl/precision.hpp"
#include "symbolic/space.hpp"

namespace Ariadne {

/** @brief Value and scalar observation types for each computational paradigm. */
template<class P>
struct STLSignalTraits;

/** @brief Approximate signals represent one numerical trajectory. */
template<>
struct STLSignalTraits<ApproximateTag> : STLNumericTraits<ApproximateTag> {
    using ValueType = FloatDPApproximationPoint;
};

/** @brief Validated signals enclose a nonempty family of trajectories. */
template<>
struct STLSignalTraits<ValidatedTag> : STLNumericTraits<ValidatedTag> {
    using ValueType = ValidatedEuclideanCompactSet;
};

/** @brief Native signal state: existing DP geometry or a numerical MP state enclosure.
 *  @details The MP vector stores a point for ApproximateTag and an interval box
 *  for ValidatedTag. Correlated producers may instead override the observation
 *  oracle without exposing a numerical state box. No DP projection is required.
 */
template<class P>
using STLMPState = Vector<typename STLNumericTraits<P, FloatMP>::ScalarType>;

template<class P>
using STLSampleValue = std::variant<typename STLSignalTraits<P>::ValueType, STLMPState<P>>;

/** @brief Enclose a scalar observation on an abstract compact set using its bounding box. */
FloatDPBounds stl_observation_range(const EffectiveScalarMultivariateFunction&, const ValidatedEuclideanCompactSet&);

/** @brief Evaluate an effective scalar function on numerical values at their declared precision.
 *  @details Both approximate points and validated interval vectors use this same
 *  evaluation path. No geometric DP bounding box or precision conversion is involved.
 */
template<class X>
X stl_observation_range(const EffectiveScalarMultivariateFunction& f, const Vector<X>& values,
                        typename X::PrecisionType precision) {
    if (f.argument_size() != values.size()) {
        throw std::invalid_argument("STL observation dimension mismatch");
    }
    stl_require_precision(values.zero_element(), precision);
    for (SizeType i = 0; i < values.size(); ++i) {
        stl_require_precision(values.get(i), precision);
    }
    const X result = f(values);
    stl_require_precision(result, precision);
    return result;
}

/** @brief Construct a compact set from an exact box without imposing boxes on other signals. */
ValidatedEuclideanCompactSet stl_compact_set(const FloatDPExactBox&);

template<class P>
class SampledSignalInterface;

namespace Detail {

/** @brief Native hull of validated sample observations in a closed time window. */
STLObservation<ValidatedTag> stl_observe_sample_window(const SampledSignalInterface<ValidatedTag>&,
                                                       const EffectiveScalarMultivariateFunction&,
                                                       const RationalInterval&);

} // namespace Detail

/** @brief Read-only finite sampled signal with exact, strictly increasing timestamps.
 *
 * A finite signal describes only its sample times, not the intervening times.
 * Validated values enclose all admissible trajectories at the queried instant.
 */
template<class P>
class SampledSignalInterface : public STLSignalPrecision {
  public:
    using Paradigm = P;
    using ValueType = typename STLSignalTraits<P>::ValueType;
    using ScalarType = typename STLSignalTraits<P>::ScalarType;
    using ObservationType = STLObservation<P>;
    using SampleValueType = STLSampleValue<P>;

  protected:
    explicit SampledSignalInterface(STLPrecision precision = dp) : STLSignalPrecision(precision) {}
    /** @brief Native state provider; existing DP producers retain their geometry. */
    virtual SampleValueType sample_value_impl(SizeType i) const {
        stl_require_dp(precision());
        return SampleValueType(std::in_place_type<ValueType>, value(i));
    }
    /** @brief Check a state provider's dimension, representation and precision. */
    void check_sample_value(const SampleValueType&) const;
    /** @brief Default observation: existing DP oracle or native MP state.
     *  Correlated producers can override this without materializing a state box.
     */
    virtual ObservationType observe_impl(const EffectiveScalarMultivariateFunction& f, SizeType i) const;

  public:
    virtual ~SampledSignalInterface() = default;
    /** @brief Observe without choosing or converting the producer's precision. */
    ObservationType observe(const EffectiveScalarMultivariateFunction&, SizeType) const;
    /** @brief Enclose the observation at all sample times in a closed window,
     *  without claiming anything about intervening states.
     */
    ObservationType observe(const EffectiveScalarMultivariateFunction& f, const RationalInterval& window) const
        requires Same<P, ValidatedTag>
    {
        return Detail::stl_observe_sample_window(*this, f, window);
    }
    /** @brief Optional native state access; an observation-only producer may reject it. */
    SampleValueType sample_value(SizeType) const;
    /** @brief Ordered observed state variables. */
    virtual const RealSpace& space() const = 0;
    /** @brief Number of samples. */
    virtual SizeType size() const = 0;
    /** @brief Exact timestamp of a sample; must be strictly increasing. */
    virtual Rational time(SizeType i) const = 0;
    /** @brief Approximate point or validated compact set at a sample index. */
    virtual ValueType value(SizeType i) const = 0;
    /** @brief Evaluate a scalar observation; may be overridden to exploit set structure. */
    virtual ScalarType evaluate_range(const EffectiveScalarMultivariateFunction& f, SizeType i) const;
    /** @brief Enclose states at all sample times in a nonempty closed time window.
     *
     * The window must lie within the sampled domain and contain at least one
     * sample. A singleton observation retains its compact-set representation;
     * multiple observations use a generic bounding-box hull. No claim is made
     * about states between samples.
     */
    ValueType range(const RationalInterval& time) const
        requires Same<P, ValidatedTag>;
    /** @brief Enclose a scalar observation at all samples in a closed time window.
     *
     * Evaluates the virtual per-sample observation oracle, then takes its hull.
     */
    ScalarType evaluate_range(const EffectiveScalarMultivariateFunction& f, const RationalInterval& time) const
        requires Same<P, ValidatedTag>;
    /** @brief Find the exact sample index; reject times not in the sampled domain. */
    SizeType index(const Rational& t) const;
    /** @brief Evaluate at a sampled instant. */
    ValueType evaluate(const Rational& t) const;
    /** @brief Dimension of the observed state. */
    SizeType dimension() const;
    /** @brief Whether the signal has any samples. */
    Bool empty() const;
};

/** @brief Discrete-time signal over consecutive integer steps, not physical-time samples.
 *
 * Implementations expose size() consecutive steps beginning at first_step().
 * The same finite monitor can operate on these exact step times.
 */
template<class P>
class DiscreteTimeSignalInterface : public SampledSignalInterface<P> {
  protected:
    explicit DiscreteTimeSignalInterface(STLPrecision precision = dp) : SampledSignalInterface<P>(precision) {}

  public:
    using ValueType = typename STLSignalTraits<P>::ValueType;
    /** @brief First step of the finite domain (undefined if empty). */
    virtual Integer first_step() const = 0;
    /** @brief Evaluate a step in the finite domain. */
    virtual ValueType evaluate(const Integer& k) const = 0;
    /** @brief Convert a sample index to its exact integer step. */
    Integer step(SizeType i) const;
    /** @brief Exact rational representation of the integer step. */
    Rational time(SizeType i) const final;
    /** @brief Access a value by sample index. */
    ValueType value(SizeType i) const final;
};

/** @brief Continuous physical-time signal with paradigm-specific queries. */
template<class P>
class ContinuousTimeSignalInterface;

/** @brief Approximate function of physical time; no enclosure claim. */
template<>
class ContinuousTimeSignalInterface<ApproximateTag> : public STLSignalPrecision {
  public:
    using Paradigm = ApproximateTag;
    using ValueType = STLSignalTraits<ApproximateTag>::ValueType;
    using ScalarType = STLSignalTraits<ApproximateTag>::ScalarType;
    using ObservationType = STLObservation<ApproximateTag>;
    using SampleValueType = STLSampleValue<ApproximateTag>;

  protected:
    explicit ContinuousTimeSignalInterface(STLPrecision precision = dp) : STLSignalPrecision(precision) {}
    /** @brief Optional native point provider; legacy DP geometry is retained. */
    virtual SampleValueType state_at_impl(const Rational& t) const {
        stl_require_dp(precision());
        return SampleValueType(std::in_place_type<ValueType>, evaluate(t));
    }
    /** @brief Native observation provider; correlated producers may override it. */
    virtual ObservationType observe_impl(const EffectiveScalarMultivariateFunction& f, const Rational& t) const;

  public:
    virtual ~ContinuousTimeSignalInterface() = default;
    /** @brief Optional native state access without precision conversion. */
    SampleValueType state_at(const Rational&) const;
    /** @brief Observe at an exact physical time without changing precision. */
    ObservationType observe(const EffectiveScalarMultivariateFunction&, const Rational&) const;
    /** @brief Ordered observed state variables. */
    virtual const RealSpace& space() const = 0;
    /** @brief Finite closed physical-time domain. */
    virtual RationalInterval domain() const = 0;
    /** @brief Evaluate a point at an exact physical time in the domain. */
    virtual ValueType evaluate(const Rational& t) const = 0;
    /** @brief Evaluate a scalar observation at an exact physical time. */
    virtual FloatDPApproximation evaluate_range(const EffectiveScalarMultivariateFunction&, const Rational&) const;
};

/** @brief Continuous-time enclosure oracle for a nonempty family of trajectories.
 *
 * range(I) must enclose every admissible state at every time in I, including
 * both endpoints. Point and range queries must refer to the same family.
 * Implementations may retain correlations internally but a set intersection
 * alone never proves existence of a single witnessing trajectory.
 */
template<>
class ContinuousTimeSignalInterface<ValidatedTag> : public STLSignalPrecision {
  public:
    using Paradigm = ValidatedTag;
    using ValueType = STLSignalTraits<ValidatedTag>::ValueType;
    using ScalarType = STLSignalTraits<ValidatedTag>::ScalarType;
    using ObservationType = STLObservation<ValidatedTag>;
    using SampleValueType = STLSampleValue<ValidatedTag>;

  protected:
    explicit ContinuousTimeSignalInterface(STLPrecision precision = dp) : STLSignalPrecision(precision) {}
    /** @brief Optional native point provider; legacy DP geometry is retained. */
    virtual SampleValueType state_at_impl(const Rational& t) const {
        stl_require_dp(precision());
        return SampleValueType(std::in_place_type<ValueType>, evaluate(t));
    }
    /** @brief Optional native enclosure provider over a whole time interval. */
    virtual SampleValueType state_range_impl(const RationalInterval& time) const {
        stl_require_dp(precision());
        return SampleValueType(std::in_place_type<ValueType>, range(time));
    }
    /** @brief Native observation provider; correlated producers may override it. */
    virtual ObservationType observe_impl(const EffectiveScalarMultivariateFunction& f, const Rational& t) const;
    /** @brief Observe over the whole interval, not just its endpoints. */
    virtual ObservationType observe_impl(const EffectiveScalarMultivariateFunction& f, const RationalInterval& time) const;

  public:
    virtual ~ContinuousTimeSignalInterface() = default;
    /** @brief Optional native state access without precision conversion. */
    SampleValueType state_at(const Rational&) const;
    /** @brief Observe at an exact physical time without changing precision. */
    ObservationType observe(const EffectiveScalarMultivariateFunction&, const Rational&) const;
    /** @brief Enclose the observation uniformly over the entire interval. */
    ObservationType observe(const EffectiveScalarMultivariateFunction&, const RationalInterval&) const;
    /** @brief Optional native state enclosure for every time in the interval. */
    SampleValueType state_range(const RationalInterval&) const;
    /** @brief Ordered observed state variables. */
    virtual const RealSpace& space() const = 0;
    /** @brief Finite closed physical-time domain. */
    virtual RationalInterval domain() const = 0;
    /** @brief Enclose states at a single time. */
    virtual ValueType evaluate(const Rational& t) const = 0;
    /** @brief Enclose the union of states over the entire interval. */
    virtual ValueType range(const RationalInterval& time) const = 0;
    /** @brief Enclose a scalar observation at a single time. */
    virtual FloatDPBounds evaluate_range(const EffectiveScalarMultivariateFunction&, const Rational&) const;
    /** @brief Enclose a scalar observation over a whole time interval. */
    virtual FloatDPBounds evaluate_range(const EffectiveScalarMultivariateFunction&, const RationalInterval&) const;
};

/** @brief Finite integer-step signal backed by an observation callback. */
template<class P>
class FunctionalDiscreteTimeSignal final : public DiscreteTimeSignalInterface<P> {
  public:
    using ValueType = typename STLSignalTraits<P>::ValueType;
    using SampleValueType = STLSampleValue<P>;
    using Evaluator = std::function<ValueType(const Integer&)>;
    using NativeEvaluator = std::function<SampleValueType(const Integer&)>;

  private:
    RealSpace _space;
    Integer _first;
    SizeType _size;
    NativeEvaluator _evaluate;

    static NativeEvaluator adapt(Evaluator evaluator) {
        if (!evaluator) {
            throw std::invalid_argument("Missing STL step evaluator");
        }
        return [evaluator = std::move(evaluator)](const Integer& k) {
            return SampleValueType(std::in_place_type<ValueType>, evaluator(k));
        };
    }

  protected:
    SampleValueType sample_value_impl(SizeType i) const override {
        return _evaluate(this->step(i));
    }

  public:
    /** @brief Construct a legacy DP signal of n consecutive steps. */
    FunctionalDiscreteTimeSignal(const RealSpace& space, const Integer& first, SizeType n, Evaluator evaluator)
        : FunctionalDiscreteTimeSignal(space, first, n, dp, adapt(std::move(evaluator))) {}
    /** @brief Construct a trace using its producer's precision and state oracle. */
    FunctionalDiscreteTimeSignal(const RealSpace& space, const Integer& first, SizeType n,
                                 STLPrecision precision, NativeEvaluator evaluator)
        : DiscreteTimeSignalInterface<P>(precision), _space(space), _first(first), _size(n), _evaluate(std::move(evaluator)) {
        if (!_evaluate) {
            throw std::invalid_argument("Missing STL step evaluator");
        }
    }
    const RealSpace& space() const override { return _space; }
    SizeType size() const override { return _size; }
    Integer first_step() const override { return _first; }
    /** @brief Evaluate a step without changing the trace's numerical precision. */
    SampleValueType state_at(const Integer& k) const {
        if (k < _first || k >= _first + Integer(_size)) {
            throw std::out_of_range("STL step outside the signal domain");
        }
        auto result = _evaluate(k);
        this->check_sample_value(result);
        return result;
    }
    /** @brief Legacy DP access, never a projection of an MP state. */
    ValueType evaluate(const Integer& k) const override {
        stl_require_dp(this->precision());
        return std::get<ValueType>(state_at(k));
    }
};

/** @brief Continuous physical-time signal backed by observation callbacks. */
template<class P>
class FunctionalContinuousTimeSignal;

/** @brief Approximate trajectory backed by a point evaluator. */
template<>
class FunctionalContinuousTimeSignal<ApproximateTag> final : public ContinuousTimeSignalInterface<ApproximateTag> {
  public:
    using Evaluator = std::function<ValueType(const Rational&)>;
    using NativeEvaluator = std::function<SampleValueType(const Rational&)>;

  private:
    RealSpace _space;
    RationalInterval _domain;
    NativeEvaluator _evaluate;

  protected:
    SampleValueType state_at_impl(const Rational&) const override;

  public:
    /** @brief Construct a legacy DP trajectory on the supplied physical-time domain. */
    FunctionalContinuousTimeSignal(const RealSpace&, const RationalInterval&, Evaluator);
    /** @brief Construct a trace using the producer's precision and point oracle. */
    FunctionalContinuousTimeSignal(const RealSpace&, const RationalInterval&, STLPrecision, NativeEvaluator);
    const RealSpace& space() const override { return _space; }
    RationalInterval domain() const override { return _domain; }
    ValueType evaluate(const Rational&) const override;
};

/** @brief Validated trajectory family backed by point and interval enclosure evaluators. */
template<>
class FunctionalContinuousTimeSignal<ValidatedTag> final : public ContinuousTimeSignalInterface<ValidatedTag> {
  public:
    using Evaluator = std::function<ValueType(const Rational&)>;
    using RangeEvaluator = std::function<ValueType(const RationalInterval&)>;
    using NativeEvaluator = std::function<SampleValueType(const Rational&)>;
    using NativeRangeEvaluator = std::function<SampleValueType(const RationalInterval&)>;

  private:
    RealSpace _space;
    RationalInterval _domain;
    NativeEvaluator _evaluate;
    NativeRangeEvaluator _range;

  protected:
    SampleValueType state_at_impl(const Rational&) const override;
    SampleValueType state_range_impl(const RationalInterval&) const override;

  public:
    /** @brief Construct a legacy DP family enclosure; both callbacks enclose the same family. */
    FunctionalContinuousTimeSignal(const RealSpace&, const RationalInterval&, Evaluator, RangeEvaluator);
    /** @brief Construct a precision-bearing family enclosure; both callbacks enclose the same family. */
    FunctionalContinuousTimeSignal(const RealSpace&, const RationalInterval&, STLPrecision,
                                   NativeEvaluator, NativeRangeEvaluator);
    const RealSpace& space() const override { return _space; }
    RationalInterval domain() const override { return _domain; }
    ValueType evaluate(const Rational&) const override;
    ValueType range(const RationalInterval&) const override;
};

/** @brief Shared read-only handle for finite integer-step signals. */
template<class P>
using DiscreteTimeSignal = std::shared_ptr<const DiscreteTimeSignalInterface<P>>;

/** @brief Shared read-only handle for continuous physical-time signals. */
template<class P>
using ContinuousTimeSignal = std::shared_ptr<const ContinuousTimeSignalInterface<P>>;

/** @brief Concrete irregularly sampled signal, indexed by computational paradigm.
 *
 * DP states retain their existing point or compact-set representation; MP
 * states retain their numerical point or interval vector without conversion.
 * The precision is fixed when the independent trace is constructed.
 */
template<class P>
class BasicSTLSampledSignal : public SampledSignalInterface<P> {
    struct Sample {
        Rational time;
        STLSampleValue<P> value;
    };

    RealSpace _space;
    std::vector<Sample> _samples;

    void check_append_time(const Rational&) const;
    void append_value(const Rational&, const typename STLSignalTraits<P>::ValueType&);

  protected:
    using SampleValueType = STLSampleValue<P>;
    SampleValueType sample_value_impl(SizeType i) const override;

  public:
    using ValueType = typename STLSignalTraits<P>::ValueType;
    using ScalarType = typename STLSignalTraits<P>::ScalarType;
    /** @brief Construct an empty finite DP signal on an ordered space. */
    explicit BasicSTLSampledSignal(const RealSpace& space) : _space(space) {}
    /** @brief Construct an independent empty trace at its producer's precision. */
    BasicSTLSampledSignal(const RealSpace& space, STLPrecision precision)
        : SampledSignalInterface<P>(precision), _space(space) {}
    /** @brief Append an MP state, requiring the declared bit count and finite coordinates. */
    void append_native(const Rational&, const STLMPState<P>&);
    /** @brief Append an approximate point (ApproximateTag only). */
    void append_point(const Rational&, const FloatDPApproximationPoint&)
        requires Same<P, ApproximateTag>;
    /** @brief Append an arbitrary nonempty compact set (ValidatedTag only). */
    void append_set(const Rational&, const ValidatedEuclideanCompactSet&)
        requires Same<P, ValidatedTag>;
    /** @brief Append an exact box as a compact set (ValidatedTag only). */
    void append_box(const Rational&, const FloatDPExactBox&)
        requires Same<P, ValidatedTag>;
    /** @brief Append a numerical vector; converts to a point or a box. */
    void append(const Rational&, const Vector<ScalarType>&);
    /** @brief Ordered state variables. */
    const RealSpace& space() const override;
    /** @brief Number of stored samples. */
    SizeType size() const override;
    /** @brief Exact timestamp at index i. */
    Rational time(SizeType i) const override;
    /** @brief Legacy DP state access; use sample_value for MP. */
    ValueType value(SizeType i) const override;
};

/** @brief Approximate finite sampled signal. */
using ApproximateSTLSampledSignal = BasicSTLSampledSignal<ApproximateTag>;
/** @brief Validated finite sampled signal. */
using ValidatedSTLSampledSignal = BasicSTLSampledSignal<ValidatedTag>;
/** @brief Compatibility name for the approximate finite sampled signal. */
using STLSampledSignal = ApproximateSTLSampledSignal;

extern template class SampledSignalInterface<ApproximateTag>;
extern template class SampledSignalInterface<ValidatedTag>;
extern template class DiscreteTimeSignalInterface<ApproximateTag>;
extern template class DiscreteTimeSignalInterface<ValidatedTag>;
extern template class BasicSTLSampledSignal<ApproximateTag>;
extern template class BasicSTLSampledSignal<ValidatedTag>;

} // namespace Ariadne

#endif // ARIADNE_STL_SIGNAL_HPP
