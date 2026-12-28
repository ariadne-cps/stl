/***************************************************************************
 *            src/signal.cpp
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

/** @file src/signal.cpp
 *  @brief Signal queries and concrete sampled signal implementations.
 */

#include "stl/signal.hpp"

// Function overload resolution on MSVC requires complete TaylorModel types.
#include <stdexcept>

#include "function/taylor_model.hpp"

namespace Ariadne {
namespace {

// Exact boxes are only a convenience implementation of the Geometry interface.
class STLBoxSet final : public ValidatedEuclideanCompactSetInterface {
    FloatDPExactBox _box;

  public:
    explicit STLBoxSet(const FloatDPExactBox& box) : _box(box) {}
    STLBoxSet* clone() const override { return new STLBoxSet(*this); }
    DimensionType dimension() const override { return _box.dimension(); }
    ValidatedLowerKleenean inside(const FloatDPExactBox& box) const override {
        return ValidatedLowerKleenean(definitely(_box.inside(box)));
    }
    ValidatedLowerKleenean separated(const FloatDPExactBox& box) const override {
        return ValidatedLowerKleenean(definitely(_box.separated(box)));
    }
    FloatDPUpperBox bounding_box() const override { return FloatDPUpperBox(_box); }
    OutputStream& _write(OutputStream& os) const override { return os << _box; }
};

void check_box(const FloatDPUpperBox& box) {
    for (SizeType i = 0; i < box.dimension(); ++i) {
        const auto l = box[i].lower_bound().raw();
        const auto u = box[i].upper_bound().raw();
        if (!is_finite(l) || !is_finite(u) || l > u) {
            throw std::invalid_argument("STL requires a nonempty bounded state enclosure");
        }
    }
}

FloatDPUpperBox checked_bounding_box(const ValidatedEuclideanCompactSet& set, SizeType dimension) {
    auto box = set.bounding_box();
    if (box.dimension() != dimension) {
        throw std::invalid_argument("STL bounding box dimension mismatch");
    }
    check_box(box);
    return box;
}

void check_domain(const RationalInterval& domain) {
    if (!is_finite(domain.lower_bound()) || !is_finite(domain.upper_bound()) ||
        domain.lower_bound() > domain.upper_bound()) {
        throw std::invalid_argument("STL requires a finite nonempty time domain");
    }
}
void check_time(const RationalInterval& domain, const Rational& t) {
    check_domain(domain);
    if (!is_finite(t) || t < domain.lower_bound() || t > domain.upper_bound()) {
        throw std::invalid_argument("STL time outside the signal domain");
    }
}

// Select a half-open index range for a closed physical-time/step-time
// window. No interpolation or assumption about intervening states is used.
template<class P>
std::pair<SizeType, SizeType> sample_window(const SampledSignalInterface<P>& signal, const RationalInterval& time) {
    check_domain(time);
    const SizeType size = signal.size();
    if (size == 0) {
        throw std::invalid_argument("STL range requires a nonempty signal");
    }
    if (time.lower_bound() < signal.time(0) || time.upper_bound() > signal.time(size - 1)) {
        throw std::invalid_argument("STL range outside the sampled domain");
    }
    const auto boundary = [&](const Rational& t, bool after_equal) {
        SizeType lower = 0, upper = size;
        while (lower < upper) {
            const SizeType middle = lower + (upper - lower) / 2;
            const Rational sample = signal.time(middle);
            if (sample < t || (after_equal && sample == t)) {
                lower = middle + 1;
            } else {
                upper = middle;
            }
        }
        return lower;
    };
    const SizeType first = boundary(time.lower_bound(), false);
    const SizeType last = boundary(time.upper_bound(), true);
    if (first == last) {
        throw std::invalid_argument("STL range contains no sample");
    }
    return {first, last};
}

void check_point(const FloatDPApproximationPoint& point, SizeType dimension) {
    if (point.dimension() != dimension) {
        throw std::invalid_argument("STL signal dimension mismatch");
    }
    for (SizeType i = 0; i < point.dimension(); ++i) {
        if (!is_finite(point[i].raw())) {
            throw std::invalid_argument("STL point must be finite");
        }
    }
}

// Check the native MP state without projecting it into DP geometry.
template<class X>
void check_mp_state(const Vector<X>& values, SizeType dimension, const STLPrecision& precision) {
    if (values.size() != dimension) {
        throw std::invalid_argument("STL sample dimension mismatch");
    }
    const auto* expected = std::get_if<MultiplePrecision>(&precision);
    if (!expected) {
        throw std::invalid_argument("STL numerical precision mismatch");
    }
    stl_require_precision(values.zero_element(), *expected);
    for (SizeType i = 0; i < values.size(); ++i) {
        const auto& v = values.get(i);
        stl_require_precision(v, *expected);
        if constexpr (Same<X, FloatMPApproximation>) {
            if (!is_finite(v.raw())) {
                throw std::invalid_argument("STL point must be finite");
            }
        } else {
            if (!is_finite(v.lower_raw()) || !is_finite(v.upper_raw()) || v.lower_raw() > v.upper_raw()) {
                throw std::invalid_argument("STL interval sample must be finite and ordered");
            }
        }
    }
}

// All temporal domains use the same representation and state checks.
template<class P>
void check_signal_state(const STLSampleValue<P>& result, SizeType dimension, const STLPrecision& precision) {
    if (const auto* native = std::get_if<STLMPState<P>>(&result)) {
        check_mp_state(*native, dimension, precision);
    } else {
        stl_require_dp(precision);
        const auto& value = std::get<typename STLSignalTraits<P>::ValueType>(result);
        if constexpr (Same<P, ApproximateTag>) {
            check_point(value, dimension);
        } else {
            if (value.dimension() != dimension) {
                throw std::invalid_argument("STL signal dimension mismatch");
            }
        }
    }
}

template<class P, class T>
std::function<STLSampleValue<P>(const T&)>
    adapt_state_callback(std::function<typename STLSignalTraits<P>::ValueType(const T&)> evaluator) {
    if (!evaluator) {
        return {};
    }
    return [evaluator = std::move(evaluator)](const T& t) {
        return STLSampleValue<P>(std::in_place_type<typename STLSignalTraits<P>::ValueType>, evaluator(t));
    };
}

void check_time_window(const RationalInterval& domain, const RationalInterval& window) {
    check_domain(window);
    check_time(domain, window.lower_bound());
    check_time(domain, window.upper_bound());
}

} // namespace

ValidatedEuclideanCompactSet stl_compact_set(const FloatDPExactBox& box) {
    check_box(FloatDPUpperBox(box));
    return ValidatedEuclideanCompactSet(static_cast<const ValidatedEuclideanCompactSetInterface*>(new STLBoxSet(box)));
}

FloatDPBounds stl_observation_range(const EffectiveScalarMultivariateFunction& f, const ValidatedEuclideanCompactSet& set) {
    if (f.argument_size() != set.dimension()) {
        throw std::invalid_argument("STL observation dimension mismatch");
    }
    const auto box = checked_bounding_box(set, set.dimension());
    Vector<FloatDPBounds> bounds(box.dimension(), FloatDPBounds(0, dp));
    for (SizeType i = 0; i < box.dimension(); ++i) {
        bounds[i] = FloatDPBounds(box[i].lower_bound().raw(), box[i].upper_bound().raw());
    }
    return stl_observation_range(f, bounds, dp);
}

template<class P>
typename SampledSignalInterface<P>::ObservationType
    SampledSignalInterface<P>::observe(const EffectiveScalarMultivariateFunction& f, SizeType i) const {
    if (i >= size()) {
        throw std::out_of_range("STL sample index outside signal domain");
    }
    if (f.argument_size() != dimension()) {
        throw std::invalid_argument("STL observation dimension mismatch");
    }
    auto result = observe_impl(f, i);
    stl_require_observation_precision(result, precision());
    return result;
}

template<class P>
typename SampledSignalInterface<P>::SampleValueType
    SampledSignalInterface<P>::sample_value(SizeType i) const {
    if (i >= size()) {
        throw std::out_of_range("STL sample index outside signal domain");
    }
    auto result = sample_value_impl(i);
    check_sample_value(result);
    return result;
}

template<class P>
typename SampledSignalInterface<P>::SampleValueType
    SampledSignalInterface<P>::sample_value_impl(SizeType i) const {
    stl_require_dp(precision());
    return SampleValueType(std::in_place_type<ValueType>, value(i));
}

template<class P>
void SampledSignalInterface<P>::check_sample_value(const SampleValueType& result) const {
    check_signal_state<P>(result, dimension(), precision());
}

template<class P>
typename SampledSignalInterface<P>::ObservationType
    SampledSignalInterface<P>::observe_impl(const EffectiveScalarMultivariateFunction& f, SizeType i) const {
    if (const auto* pr = std::get_if<MultiplePrecision>(&precision())) {
        const auto state = sample_value(i);
        return stl_observation_range(f, std::get<STLMPState<P>>(state), *pr);
    }
    return evaluate_range(f, i);
}

template<class P>
typename STLSignalTraits<P>::ScalarType
    SampledSignalInterface<P>::evaluate_range(const EffectiveScalarMultivariateFunction& f, SizeType i) const {
    stl_require_dp(precision());
    if (i >= size()) {
        throw std::out_of_range("STL sample index outside signal domain");
    }
    if constexpr (Same<P, ApproximateTag>) {
        const auto point = value(i);
        check_point(point, dimension());
        return stl_observation_range(f, point.vector(), dp);
    } else {
        const auto set = value(i);
        if (set.dimension() != dimension()) {
            throw std::invalid_argument("STL signal dimension mismatch");
        }
        return stl_observation_range(f, set);
    }
}

template<class P>
typename STLSignalTraits<P>::ValueType
    SampledSignalInterface<P>::range(const RationalInterval& time) const
    requires Same<P, ValidatedTag>
{
    stl_require_dp(precision());
    const auto [first, last] = sample_window(*this, time);
    const auto initial = value(first);
    if (initial.dimension() != dimension()) {
        throw std::invalid_argument("STL signal dimension mismatch");
    }
    const auto initial_box = checked_bounding_box(initial, dimension());
    if (last - first == 1) {
        return initial;
    }
    std::vector<FloatDP> lower, upper;
    for (SizeType j = 0; j < dimension(); ++j) {
        lower.push_back(initial_box[j].lower_bound().raw());
        upper.push_back(initial_box[j].upper_bound().raw());
    }
    for (SizeType i = first + 1; i < last; ++i) {
        const auto set = value(i);
        if (set.dimension() != dimension()) {
            throw std::invalid_argument("STL signal dimension mismatch");
        }
        const auto box = checked_bounding_box(set, dimension());
        for (SizeType j = 0; j < dimension(); ++j) {
            lower[j] = min(lower[j], box[j].lower_bound().raw());
            upper[j] = max(upper[j], box[j].upper_bound().raw());
        }
    }
    FloatDPExactBox hull(dimension());
    for (SizeType j = 0; j < dimension(); ++j) {
        hull[j] = FloatDPExactInterval(lower[j], upper[j]);
    }
    return stl_compact_set(hull);
}

template<class P>
typename SampledSignalInterface<P>::ObservationType
    SampledSignalInterface<P>::observe(const EffectiveScalarMultivariateFunction& f, const RationalInterval& window) const
    requires Same<P, ValidatedTag>
{
    return Detail::stl_observe_sample_window(*this, f, window);
}

STLObservation<ValidatedTag>
    Detail::stl_observe_sample_window(const SampledSignalInterface<ValidatedTag>& signal,
                                      const EffectiveScalarMultivariateFunction& f, const RationalInterval& time) {
    const auto [first, last] = sample_window(signal, time);
    return std::visit([&](const auto& pr) -> STLObservation<ValidatedTag> {
        using PR = std::decay_t<decltype(pr)>;
        using F = std::conditional_t<Same<PR, DoublePrecision>, FloatDP, FloatMP>;
        using B = Bounds<F>;
        const auto checked = [&](SizeType i) {
            const B result = std::get<B>(signal.observe(f, i));
            if (is_nan(result.lower_raw()) || is_nan(result.upper_raw()) || result.lower_raw() > result.upper_raw()) {
                throw std::domain_error("Undefined STL observation enclosure");
            }
            return result;
        };
        const auto initial = checked(first);
        F lower = initial.lower_raw();
        F upper = initial.upper_raw();
        for (SizeType i = first + 1; i < last; ++i) {
            const auto result = checked(i);
            lower = min(lower, result.lower_raw());
            upper = max(upper, result.upper_raw());
        }
        return B(lower, upper);
    },
                      signal.precision());
}

template<class P>
typename STLSignalTraits<P>::ScalarType
    SampledSignalInterface<P>::evaluate_range(const EffectiveScalarMultivariateFunction& f, const RationalInterval& time) const
    requires Same<P, ValidatedTag>
{
    stl_require_dp(precision());
    return std::get<FloatDPBounds>(Detail::stl_observe_sample_window(*this, f, time));
}

template<class P>
SizeType SampledSignalInterface<P>::index(const Rational& t) const {
    if (!is_finite(t)) {
        throw std::invalid_argument("STL evaluation time must be finite");
    }
    SizeType lower = 0, upper = size();
    while (lower < upper) {
        const SizeType middle = lower + (upper - lower) / 2;
        if (time(middle) < t) {
            lower = middle + 1;
        } else {
            upper = middle;
        }
    }
    if (lower == size()) {
        throw std::invalid_argument("STL evaluation time is not a sample");
    }
    if (time(lower) != t) {
        throw std::invalid_argument("STL evaluation time is not a sample");
    }
    return lower;
}

template<class P>
typename SampledSignalInterface<P>::ValueType SampledSignalInterface<P>::evaluate(const Rational& t) const {
    return value(index(t));
}

template<class P>
SizeType SampledSignalInterface<P>::dimension() const { return space().dimension(); }

template<class P>
Bool SampledSignalInterface<P>::empty() const { return size() == 0; }

template<class P>
Integer DiscreteTimeSignalInterface<P>::step(SizeType i) const {
    if (i >= this->size()) {
        throw std::out_of_range("STL discrete signal step index");
    }
    return first_step() + Integer(i);
}

template<class P>
Rational DiscreteTimeSignalInterface<P>::time(SizeType i) const { return Rational(step(i)); }

template<class P>
typename DiscreteTimeSignalInterface<P>::ValueType DiscreteTimeSignalInterface<P>::value(SizeType i) const {
    return evaluate(step(i));
}

ContinuousTimeSignalInterface<ApproximateTag>::SampleValueType
    ContinuousTimeSignalInterface<ApproximateTag>::state_at(const Rational& t) const {
    check_time(domain(), t);
    auto state = state_at_impl(t);
    check_signal_state<ApproximateTag>(state, space().dimension(), precision());
    return state;
}

ContinuousTimeSignalInterface<ApproximateTag>::ObservationType
    ContinuousTimeSignalInterface<ApproximateTag>::observe_impl(const EffectiveScalarMultivariateFunction& f, const Rational& t) const {
    if (const auto* pr = std::get_if<MultiplePrecision>(&precision())) {
        const auto state = state_at(t);
        return stl_observation_range(f, std::get<STLMPState<ApproximateTag>>(state), *pr);
    }
    return evaluate_range(f, t);
}

ContinuousTimeSignalInterface<ValidatedTag>::SampleValueType
    ContinuousTimeSignalInterface<ValidatedTag>::state_at(const Rational& t) const {
    check_time(domain(), t);
    auto state = state_at_impl(t);
    check_signal_state<ValidatedTag>(state, space().dimension(), precision());
    return state;
}

ContinuousTimeSignalInterface<ValidatedTag>::ObservationType
    ContinuousTimeSignalInterface<ValidatedTag>::observe_impl(const EffectiveScalarMultivariateFunction& f, const Rational& t) const {
    if (const auto* pr = std::get_if<MultiplePrecision>(&precision())) {
        const auto state = state_at(t);
        return stl_observation_range(f, std::get<STLMPState<ValidatedTag>>(state), *pr);
    }
    return evaluate_range(f, t);
}

ContinuousTimeSignalInterface<ValidatedTag>::SampleValueType
    ContinuousTimeSignalInterface<ValidatedTag>::state_range(const RationalInterval& time) const {
    check_time_window(domain(), time);
    auto state = state_range_impl(time);
    check_signal_state<ValidatedTag>(state, space().dimension(), precision());
    return state;
}

ContinuousTimeSignalInterface<ValidatedTag>::ObservationType
    ContinuousTimeSignalInterface<ValidatedTag>::observe_impl(const EffectiveScalarMultivariateFunction& f, const RationalInterval& time) const {
    if (const auto* pr = std::get_if<MultiplePrecision>(&precision())) {
        const auto state = state_range(time);
        return stl_observation_range(f, std::get<STLMPState<ValidatedTag>>(state), *pr);
    }
    return evaluate_range(f, time);
}

ContinuousTimeSignalInterface<ApproximateTag>::ObservationType
    ContinuousTimeSignalInterface<ApproximateTag>::observe(const EffectiveScalarMultivariateFunction& f, const Rational& t) const {
    check_time(domain(), t);
    if (f.argument_size() != space().dimension()) {
        throw std::invalid_argument("STL observation dimension mismatch");
    }
    auto result = observe_impl(f, t);
    stl_require_observation_precision(result, precision());
    return result;
}

ContinuousTimeSignalInterface<ValidatedTag>::ObservationType
    ContinuousTimeSignalInterface<ValidatedTag>::observe(const EffectiveScalarMultivariateFunction& f, const Rational& t) const {
    check_time(domain(), t);
    if (f.argument_size() != space().dimension()) {
        throw std::invalid_argument("STL observation dimension mismatch");
    }
    auto result = observe_impl(f, t);
    stl_require_observation_precision(result, precision());
    return result;
}

ContinuousTimeSignalInterface<ValidatedTag>::ObservationType
    ContinuousTimeSignalInterface<ValidatedTag>::observe(const EffectiveScalarMultivariateFunction& f, const RationalInterval& time) const {
    check_time_window(domain(), time);
    if (f.argument_size() != space().dimension()) {
        throw std::invalid_argument("STL observation dimension mismatch");
    }
    auto result = observe_impl(f, time);
    stl_require_observation_precision(result, precision());
    return result;
}

FloatDPApproximation ContinuousTimeSignalInterface<ApproximateTag>::evaluate_range(
    const EffectiveScalarMultivariateFunction& f, const Rational& t) const {
    stl_require_dp(precision());
    check_time(domain(), t);
    const auto point = evaluate(t);
    check_point(point, space().dimension());
    return stl_observation_range(f, point.vector(), dp);
}

FloatDPBounds ContinuousTimeSignalInterface<ValidatedTag>::evaluate_range(
    const EffectiveScalarMultivariateFunction& f, const Rational& t) const {
    stl_require_dp(precision());
    check_time(domain(), t);
    const auto set = evaluate(t);
    if (set.dimension() != space().dimension()) {
        throw std::invalid_argument("STL signal dimension mismatch");
    }
    return stl_observation_range(f, set);
}
FloatDPBounds ContinuousTimeSignalInterface<ValidatedTag>::evaluate_range(
    const EffectiveScalarMultivariateFunction& f, const RationalInterval& time) const {
    stl_require_dp(precision());
    const auto d = domain();
    if (time.lower_bound() > time.upper_bound()) {
        throw std::invalid_argument("Empty STL time interval");
    }
    check_time(d, time.lower_bound());
    check_time(d, time.upper_bound());
    const auto set = range(time);
    if (set.dimension() != space().dimension()) {
        throw std::invalid_argument("STL signal dimension mismatch");
    }
    return stl_observation_range(f, set);
}

FunctionalContinuousTimeSignal<ApproximateTag>::FunctionalContinuousTimeSignal(
    const RealSpace& space, const RationalInterval& domain, Evaluator evaluator)
    : FunctionalContinuousTimeSignal(space, domain, dp, adapt_state_callback<ApproximateTag, Rational>(std::move(evaluator))) {}

FunctionalContinuousTimeSignal<ApproximateTag>::FunctionalContinuousTimeSignal(
    const RealSpace& space, const RationalInterval& domain, STLPrecision precision, NativeEvaluator evaluator)
    : ContinuousTimeSignalInterface<ApproximateTag>(precision), _space(space), _domain(domain), _evaluate(std::move(evaluator)) {
    check_domain(domain);
    if (!_evaluate) {
        throw std::invalid_argument("Missing STL point evaluator");
    }
}
FunctionalContinuousTimeSignal<ApproximateTag>::SampleValueType
    FunctionalContinuousTimeSignal<ApproximateTag>::state_at_impl(const Rational& t) const {
    return _evaluate(t);
}
FloatDPApproximationPoint FunctionalContinuousTimeSignal<ApproximateTag>::evaluate(const Rational& t) const {
    stl_require_dp(precision());
    return std::get<ValueType>(state_at(t));
}
FunctionalContinuousTimeSignal<ValidatedTag>::FunctionalContinuousTimeSignal(
    const RealSpace& space, const RationalInterval& domain, Evaluator evaluator, RangeEvaluator range_evaluator)
    : FunctionalContinuousTimeSignal(space, domain, dp,
                                     adapt_state_callback<ValidatedTag, Rational>(std::move(evaluator)),
                                     adapt_state_callback<ValidatedTag, RationalInterval>(std::move(range_evaluator))) {}

FunctionalContinuousTimeSignal<ValidatedTag>::FunctionalContinuousTimeSignal(
    const RealSpace& space, const RationalInterval& domain, STLPrecision precision,
    NativeEvaluator evaluator, NativeRangeEvaluator range_evaluator)
    : ContinuousTimeSignalInterface<ValidatedTag>(precision), _space(space), _domain(domain),
      _evaluate(std::move(evaluator)), _range(std::move(range_evaluator)) {
    check_domain(domain);
    if (!_evaluate || !_range) {
        throw std::invalid_argument("Missing STL enclosure evaluator");
    }
}
FunctionalContinuousTimeSignal<ValidatedTag>::SampleValueType
    FunctionalContinuousTimeSignal<ValidatedTag>::state_at_impl(const Rational& t) const {
    return _evaluate(t);
}
FunctionalContinuousTimeSignal<ValidatedTag>::SampleValueType
    FunctionalContinuousTimeSignal<ValidatedTag>::state_range_impl(const RationalInterval& time) const {
    return _range(time);
}
ValidatedEuclideanCompactSet FunctionalContinuousTimeSignal<ValidatedTag>::evaluate(const Rational& t) const {
    stl_require_dp(precision());
    return std::get<ValueType>(state_at(t));
}
ValidatedEuclideanCompactSet FunctionalContinuousTimeSignal<ValidatedTag>::range(const RationalInterval& time) const {
    stl_require_dp(precision());
    return std::get<ValueType>(state_range(time));
}

template<class P>
void BasicSTLSampledSignal<P>::check_append_time(const Rational& t) const {
    if (!is_finite(t)) {
        throw std::invalid_argument("STL timestamps must be finite");
    }
    // Rational comparisons return Boolean, whose logical operators are not short-circuiting.
    if (!_samples.empty()) {
        if (t <= _samples.back().time) {
            throw std::invalid_argument("STL timestamps must be strictly increasing");
        }
    }
}

template<class P>
void BasicSTLSampledSignal<P>::append_value(const Rational& t, const ValueType& value) {
    stl_require_dp(this->precision());
    check_append_time(t);
    if (value.dimension() != this->dimension()) {
        throw std::invalid_argument("STL sample dimension mismatch");
    }
    if constexpr (Same<P, ApproximateTag>) {
        check_point(value, this->dimension());
    } else {
        (void)checked_bounding_box(value, value.dimension());
    }
    _samples.emplace_back(t, SampleValueType(std::in_place_type<ValueType>, value));
}

template<class P>
void BasicSTLSampledSignal<P>::append_native(const Rational& t, const STLMPState<P>& values) {
    check_append_time(t);
    check_mp_state(values, this->dimension(), this->precision());
    _samples.emplace_back(t, SampleValueType(std::in_place_type<STLMPState<P>>, values));
}

template<class P>
typename BasicSTLSampledSignal<P>::SampleValueType BasicSTLSampledSignal<P>::sample_value_impl(SizeType i) const {
    return _samples.at(i).value;
}

template<class P>
void BasicSTLSampledSignal<P>::append_point(const Rational& t, const FloatDPApproximationPoint& point)
    requires Same<P, ApproximateTag>
{ append_value(t, point); }

template<class P>
void BasicSTLSampledSignal<P>::append_set(const Rational& t, const ValidatedEuclideanCompactSet& set)
    requires Same<P, ValidatedTag>
{ append_value(t, set); }

template<class P>
void BasicSTLSampledSignal<P>::append_box(const Rational& t, const FloatDPExactBox& box)
    requires Same<P, ValidatedTag>
{ append_set(t, stl_compact_set(box)); }

template<class P>
void BasicSTLSampledSignal<P>::append(const Rational& t, const Vector<ScalarType>& values) {
    stl_require_dp(this->precision());
    if (values.size() != this->dimension()) {
        throw std::invalid_argument("STL sample dimension mismatch");
    }
    if constexpr (Same<P, ApproximateTag>) {
        append_point(t, FloatDPApproximationPoint(values));
    } else {
        FloatDPExactBox box(values.size());
        for (SizeType i = 0; i < values.size(); ++i) {
            const auto& v = values[i];
            if (!is_finite(v.lower_raw()) || !is_finite(v.upper_raw()) || v.lower_raw() > v.upper_raw()) {
                throw std::invalid_argument("STL interval sample must be finite and ordered");
            }
            box[i] = FloatDPExactInterval(v.lower_raw(), v.upper_raw());
        }
        append_box(t, box);
    }
}

template<class P>
const RealSpace& BasicSTLSampledSignal<P>::space() const { return _space; }

template<class P>
SizeType BasicSTLSampledSignal<P>::size() const { return _samples.size(); }

template<class P>
Rational BasicSTLSampledSignal<P>::time(SizeType i) const { return _samples.at(i).time; }

template<class P>
typename BasicSTLSampledSignal<P>::ValueType BasicSTLSampledSignal<P>::value(SizeType i) const {
    stl_require_dp(this->precision());
    return std::get<ValueType>(_samples.at(i).value);
}

template class SampledSignalInterface<ApproximateTag>;
template class SampledSignalInterface<ValidatedTag>;
template class DiscreteTimeSignalInterface<ApproximateTag>;
template class DiscreteTimeSignalInterface<ValidatedTag>;
template class BasicSTLSampledSignal<ApproximateTag>;
template class BasicSTLSampledSignal<ValidatedTag>;

} // namespace Ariadne
