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
#include "function/taylor_model.hpp"

#include <stdexcept>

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
} // namespace

ValidatedEuclideanCompactSet stl_compact_set(const FloatDPExactBox& box) {
    check_box(FloatDPUpperBox(box));
    return ValidatedEuclideanCompactSet(static_cast<const ValidatedEuclideanCompactSetInterface*>(new STLBoxSet(box)));
}

FloatDPBounds stl_observation_range(const EffectiveScalarMultivariateFunction& f, const ValidatedEuclideanCompactSet& set) {
    if (f.argument_size() != set.dimension()) { throw std::invalid_argument("STL observation dimension mismatch"); }
    const auto box = set.bounding_box();
    if (box.dimension() != set.dimension()) { throw std::invalid_argument("STL bounding box dimension mismatch"); }
    check_box(box);
    Vector<FloatDPBounds> bounds(box.dimension(), FloatDPBounds(0, dp));
    for (SizeType i = 0; i < box.dimension(); ++i) {
        bounds[i] = FloatDPBounds(box[i].lower_bound().raw(), box[i].upper_bound().raw());
    }
    return f(bounds);
}

template<class P>
typename STLSignalTraits<P>::ScalarType
SampledSignalInterface<P>::evaluate_range(const EffectiveScalarMultivariateFunction& f, SizeType i) const {
    if constexpr (Same<P, ApproximateTag>) {
        const auto point = value(i);
        if (point.dimension() != dimension() || f.argument_size() != dimension()) {
            throw std::invalid_argument("STL observation dimension mismatch");
        }
        return f(point.vector());
    } else {
        const auto set = value(i);
        if (set.dimension() != dimension()) { throw std::invalid_argument("STL signal dimension mismatch"); }
        return stl_observation_range(f, set);
    }
}

template<class P>
SizeType SampledSignalInterface<P>::index(const Rational& t) const {
    if (!is_finite(t)) { throw std::invalid_argument("STL evaluation time must be finite"); }
    SizeType lower = 0, upper = size();
    while (lower < upper) {
        const SizeType middle = lower + (upper - lower) / 2;
        if (time(middle) < t) { lower = middle + 1; }
        else { upper = middle; }
    }
    if (lower == size()) { throw std::invalid_argument("STL evaluation time is not a sample"); }
    if (time(lower) != t) { throw std::invalid_argument("STL evaluation time is not a sample"); }
    return lower;
}

template<class P>
Integer DiscreteTimeSignalInterface<P>::step(SizeType i) const {
    if (i >= this->size()) { throw std::out_of_range("STL discrete signal step index"); }
    return first_step() + Integer(i);
}

FloatDPBounds ContinuousTimeSignalInterface<ValidatedTag>::evaluate_range(
        const EffectiveScalarMultivariateFunction& f, const Rational& t) const {
    check_time(domain(), t);
    const auto set = evaluate(t);
    if (set.dimension() != space().dimension()) { throw std::invalid_argument("STL signal dimension mismatch"); }
    return stl_observation_range(f, set);
}
FloatDPBounds ContinuousTimeSignalInterface<ValidatedTag>::evaluate_range(
        const EffectiveScalarMultivariateFunction& f, const RationalInterval& time) const {
    const auto d = domain();
    if (time.lower_bound() > time.upper_bound()) { throw std::invalid_argument("Empty STL time interval"); }
    check_time(d, time.lower_bound());
    check_time(d, time.upper_bound());
    const auto set = range(time);
    if (set.dimension() != space().dimension()) { throw std::invalid_argument("STL signal dimension mismatch"); }
    return stl_observation_range(f, set);
}

FunctionalContinuousTimeSignal<ApproximateTag>::FunctionalContinuousTimeSignal(
        const RealSpace& space, const RationalInterval& domain, Evaluator evaluator)
    : _space(space), _domain(domain), _evaluate(std::move(evaluator)) {
    check_domain(domain);
    if (!_evaluate) { throw std::invalid_argument("Missing STL point evaluator"); }
}
FloatDPApproximationPoint FunctionalContinuousTimeSignal<ApproximateTag>::evaluate(const Rational& t) const {
    check_time(_domain, t);
    auto point = _evaluate(t);
    if (point.dimension() != _space.dimension()) { throw std::invalid_argument("STL signal dimension mismatch"); }
    for (SizeType i = 0; i < point.dimension(); ++i) {
        if (!is_finite(point[i].raw())) { throw std::invalid_argument("STL point must be finite"); }
    }
    return point;
}
FunctionalContinuousTimeSignal<ValidatedTag>::FunctionalContinuousTimeSignal(
        const RealSpace& space, const RationalInterval& domain, Evaluator evaluator, RangeEvaluator range_evaluator)
    : _space(space), _domain(domain), _evaluate(std::move(evaluator)), _range(std::move(range_evaluator)) {
    check_domain(domain);
    if (!_evaluate || !_range) { throw std::invalid_argument("Missing STL enclosure evaluator"); }
}
ValidatedEuclideanCompactSet FunctionalContinuousTimeSignal<ValidatedTag>::evaluate(const Rational& t) const {
    check_time(_domain, t);
    auto set = _evaluate(t);
    if (set.dimension() != _space.dimension()) { throw std::invalid_argument("STL signal dimension mismatch"); }
    return set;
}
ValidatedEuclideanCompactSet FunctionalContinuousTimeSignal<ValidatedTag>::range(const RationalInterval& time) const {
    check_domain(time);
    check_time(_domain, time.lower_bound());
    check_time(_domain, time.upper_bound());
    auto set = _range(time);
    if (set.dimension() != _space.dimension()) { throw std::invalid_argument("STL signal dimension mismatch"); }
    return set;
}

template<class P>
void BasicSTLSampledSignal<P>::append_value(const Rational& t, const ValueType& value) {
    if (!is_finite(t)) {
        throw std::invalid_argument("STL timestamps must be finite");
    }
    // Rational comparisons return Boolean, whose logical operators are not short-circuiting.
    if (!_times.empty()) {
        if (t <= _times.back()) {
            throw std::invalid_argument("STL timestamps must be strictly increasing");
        }
    }
    if (value.dimension() != this->dimension()) { throw std::invalid_argument("STL sample dimension mismatch"); }
    if constexpr (Same<P, ApproximateTag>) {
        for (SizeType i = 0; i < value.dimension(); ++i) {
            if (!is_finite(value[i].raw())) { throw std::invalid_argument("STL point must be finite"); }
        }
    } else {
        const auto box = value.bounding_box();
        if (box.dimension() != value.dimension()) { throw std::invalid_argument("STL bounding box dimension mismatch"); }
        check_box(box);
    }
    _values.push_back(value);
    try { _times.push_back(t); }
    catch (...) { _values.pop_back(); throw; }
}

template<class P>
void BasicSTLSampledSignal<P>::append_point(const Rational& t, const FloatDPApproximationPoint& point)
    requires Same<P, ApproximateTag> { append_value(t, point); }

template<class P>
void BasicSTLSampledSignal<P>::append_set(const Rational& t, const ValidatedEuclideanCompactSet& set)
    requires Same<P, ValidatedTag> { append_value(t, set); }

template<class P>
void BasicSTLSampledSignal<P>::append_box(const Rational& t, const FloatDPExactBox& box)
    requires Same<P, ValidatedTag> { append_set(t, stl_compact_set(box)); }

template<class P>
void BasicSTLSampledSignal<P>::append(const Rational& t, const Vector<ScalarType>& values) {
    if (values.size() != this->dimension()) { throw std::invalid_argument("STL sample dimension mismatch"); }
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

template class SampledSignalInterface<ApproximateTag>;
template class SampledSignalInterface<ValidatedTag>;
template class DiscreteTimeSignalInterface<ApproximateTag>;
template class DiscreteTimeSignalInterface<ValidatedTag>;
template class BasicSTLSampledSignal<ApproximateTag>;
template class BasicSTLSampledSignal<ValidatedTag>;

} // namespace Ariadne
