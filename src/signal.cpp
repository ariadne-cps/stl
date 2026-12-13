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
 *  @brief Sample validation and exact timestamp lookup.
 */

#include "stl/signal.hpp"

#include <algorithm>
#include <stdexcept>

namespace Ariadne {
namespace {
Bool finite_sample(const FloatDPApproximation& x) { return is_finite(x.raw()); }
Bool finite_sample(const FloatDPBounds& x) {
    return is_finite(x.lower_raw()) && is_finite(x.upper_raw()) && x.lower_raw() <= x.upper_raw();
}
} // namespace
template<class X>
void BasicSTLSampledSignal<X>::append(const Rational& t, const Vector<X>& values) {
    if (!is_finite(t) || (!_times.empty() && t <= _times.back())) {
        throw std::invalid_argument("STL timestamps must be finite and strictly increasing");
    }
    if (values.size() != dimension()) { throw std::invalid_argument("STL sample dimension mismatch"); }
    for (SizeType i = 0; i < values.size(); ++i) {
        if (!finite_sample(values[i])) { throw std::invalid_argument("STL sample must have finite ordered values"); }
    }
    _values.push_back(values);
    try { _times.push_back(t); }
    catch (...) { _values.pop_back(); throw; }
}
template<class X>
SizeType BasicSTLSampledSignal<X>::index(const Rational& t) const {
    if (!is_finite(t)) { throw std::invalid_argument("STL evaluation time must be finite"); }
    const auto it = std::lower_bound(_times.begin(), _times.end(), t);
    if (it == _times.end() || *it != t) { throw std::invalid_argument("STL evaluation time is not a sample"); }
    return static_cast<SizeType>(it - _times.begin());
}
template class BasicSTLSampledSignal<FloatDPApproximation>;
template class BasicSTLSampledSignal<FloatDPBounds>;
} // namespace Ariadne
