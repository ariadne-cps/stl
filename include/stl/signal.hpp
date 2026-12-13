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
 *  @brief Named sampled signals with exact timestamps.
 */

#ifndef ARIADNE_STL_SIGNAL_HPP
#define ARIADNE_STL_SIGNAL_HPP

#include <vector>

#include "algebra/vector.hpp"
#include "numeric/numeric.hpp"
#include "symbolic/space.hpp"

namespace Ariadne {

/** @brief A finite sampled signal with a fixed coordinate space and no interpolation. */
template<class X>
class BasicSTLSampledSignal {
    RealSpace _space;
    std::vector<Rational> _times;
    std::vector<Vector<X>> _values;

  public:
    /** @brief Construct an empty signal on the specified ordered space. */
    explicit BasicSTLSampledSignal(const RealSpace& space) : _space(space) {}
    /** @brief Append a finite sample with a strictly increasing exact timestamp. */
    void append(const Rational& time, const Vector<X>& values);
    /** @brief Return the ordered coordinate space. */
    const RealSpace& space() const { return _space; }
    /** @brief Return the number of coordinates. */
    SizeType dimension() const { return _space.dimension(); }
    /** @brief Return the number of samples. */
    SizeType size() const { return _times.size(); }
    /** @brief Test whether no samples are present. */
    Bool empty() const { return _times.empty(); }
    /** @brief Return the exact timestamp of a sample. */
    const Rational& time(SizeType i) const { return _times.at(i); }
    /** @brief Return the values of a sample. */
    const Vector<X>& values(SizeType i) const { return _values.at(i); }
    /** @brief Return the index of a timestamp; throws if it is not sampled. */
    SizeType index(const Rational& time) const;
};

/** @brief Approximate sampled signal, with binary64 approximate values. */
using STLSampledSignal = BasicSTLSampledSignal<FloatDPApproximation>;
/** @brief Sampled signal enclosing all admissible values at each timestamp. */
using ValidatedSTLSampledSignal = BasicSTLSampledSignal<FloatDPBounds>;

extern template class BasicSTLSampledSignal<FloatDPApproximation>;
extern template class BasicSTLSampledSignal<FloatDPBounds>;

} // namespace Ariadne

#endif // ARIADNE_STL_SIGNAL_HPP
