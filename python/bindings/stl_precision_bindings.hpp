/***************************************************************************
 *            python/bindings/stl_precision_bindings.hpp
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

/** @file python/bindings/stl_precision_bindings.hpp
 *  @brief Lossless conversion of STL precision descriptors and native values.
 */

#ifndef ARIADNE_STL_PRECISION_BINDINGS_HPP
#define ARIADNE_STL_PRECISION_BINDINGS_HPP

#include "pybind11.hpp"
#include "stl/precision.hpp"

namespace Ariadne::STLPython {

inline STLPrecision precision_from_python(const pybind11::handle& value) {
    if (pybind11::isinstance<DoublePrecision>(value)) {
        return pybind11::cast<DoublePrecision>(value);
    }
    if (pybind11::isinstance<MultiplePrecision>(value)) {
        return pybind11::cast<MultiplePrecision>(value);
    }
    throw pybind11::type_error("Expected DoublePrecision or MultiplePrecision");
}

template<class... X>
pybind11::object native_to_python(const std::variant<X...>& value) {
    return std::visit([](const auto& concrete) {
        return pybind11::cast(concrete, pybind11::return_value_policy::copy);
    },
                      value);
}

} // namespace Ariadne::STLPython

#endif // ARIADNE_STL_PRECISION_BINDINGS_HPP
