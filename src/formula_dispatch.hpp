/***************************************************************************
 *            src/formula_dispatch.hpp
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

/** @file src/formula_dispatch.hpp
 *  @brief Dispatch on the kinds that can be used to construct an STL formula.
 */

#ifndef ARIADNE_STL_FORMULA_DISPATCH_HPP
#define ARIADNE_STL_FORMULA_DISPATCH_HPP

#include <array>
#include <cstddef>
#include <type_traits>
#include <utility>

#include "stl/formula.hpp"

namespace Ariadne::STLFormulaDetail {

inline constexpr std::array formula_kinds{
    STLFormulaKind::TrueConstant,
    STLFormulaKind::FalseConstant,
    STLFormulaKind::Atom,
    STLFormulaKind::Not,
    STLFormulaKind::And,
    STLFormulaKind::Or,
    STLFormulaKind::Always,
    STLFormulaKind::Eventually,
    STLFormulaKind::Until,
    STLFormulaKind::Release,
};

// Node constructors use this check so they can only produce a kind with
// a corresponding dispatch entry.
template<STLFormulaKind Kind>
consteval STLFormulaKind checked_kind() {
    const auto index = static_cast<std::size_t>(Kind);
    static_assert(index < formula_kinds.size() && formula_kinds[index] == Kind);
    return Kind;
}

template<class Visitor, std::size_t... Indices>
consteval auto make_dispatch(std::index_sequence<Indices...>) {
    return std::array{
        +[](Visitor& visit) -> decltype(auto) {
            return visit(std::integral_constant<STLFormulaKind, checked_kind<formula_kinds[Indices]>()>{});
        }...};
}

template<class Visitor>
decltype(auto) dispatch(STLFormulaKind kind, Visitor&& visit) {
    static constexpr auto handlers = make_dispatch<std::remove_reference_t<Visitor>>(
        std::make_index_sequence<formula_kinds.size()>{});
    return handlers.at(static_cast<std::size_t>(kind))(visit);
}

} // namespace Ariadne::STLFormulaDetail

#endif // ARIADNE_STL_FORMULA_DISPATCH_HPP
