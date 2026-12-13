/***************************************************************************
 *            stl/predicate.hpp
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

/** @file stl/predicate.hpp
 *  @brief Symbolic and functional STL atomic predicates.
 */

#ifndef ARIADNE_STL_PREDICATE_HPP
#define ARIADNE_STL_PREDICATE_HPP

#include <variant>

#include "function/function.hpp"
#include "symbolic/expression.hpp"
#include "symbolic/space.hpp"

namespace Ariadne {

/** @brief Comparison of a scalar expression or function with zero. */
enum class STLComparison { Less,
                           LessEqual,
                           Greater,
                           GreaterEqual };

/** @brief An atomic predicate, preserving the strictness of its relation. */
class STLAtomicPredicate {
    std::variant<RealExpression, EffectiveScalarMultivariateFunction> _value;
    STLComparison _comparison;

  public:
    /** @brief Construct from a symbolic scalar margin and a comparison with zero. */
    STLAtomicPredicate(const RealExpression&, STLComparison);
    /** @brief Construct from a single real comparison, preserving strictness. */
    explicit STLAtomicPredicate(const ContinuousPredicate&);
    /** @brief Construct from a positional scalar function and comparison with zero. */
    STLAtomicPredicate(const EffectiveScalarMultivariateFunction&, STLComparison);

    /** @brief Return the original comparison with zero. */
    STLComparison comparison() const { return _comparison; }
    /** @brief Test whether the predicate is represented symbolically. */
    Bool is_symbolic() const;
    /** @brief Return the symbolic expression; throws for positional functions. */
    const RealExpression& expression() const;
    /** @brief Return the positional function; throws for symbolic expressions. */
    const EffectiveScalarMultivariateFunction& function() const;
    /** @brief Return named symbolic arguments; positional functions have no names. */
    Set<Identifier> variables() const;
    /** @brief Compile to a margin with positive sign on the satisfying side. */
    EffectiveScalarMultivariateFunction margin(const RealSpace&) const;
    /** @brief Construct the logical complement, including the zero boundary. */
    STLAtomicPredicate complement() const;

    /** @brief Test structural identity (function handles use pointer identity). */
    friend Bool identical(const STLAtomicPredicate&, const STLAtomicPredicate&);
    /** @brief Print the predicate. */
    friend std::ostream& operator<<(std::ostream&, const STLAtomicPredicate&);
};

/** @brief Test structural identity of atomic predicates. */
Bool identical(const STLAtomicPredicate&, const STLAtomicPredicate&);

} // namespace Ariadne

#endif // ARIADNE_STL_PREDICATE_HPP
