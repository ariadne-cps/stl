/***************************************************************************
 *            stl/formula.hpp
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

/** @file stl/formula.hpp
 *  @brief Immutable syntax trees and algebra of bounded future STL.
 */

#ifndef ARIADNE_STL_FORMULA_HPP
#define ARIADNE_STL_FORMULA_HPP

#include <memory>
#include <optional>
#include <vector>

#include "stl/predicate.hpp"
#include "stl/time_interval.hpp"

namespace Ariadne {

/** @brief Node kinds of bounded future Signal Temporal Logic. */
enum class STLFormulaKind { TrueConstant,
                            FalseConstant,
                            Atom,
                            Not,
                            And,
                            Or,
                            Always,
                            Eventually,
                            Until,
                            Release };

/** @brief An immutable formula handle sharing its subformula nodes. */
class STLFormula {
    struct Node;
    std::shared_ptr<const Node> _node;
    explicit STLFormula(std::shared_ptr<const Node>);
    template<STLFormulaKind Kind>
    static STLFormula unary(const STLFormula&, std::optional<STLTimeInterval>);
    template<STLFormulaKind Kind>
    static STLFormula binary(const STLFormula&, const STLFormula&, std::optional<STLTimeInterval>);

  public:
    /** @brief Construct a truth constant. */
    explicit STLFormula(Bool);
    /** @brief Construct an atomic formula. */
    explicit STLFormula(const STLAtomicPredicate&);
    /** @brief Return the root node kind. */
    STLFormulaKind kind() const;
    /** @brief Return the number of immediate subformulas. */
    SizeType arity() const;
    /** @brief Return a child by index. */
    const STLFormula& child(SizeType) const;
    /** @brief Return the atom; throws for nonatomic nodes. */
    const STLAtomicPredicate& atomic_predicate() const;
    /** @brief Return the temporal interval; throws for nontemporal nodes. */
    const STLTimeInterval& interval() const;
    /** @brief Return a stable identity of the shared node, for memoization. */
    const void* node_identity() const;
    /** @brief Return the set of named variables of symbolic atoms. */
    Set<Identifier> variables() const;
    /** @brief Return the precomputed conservative future time horizon sufficient for monitoring. */
    Rational horizon() const;

    friend STLFormula operator!(const STLFormula&);
    friend STLFormula operator&&(const STLFormula&, const STLFormula&);
    friend STLFormula operator||(const STLFormula&, const STLFormula&);
    friend STLFormula always(const STLFormula&, const STLTimeInterval&);
    friend STLFormula eventually(const STLFormula&, const STLTimeInterval&);
    friend STLFormula until(const STLFormula&, const STLFormula&, const STLTimeInterval&);
    friend STLFormula release(const STLFormula&, const STLFormula&, const STLTimeInterval&);
};

/** @brief Construct a true formula. */
STLFormula truth();
/** @brief Construct a false formula. */
STLFormula falsity();
/** @brief Construct a formula from an atomic predicate. */
STLFormula predicate(const STLAtomicPredicate&);
/** @brief Construct a formula from a single symbolic inequality. */
STLFormula predicate(const ContinuousPredicate&);
/** @brief Construct a formula from a symbolic scalar expression compared with zero. */
STLFormula predicate(const RealExpression&, STLComparison);
/** @brief Construct a formula from a positional function compared with zero. */
STLFormula predicate(const EffectiveScalarMultivariateFunction&, STLComparison);
/** @brief Logical negation. */
STLFormula operator!(const STLFormula&);
/** @brief Logical conjunction. */
STLFormula operator&&(const STLFormula&, const STLFormula&);
/** @brief Logical disjunction. */
STLFormula operator||(const STLFormula&, const STLFormula&);
/** @brief Logical implication. */
STLFormula implies(const STLFormula&, const STLFormula&);
/** @brief Bounded globally operator. */
STLFormula always(const STLFormula&, const STLTimeInterval&);
/** @brief Bounded eventually operator. */
STLFormula eventually(const STLFormula&, const STLTimeInterval&);
/** @brief Bounded until operator. */
STLFormula until(const STLFormula&, const STLFormula&, const STLTimeInterval&);
/** @brief Bounded release, the dual of until. */
STLFormula release(const STLFormula&, const STLFormula&, const STLTimeInterval&);

/** @brief Standard literature notation for always. */
inline STLFormula G(const STLFormula& phi, const STLTimeInterval& i) { return always(phi, i); }
/** @brief Standard literature notation for eventually. */
inline STLFormula F(const STLFormula& phi, const STLTimeInterval& i) { return eventually(phi, i); }
/** @brief Standard literature notation for until. */
inline STLFormula U(const STLFormula& phi, const STLFormula& psi, const STLTimeInterval& i) { return until(phi, psi, i); }
/** @brief Standard literature notation for release. */
inline STLFormula R(const STLFormula& phi, const STLFormula& psi, const STLTimeInterval& i) { return release(phi, psi, i); }

/** @brief Test structural, not general semantic, equivalence. */
Bool identical(const STLFormula&, const STLFormula&);
/** @brief Push negation to atomic predicates and constants, preserving shared subformulas per polarity. */
STLFormula negation_normal_form(const STLFormula&);
/** @brief Print a formula using G, F, U and R notation. */
std::ostream& operator<<(std::ostream&, const STLFormula&);

} // namespace Ariadne

#endif // ARIADNE_STL_FORMULA_HPP
