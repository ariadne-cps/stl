/***************************************************************************
 *            src/predicate.cpp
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

/** @file src/predicate.cpp
 *  @brief Construction and compilation of atomic predicates.
 */

#include "stl/predicate.hpp"

#include <stdexcept>

#include "numeric/operators.hpp"

namespace Ariadne {
namespace {
STLComparison comparison_of(const ContinuousPredicate& p) {
    switch (p.code()) {
        case OperatorCode::LT:
            return STLComparison::Less;
        case OperatorCode::LEQ:
            return STLComparison::LessEqual;
        case OperatorCode::GT:
            return STLComparison::Greater;
        case OperatorCode::GEQ:
            return STLComparison::GreaterEqual;
        default:
            throw std::invalid_argument("STL atom requires a single real inequality");
    }
}
RealExpression expression_of(const ContinuousPredicate& p) {
    (void)comparison_of(p);
    return p.cmp1<Real>() - p.cmp2<Real>();
}
const char* comparison_text(STLComparison c) {
    switch (c) {
        case STLComparison::Less:
            return "<";
        case STLComparison::LessEqual:
            return "<=";
        case STLComparison::Greater:
            return ">";
        case STLComparison::GreaterEqual:
            return ">=";
        default:
            throw std::invalid_argument("Unknown STL comparison");
    }
}
STLComparison complement_of(STLComparison c) {
    switch (c) {
        case STLComparison::Less:
            return STLComparison::GreaterEqual;
        case STLComparison::LessEqual:
            return STLComparison::Greater;
        case STLComparison::Greater:
            return STLComparison::LessEqual;
        case STLComparison::GreaterEqual:
            return STLComparison::Less;
        default:
            throw std::invalid_argument("Unknown STL comparison");
    }
}
} // namespace

STLAtomicPredicate::STLAtomicPredicate(const RealExpression& e, STLComparison c)
    : _value(e), _comparison(c) { (void)comparison_text(c); }
STLAtomicPredicate::STLAtomicPredicate(const ContinuousPredicate& p)
    : _value(expression_of(p)), _comparison(comparison_of(p)) {}
STLAtomicPredicate::STLAtomicPredicate(const EffectiveScalarMultivariateFunction& f, STLComparison c)
    : _value(f), _comparison(c) { (void)comparison_text(c); }

Bool STLAtomicPredicate::is_symbolic() const {
    return std::holds_alternative<RealExpression>(_value);
}
const RealExpression& STLAtomicPredicate::expression() const {
    return std::get<RealExpression>(_value);
}
const EffectiveScalarMultivariateFunction& STLAtomicPredicate::function() const {
    return std::get<EffectiveScalarMultivariateFunction>(_value);
}
Set<Identifier> STLAtomicPredicate::variables() const {
    if (is_symbolic()) {
        return arguments(expression());
    }
    return {};
}
EffectiveScalarMultivariateFunction STLAtomicPredicate::margin(const RealSpace& space) const {
    if (is_symbolic()) {
        for (const auto& name: variables()) {
            if (!space.contains(RealVariable(name))) {
                throw std::invalid_argument("STL predicate variable missing from signal space");
            }
        }
    } else if (function().argument_size() != space.dimension()) {
        throw std::invalid_argument("STL positional predicate dimension mismatch");
    }
    const Bool negative = _comparison == STLComparison::Less || _comparison == STLComparison::LessEqual;
    if (is_symbolic()) {
        return make_function(space, negative ? -expression() : expression());
    }
    return negative ? -function() : function();
}
STLAtomicPredicate STLAtomicPredicate::complement() const {
    return is_symbolic() ? STLAtomicPredicate(expression(), complement_of(_comparison))
                         : STLAtomicPredicate(function(), complement_of(_comparison));
}
Bool identical(const STLAtomicPredicate& a, const STLAtomicPredicate& b) {
    if (a.comparison() != b.comparison() || a.is_symbolic() != b.is_symbolic()) {
        return false;
    }
    if (a.is_symbolic()) {
        return identical(a.expression(), b.expression());
    }
    return a.function().pointer() == b.function().pointer();
}
std::ostream& operator<<(std::ostream& os, const STLAtomicPredicate& p) {
    os << '(';
    if (p.is_symbolic()) {
        os << p.expression();
    } else {
        os << p.function();
    }
    return os << ' ' << comparison_text(p.comparison()) << " 0)";
}
} // namespace Ariadne
