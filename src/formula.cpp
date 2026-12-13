/***************************************************************************
 *            src/formula.cpp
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

/** @file src/formula.cpp
 *  @brief STL syntax tree and formula transformations.
 */

#include "stl/formula.hpp"

#include <map>
#include <set>
#include <stdexcept>
#include <utility>

namespace Ariadne {
struct STLFormula::Node {
    STLFormulaKind kind;
    std::optional<STLAtomicPredicate> atom;
    std::optional<STLTimeInterval> interval;
    std::vector<STLFormula> children;
    Rational horizon;

    Node(STLFormulaKind k, std::optional<STLAtomicPredicate> p,
         std::optional<STLTimeInterval> i, std::vector<STLFormula> c)
        : kind(k), atom(std::move(p)), interval(std::move(i)), children(std::move(c)), horizon(0) {
        for (const auto& child: children) {
            horizon = max(horizon, child.horizon());
        }
        if (interval) {
            horizon = horizon + interval->upper();
        }
    }
};

STLFormula::STLFormula(std::shared_ptr<const Node> node) : _node(std::move(node)) {}
STLFormula::STLFormula(Bool value)
    : STLFormula(std::make_shared<Node>(Node{value ? STLFormulaKind::TrueConstant : STLFormulaKind::FalseConstant, {}, {}, {}})) {}
STLFormula::STLFormula(const STLAtomicPredicate& atom)
    : STLFormula(std::make_shared<Node>(Node{STLFormulaKind::Atom, atom, {}, {}})) {}
STLFormula STLFormula::unary(STLFormulaKind kind, const STLFormula& a, std::optional<STLTimeInterval> interval) {
    return STLFormula(std::make_shared<Node>(Node{kind, {}, interval, {a}}));
}
STLFormula STLFormula::binary(STLFormulaKind kind, const STLFormula& a, const STLFormula& b, std::optional<STLTimeInterval> interval) {
    return STLFormula(std::make_shared<Node>(Node{
        kind, {},
         interval, {a, b}
    }));
}
STLFormulaKind STLFormula::kind() const { return _node->kind; }
SizeType STLFormula::arity() const { return _node->children.size(); }
const STLFormula& STLFormula::child(SizeType i) const { return _node->children.at(i); }
const STLAtomicPredicate& STLFormula::atomic_predicate() const { return _node->atom.value(); }
const STLTimeInterval& STLFormula::interval() const { return _node->interval.value(); }
const void* STLFormula::node_identity() const { return _node.get(); }
Set<Identifier> STLFormula::variables() const {
    Set<Identifier> result;
    std::set<const void*> visited;
    std::vector<STLFormula> pending{*this};
    while (!pending.empty()) {
        const auto f = pending.back();
        pending.pop_back();
        if (!visited.insert(f.node_identity()).second) {
            continue;
        }
        if (f.kind() == STLFormulaKind::Atom) {
            for (const auto& name: f.atomic_predicate().variables()) {
                result.insert(name);
            }
        }
        for (SizeType i = 0; i < f.arity(); ++i) {
            pending.push_back(f.child(i));
        }
    }
    return result;
}
Rational STLFormula::horizon() const { return _node->horizon; }

STLFormula truth() { return STLFormula(true); }
STLFormula falsity() { return STLFormula(false); }
STLFormula predicate(const STLAtomicPredicate& p) { return STLFormula(p); }
STLFormula predicate(const ContinuousPredicate& p) { return predicate(STLAtomicPredicate(p)); }
STLFormula predicate(const RealExpression& e, STLComparison c) { return predicate(STLAtomicPredicate(e, c)); }
STLFormula predicate(const EffectiveScalarMultivariateFunction& f, STLComparison c) { return predicate(STLAtomicPredicate(f, c)); }
STLFormula operator!(const STLFormula& a) { return STLFormula::unary(STLFormulaKind::Not, a, {}); }
STLFormula operator&&(const STLFormula& a, const STLFormula& b) { return STLFormula::binary(STLFormulaKind::And, a, b, {}); }
STLFormula operator||(const STLFormula& a, const STLFormula& b) { return STLFormula::binary(STLFormulaKind::Or, a, b, {}); }
STLFormula implies(const STLFormula& a, const STLFormula& b) { return !a || b; }
STLFormula always(const STLFormula& a, const STLTimeInterval& i) { return STLFormula::unary(STLFormulaKind::Always, a, i); }
STLFormula eventually(const STLFormula& a, const STLTimeInterval& i) { return STLFormula::unary(STLFormulaKind::Eventually, a, i); }
STLFormula until(const STLFormula& a, const STLFormula& b, const STLTimeInterval& i) { return STLFormula::binary(STLFormulaKind::Until, a, b, i); }
STLFormula release(const STLFormula& a, const STLFormula& b, const STLTimeInterval& i) { return STLFormula::binary(STLFormulaKind::Release, a, b, i); }

namespace {
Bool temporal(STLFormulaKind k) {
    return k == STLFormulaKind::Always || k == STLFormulaKind::Eventually ||
           k == STLFormulaKind::Until || k == STLFormulaKind::Release;
}
// Each source node can appear under either polarity. Cache separately so
// negation does not destroy sharing or conflate distinct transformations.
class NormalForm {
    std::map<const void*, STLFormula> _positive;
    std::map<const void*, STLFormula> _negative;

    STLFormula compute(const STLFormula& f, bool negated) {
        switch (f.kind()) {
            case STLFormulaKind::TrueConstant:
                return negated ? falsity() : truth();
            case STLFormulaKind::FalseConstant:
                return negated ? truth() : falsity();
            case STLFormulaKind::Atom:
                return negated ? predicate(f.atomic_predicate().complement()) : f;
            case STLFormulaKind::Not:
                return transform(f.child(0), !negated);
            case STLFormulaKind::And:
                return negated ? transform(f.child(0), true) || transform(f.child(1), true)
                               : transform(f.child(0), false) && transform(f.child(1), false);
            case STLFormulaKind::Or:
                return negated ? transform(f.child(0), true) && transform(f.child(1), true)
                               : transform(f.child(0), false) || transform(f.child(1), false);
            case STLFormulaKind::Always:
                return negated ? F(transform(f.child(0), true), f.interval()) : G(transform(f.child(0), false), f.interval());
            case STLFormulaKind::Eventually:
                return negated ? G(transform(f.child(0), true), f.interval()) : F(transform(f.child(0), false), f.interval());
            case STLFormulaKind::Until:
                return negated ? R(transform(f.child(0), true), transform(f.child(1), true), f.interval())
                               : U(transform(f.child(0), false), transform(f.child(1), false), f.interval());
            case STLFormulaKind::Release:
                return negated ? U(transform(f.child(0), true), transform(f.child(1), true), f.interval())
                               : R(transform(f.child(0), false), transform(f.child(1), false), f.interval());
        }
        // Keep the switch exhaustive so newly introduced kinds require a case.
        throw std::logic_error("Unknown STL formula node");
    }

  public:
    STLFormula transform(const STLFormula& f, bool negated) {
        auto& cache = negated ? _negative : _positive;
        const auto found = cache.find(f.node_identity());
        if (found != cache.end()) {
            return found->second;
        }
        return cache.emplace(f.node_identity(), compute(f, negated)).first->second;
    }
};
} // namespace
Bool identical(const STLFormula& a, const STLFormula& b) {
    std::map<const void*, std::set<const void*>> visited;
    std::vector<std::pair<STLFormula, STLFormula>> pending{
        {a, b}
    };
    while (!pending.empty()) {
        const auto pair = pending.back();
        pending.pop_back();
        const auto& lhs = pair.first;
        const auto& rhs = pair.second;
        if (lhs.node_identity() == rhs.node_identity()) {
            continue;
        }
        if (!visited[lhs.node_identity()].insert(rhs.node_identity()).second) {
            continue;
        }
        // Each node kind has a fixed arity, guaranteed by its private construction.
        if (lhs.kind() != rhs.kind()) {
            return false;
        }
        if (lhs.kind() == STLFormulaKind::Atom) {
            if (!identical(lhs.atomic_predicate(), rhs.atomic_predicate())) {
                return false;
            }
        }
        if (temporal(lhs.kind())) {
            if (!(lhs.interval() == rhs.interval())) {
                return false;
            }
        }
        for (SizeType i = 0; i < lhs.arity(); ++i) {
            pending.emplace_back(lhs.child(i), rhs.child(i));
        }
    }
    return true;
}
STLFormula negation_normal_form(const STLFormula& f) { return NormalForm().transform(f, false); }
std::ostream& operator<<(std::ostream& os, const STLFormula& f) {
    switch (f.kind()) {
        case STLFormulaKind::TrueConstant:
            return os << "true";
        case STLFormulaKind::FalseConstant:
            return os << "false";
        case STLFormulaKind::Atom:
            return os << f.atomic_predicate();
        case STLFormulaKind::Not:
            return os << "!(" << f.child(0) << ')';
        case STLFormulaKind::And:
            return os << '(' << f.child(0) << " && " << f.child(1) << ')';
        case STLFormulaKind::Or:
            return os << '(' << f.child(0) << " || " << f.child(1) << ')';
        case STLFormulaKind::Always:
            return os << 'G' << f.interval() << '(' << f.child(0) << ')';
        case STLFormulaKind::Eventually:
            return os << 'F' << f.interval() << '(' << f.child(0) << ')';
        case STLFormulaKind::Until:
            return os << '(' << f.child(0) << " U" << f.interval() << ' ' << f.child(1) << ')';
        case STLFormulaKind::Release:
            return os << '(' << f.child(0) << " R" << f.interval() << ' ' << f.child(1) << ')';
    }
    // Keep the switch exhaustive so newly introduced kinds require a case.
    throw std::logic_error("Unknown STL formula node");
}
} // namespace Ariadne
