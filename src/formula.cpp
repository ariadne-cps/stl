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

#include <stdexcept>
#include <utility>

namespace Ariadne {
struct STLFormula::Node {
    STLFormulaKind kind;
    std::optional<STLAtomicPredicate> atom;
    std::optional<STLTimeInterval> interval;
    std::vector<STLFormula> children;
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
    return STLFormula(std::make_shared<Node>(Node{kind, {}, interval, {a, b}}));
}
STLFormulaKind STLFormula::kind() const { return _node->kind; }
SizeType STLFormula::arity() const { return _node->children.size(); }
const STLFormula& STLFormula::child(SizeType i) const { return _node->children.at(i); }
const STLAtomicPredicate& STLFormula::atomic_predicate() const { return _node->atom.value(); }
const STLTimeInterval& STLFormula::interval() const { return _node->interval.value(); }
const void* STLFormula::node_identity() const { return _node.get(); }
Set<Identifier> STLFormula::variables() const {
    Set<Identifier> result;
    if (kind() == STLFormulaKind::Atom) { return atomic_predicate().variables(); }
    for (SizeType i = 0; i < arity(); ++i) {
        for (const auto& name : child(i).variables()) { result.insert(name); }
    }
    return result;
}
Rational STLFormula::horizon() const {
    Rational h(0);
    for (SizeType i = 0; i < arity(); ++i) { h = max(h, child(i).horizon()); }
    if (_node->interval) { h = h + interval().upper(); }
    return h;
}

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
STLFormula nnf(const STLFormula& f, Bool negated) {
    switch (f.kind()) {
        case STLFormulaKind::TrueConstant: return negated ? falsity() : truth();
        case STLFormulaKind::FalseConstant: return negated ? truth() : falsity();
        case STLFormulaKind::Atom: return negated ? predicate(f.atomic_predicate().complement()) : f;
        case STLFormulaKind::Not: return nnf(f.child(0), !negated);
        case STLFormulaKind::And: return negated ? nnf(f.child(0), true) || nnf(f.child(1), true)
                                                : nnf(f.child(0), false) && nnf(f.child(1), false);
        case STLFormulaKind::Or: return negated ? nnf(f.child(0), true) && nnf(f.child(1), true)
                                               : nnf(f.child(0), false) || nnf(f.child(1), false);
        case STLFormulaKind::Always: return negated ? F(nnf(f.child(0), true), f.interval()) : G(nnf(f.child(0), false), f.interval());
        case STLFormulaKind::Eventually: return negated ? G(nnf(f.child(0), true), f.interval()) : F(nnf(f.child(0), false), f.interval());
        case STLFormulaKind::Until: return negated ? R(nnf(f.child(0), true), nnf(f.child(1), true), f.interval())
                                                 : U(nnf(f.child(0), false), nnf(f.child(1), false), f.interval());
        case STLFormulaKind::Release: return negated ? U(nnf(f.child(0), true), nnf(f.child(1), true), f.interval())
                                                   : R(nnf(f.child(0), false), nnf(f.child(1), false), f.interval());
        default: throw std::logic_error("Unknown STL formula node");
    }
}
} // namespace
Bool identical(const STLFormula& a, const STLFormula& b) {
    if (a.node_identity() == b.node_identity()) { return true; }
    if (a.kind() != b.kind() || a.arity() != b.arity()) { return false; }
    if (a.kind() == STLFormulaKind::Atom) { return identical(a.atomic_predicate(), b.atomic_predicate()); }
    if (temporal(a.kind()) && !(a.interval() == b.interval())) { return false; }
    for (SizeType i = 0; i < a.arity(); ++i) {
        if (!identical(a.child(i), b.child(i))) { return false; }
    }
    return true;
}
STLFormula negation_normal_form(const STLFormula& f) { return nnf(f, false); }
std::ostream& operator<<(std::ostream& os, const STLFormula& f) {
    switch (f.kind()) {
        case STLFormulaKind::TrueConstant: return os << "true";
        case STLFormulaKind::FalseConstant: return os << "false";
        case STLFormulaKind::Atom: return os << f.atomic_predicate();
        case STLFormulaKind::Not: return os << "!(" << f.child(0) << ')';
        case STLFormulaKind::And: return os << '(' << f.child(0) << " && " << f.child(1) << ')';
        case STLFormulaKind::Or: return os << '(' << f.child(0) << " || " << f.child(1) << ')';
        case STLFormulaKind::Always: return os << 'G' << f.interval() << '(' << f.child(0) << ')';
        case STLFormulaKind::Eventually: return os << 'F' << f.interval() << '(' << f.child(0) << ')';
        case STLFormulaKind::Until: return os << '(' << f.child(0) << " U" << f.interval() << ' ' << f.child(1) << ')';
        case STLFormulaKind::Release: return os << '(' << f.child(0) << " R" << f.interval() << ' ' << f.child(1) << ')';
        default: throw std::logic_error("Unknown STL formula node");
    }
}
} // namespace Ariadne
