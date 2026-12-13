/***************************************************************************
 *            src/monitor.cpp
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

/** @file src/monitor.cpp
 *  @brief Reference sampled STL monitoring with memoized subformula evaluations.
 */

#include "stl/monitor.hpp"

#include <map>
#include <stdexcept>

namespace Ariadne {
namespace {

template<class X> struct MonitorTraits;
template<> struct MonitorTraits<FloatDPApproximation> {
    using Truth = Bool;
    static Truth classify(const FloatDPApproximation& x, Bool strict) {
        if (is_nan(x.raw())) { throw std::domain_error("Undefined STL predicate value"); }
        return strict ? x.raw() > 0 : x.raw() >= 0;
    }
};
template<> struct MonitorTraits<FloatDPBounds> {
    using Truth = ValidatedKleenean;
    static Truth classify(const FloatDPBounds& x, Bool strict) {
        if (is_nan(x.lower_raw()) || is_nan(x.upper_raw()) || x.lower_raw() > x.upper_raw()) {
            throw std::domain_error("Undefined STL predicate enclosure");
        }
        if (strict ? x.lower_raw() > 0 : x.lower_raw() >= 0) { return Truth(true); }
        if (strict ? x.upper_raw() <= 0 : x.upper_raw() < 0) { return Truth(false); }
        return Truth(LogicalValue::INDETERMINATE);
    }
};

template<class P>
class SampleMonitor {
  public:
    using X = typename STLSignalTraits<P>::ScalarType;
    using Truth = typename MonitorTraits<X>::Truth;
    struct Result { Truth satisfaction; X margin; };

  private:
    const SampledSignalInterface<P>& _signal;
    std::map<const void*, std::map<SizeType, Result>> _cache;
    std::map<const STLAtomicPredicate*, EffectiveScalarMultivariateFunction> _functions;

    static Result constant(Bool value) {
        const FloatDP infinity = FloatDP::inf(dp);
        return {Truth(value), X(value ? infinity : -infinity)};
    }
    static Result negation(const Result& a) { return {!a.satisfaction, -a.margin}; }
    static Result conjunction(const Result& a, const Result& b) {
        return {a.satisfaction && b.satisfaction, min(a.margin, b.margin)};
    }
    static Result disjunction(const Result& a, const Result& b) {
        return {a.satisfaction || b.satisfaction, max(a.margin, b.margin)};
    }

    Result atom(const STLAtomicPredicate& p, SizeType i) {
        auto it = _functions.find(&p);
        if (it == _functions.end()) { it = _functions.emplace(&p, p.margin(_signal.space())).first; }
        const X value = _signal.evaluate_range(it->second, i);
        const Bool strict = p.comparison() == STLComparison::Less || p.comparison() == STLComparison::Greater;
        return {MonitorTraits<X>::classify(value, strict), value};
    }

    Result unary_temporal(const STLFormula& f, SizeType i, Bool globally) {
        auto r = constant(globally);
        const auto& t = _signal.time(i);
        const Rational begin = t + f.interval().lower();
        const Rational end = t + f.interval().upper();
        for (SizeType j = i; j < _signal.size(); ++j) {
            if (_signal.time(j) > end) { break; }
            if (_signal.time(j) < begin) { continue; }
            const auto v = evaluate(f.child(0), j);
            r = globally ? conjunction(r, v) : disjunction(r, v);
        }
        return r;
    }

    Result until_or_release(const STLFormula& f, SizeType i, Bool dual) {
        auto answer = constant(false);
        auto prefix = constant(true);
        const auto& t = _signal.time(i);
        const Rational begin = t + f.interval().lower();
        const Rational end = t + f.interval().upper();
        // Inclusive prefix [t, witness], matching the safety-at-arrival convention.
        for (SizeType j = i; j < _signal.size(); ++j) {
            if (_signal.time(j) > end) { break; }
            auto a = evaluate(f.child(0), j);
            if (dual) { a = negation(a); }
            prefix = conjunction(prefix, a);
            if (_signal.time(j) < begin) { continue; }
            auto b = evaluate(f.child(1), j);
            if (dual) { b = negation(b); }
            answer = disjunction(answer, conjunction(prefix, b));
        }
        return dual ? negation(answer) : answer;
    }

    Result compute(const STLFormula& f, SizeType i) {
        switch (f.kind()) {
            case STLFormulaKind::True: return constant(true);
            case STLFormulaKind::False: return constant(false);
            case STLFormulaKind::Atom: return atom(f.atomic_predicate(), i);
            case STLFormulaKind::Not: return negation(evaluate(f.child(0), i));
            case STLFormulaKind::And: return conjunction(evaluate(f.child(0), i), evaluate(f.child(1), i));
            case STLFormulaKind::Or: return disjunction(evaluate(f.child(0), i), evaluate(f.child(1), i));
            case STLFormulaKind::Always: return unary_temporal(f, i, true);
            case STLFormulaKind::Eventually: return unary_temporal(f, i, false);
            case STLFormulaKind::Until: return until_or_release(f, i, false);
            case STLFormulaKind::Release: return until_or_release(f, i, true);
            default: throw std::logic_error("Unknown STL formula node");
        }
    }

  public:
    explicit SampleMonitor(const SampledSignalInterface<P>& signal) : _signal(signal) {}
    Result evaluate(const STLFormula& f, SizeType i) {
        auto& table = _cache[f.node_identity()];
        const auto found = table.find(i);
        if (found != table.end()) { return found->second; }
        return table.emplace(i, compute(f, i)).first->second;
    }
    Result at(const STLFormula& f, const Rational& t) {
        const SizeType i = _signal.index(t);
        if (t + f.horizon() > _signal.time(_signal.size() - 1)) {
            throw std::invalid_argument("Insufficient sampled signal horizon for STL formula");
        }
        return evaluate(f, i);
    }
    std::vector<Truth> truths(const STLFormula& f) {
        std::vector<Truth> result;
        const Rational h = f.horizon();
        for (SizeType i = 0; i < _signal.size(); ++i) {
            if (_signal.time(i) + h > _signal.time(_signal.size() - 1)) { break; }
            result.push_back(evaluate(f, i).satisfaction);
        }
        return result;
    }
    std::vector<X> margins(const STLFormula& f) {
        std::vector<X> result;
        const Rational h = f.horizon();
        for (SizeType i = 0; i < _signal.size(); ++i) {
            if (_signal.time(i) + h > _signal.time(_signal.size() - 1)) { break; }
            result.push_back(evaluate(f, i).margin);
        }
        return result;
    }
};
} // namespace

Bool satisfies(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const Rational& t) {
    return SampleMonitor<ApproximateTag>(s).at(f, t).satisfaction;
}
ValidatedKleenean satisfies(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t) {
    return SampleMonitor<ValidatedTag>(s).at(f, t).satisfaction;
}
FloatDPApproximation robustness(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const Rational& t) {
    return SampleMonitor<ApproximateTag>(s).at(f, t).margin;
}
FloatDPBounds robustness(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t) {
    return SampleMonitor<ValidatedTag>(s).at(f, t).margin;
}
std::vector<Bool> satisfaction_trace(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s) {
    return SampleMonitor<ApproximateTag>(s).truths(f);
}
std::vector<ValidatedKleenean> satisfaction_trace(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s) {
    return SampleMonitor<ValidatedTag>(s).truths(f);
}
std::vector<FloatDPApproximation> robustness_trace(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s) {
    return SampleMonitor<ApproximateTag>(s).margins(f);
}
std::vector<FloatDPBounds> robustness_trace(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s) {
    return SampleMonitor<ValidatedTag>(s).margins(f);
}
} // namespace Ariadne
