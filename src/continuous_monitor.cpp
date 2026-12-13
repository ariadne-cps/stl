/***************************************************************************
 *            src/continuous_monitor.cpp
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

/** @file src/continuous_monitor.cpp
 *  @brief Bounded continuous-time STL with point and interval observation oracles.
 */

#include "stl/monitor.hpp"

#include "function/taylor_model.hpp"

#include <map>
#include <stdexcept>

namespace Ariadne {

STLContinuousMonitorOptions::STLContinuousMonitorOptions(Rational maximum_step, SizeType maximum_evaluations)
    : _maximum_step(maximum_step), _maximum_evaluations(maximum_evaluations) {
    if (!is_finite(maximum_step) || maximum_step <= 0) {
        throw std::invalid_argument("STL continuous monitor requires a finite positive step");
    }
    if (maximum_evaluations == 0) {
        throw std::invalid_argument("STL continuous monitor requires a positive evaluation budget");
    }
}

namespace {

/** A closed range of possible start times; endpoints are exact. */
struct TimeWindow {
    Rational lower;
    Rational upper;
};

struct TimeWindowLess {
    bool operator()(const TimeWindow& a, const TimeWindow& b) const {
        if (a.lower < b.lower) { return true; }
        if (b.lower < a.lower) { return false; }
        return b.upper > a.upper ? true : false;
    }
};

TimeWindow shift(const TimeWindow& t, const Rational& a, const Rational& b) {
    return {t.lower + a, t.upper + b};
}

template<class P> struct ContinuousMonitorTraits;
template<> struct ContinuousMonitorTraits<ApproximateTag> {
    using Truth = Bool;
    static Truth classify(const FloatDPApproximation& x, Bool strict) {
        if (is_nan(x.raw())) { throw std::domain_error("Undefined STL predicate value"); }
        return strict ? x.raw() > 0 : x.raw() >= 0;
    }
};
template<> struct ContinuousMonitorTraits<ValidatedTag> {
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
class ContinuousMonitor {
  public:
    using X = typename STLSignalTraits<P>::ScalarType;
    using Truth = typename ContinuousMonitorTraits<P>::Truth;
    struct Result { Truth satisfaction; X margin; };

  private:
    const ContinuousTimeSignalInterface<P>& _signal;
    const STLContinuousMonitorOptions& _options;
    SizeType _remaining;
    std::map<const void*, std::map<TimeWindow, Result, TimeWindowLess>> _cache;
    std::map<const STLAtomicPredicate*, EffectiveScalarMultivariateFunction> _functions;

    static Result constant(Bool value) {
        return {Truth(value), X(value ? FloatDP::inf(dp) : -FloatDP::inf(dp))};
    }
    static Result negation(const Result& a) { return {!a.satisfaction, -a.margin}; }
    static Result conjunction(const Result& a, const Result& b) {
        return {a.satisfaction && b.satisfaction, min(a.margin, b.margin)};
    }
    static Result disjunction(const Result& a, const Result& b) {
        return {a.satisfaction || b.satisfaction, max(a.margin, b.margin)};
    }

    Rational next(const Rational& left, const Rational& end) const {
        const Rational candidate = left + _options.maximum_step();
        return candidate < end ? candidate : end;
    }

    Result atom(const STLAtomicPredicate& p, const TimeWindow& t) {
        auto it = _functions.find(&p);
        if (it == _functions.end()) { it = _functions.emplace(&p, p.margin(_signal.space())).first; }
        const X value = observation(it->second, t);
        const Bool strict = p.comparison() == STLComparison::Less || p.comparison() == STLComparison::Greater;
        return {ContinuousMonitorTraits<P>::classify(value, strict), value};
    }

    X observation(const EffectiveScalarMultivariateFunction& f, const TimeWindow& t) {
        if constexpr (Same<P, ApproximateTag>) {
            const auto point = _signal.evaluate(t.lower);
            if (point.dimension() != _signal.space().dimension() || f.argument_size() != point.dimension()) {
                throw std::invalid_argument("STL signal dimension mismatch");
            }
            return f(point.vector());
        } else {
            if (t.lower == t.upper) { return _signal.evaluate_range(f, t.lower); }
            return _signal.evaluate_range(f, RationalInterval(t.lower, t.upper));
        }
    }

    Result unary_temporal(const STLFormula& f, const TimeWindow& t, Bool globally) {
        const auto combine = [globally](const Result& a, const Result& b) {
            return globally ? conjunction(a, b) : disjunction(a, b);
        };
        const auto& child = f.child(0);
        Rational left = f.interval().lower();
        const Rational end = f.interval().upper();
        auto answer = evaluate(child, shift(t, left, left));
        while (left < end) {
            const Rational right = next(left, end);
            if constexpr (Same<P, ValidatedTag>) {
                // All start times and all relative times in this closed cell.
                answer = combine(answer, evaluate(child, shift(t, left, right)));
            }
            // Common relative-time witnesses tighten both evidence and robustness.
            answer = combine(answer, evaluate(child, shift(t, right, right)));
            left = right;
        }
        return answer;
    }

    Result until_or_release(const STLFormula& f, const TimeWindow& t, Bool dual) {
        const auto operand = [this, dual](const STLFormula& child, const TimeWindow& window) {
            auto result = evaluate(child, window);
            return dual ? negation(result) : result;
        };
        const auto& lhs = f.child(0);
        const auto& rhs = f.child(1);
        const Rational begin = f.interval().lower();
        const Rational end = f.interval().upper();
        Rational left(0);
        auto prefix = operand(lhs, t);
        // Accumulate safety even before the first admissible witness.
        while (left < begin) {
            const Rational right = next(left, begin);
            if constexpr (Same<P, ValidatedTag>) {
                prefix = conjunction(prefix, operand(lhs, shift(t, left, right)));
            }
            prefix = conjunction(prefix, operand(lhs, shift(t, right, right)));
            left = right;
        }
        auto answer = conjunction(prefix, operand(rhs, shift(t, begin, begin)));
        while (left < end) {
            const Rational right = next(left, end);
            if constexpr (Same<P, ValidatedTag>) {
                const auto before = prefix;
                prefix = conjunction(prefix, operand(lhs, shift(t, left, right)));
                prefix = conjunction(prefix, operand(lhs, shift(t, right, right)));
                // For a witness anywhere in [left,right], its inclusive prefix
                // contains the prefix at left and is contained in the prefix at right.
                const Truth evidence = definitely(prefix.satisfaction) ? Truth(true)
                    : (!possibly(before.satisfaction) ? Truth(false) : Truth(LogicalValue::INDETERMINATE));
                const Result prefix_range{evidence, X(prefix.margin.lower_raw(), before.margin.upper_raw())};
                answer = disjunction(answer, conjunction(prefix_range, operand(rhs, shift(t, left, right))));
            } else {
                prefix = conjunction(prefix, operand(lhs, shift(t, right, right)));
            }
            // The common right endpoint is an additional candidate witness.
            answer = disjunction(answer, conjunction(prefix, operand(rhs, shift(t, right, right))));
            left = right;
        }
        return dual ? negation(answer) : answer;
    }

    Result compute(const STLFormula& f, const TimeWindow& t) {
        switch (f.kind()) {
            case STLFormulaKind::TrueConstant: return constant(true);
            case STLFormulaKind::FalseConstant: return constant(false);
            case STLFormulaKind::Atom: return atom(f.atomic_predicate(), t);
            case STLFormulaKind::Not: return negation(evaluate(f.child(0), t));
            case STLFormulaKind::And: return conjunction(evaluate(f.child(0), t), evaluate(f.child(1), t));
            case STLFormulaKind::Or: return disjunction(evaluate(f.child(0), t), evaluate(f.child(1), t));
            case STLFormulaKind::Always: return unary_temporal(f, t, true);
            case STLFormulaKind::Eventually: return unary_temporal(f, t, false);
            case STLFormulaKind::Until: return until_or_release(f, t, false);
            case STLFormulaKind::Release: return until_or_release(f, t, true);
            default: throw std::logic_error("Unknown STL formula node");
        }
    }

    Result evaluate(const STLFormula& f, const TimeWindow& t) {
        if (_remaining == 0) { throw std::runtime_error("STL continuous monitor evaluation budget exhausted"); }
        --_remaining;
        auto& table = _cache[f.node_identity()];
        const auto found = table.find(t);
        if (found != table.end()) { return found->second; }
        return table.emplace(t, compute(f, t)).first->second;
    }

  public:
    ContinuousMonitor(const ContinuousTimeSignalInterface<P>& signal, const STLContinuousMonitorOptions& options)
        : _signal(signal), _options(options), _remaining(options.maximum_evaluations()) {}

    Result at(const STLFormula& f, const TimeWindow& t) {
        const auto domain = _signal.domain();
        if (!is_finite(domain.lower_bound()) || !is_finite(domain.upper_bound()) || domain.lower_bound() > domain.upper_bound()) {
            throw std::invalid_argument("Invalid STL continuous signal domain");
        }
        if (!is_finite(t.lower) || !is_finite(t.upper) || t.lower > t.upper) {
            throw std::invalid_argument("Invalid STL monitoring time interval");
        }
        if (t.lower < domain.lower_bound() || t.upper + f.horizon() > domain.upper_bound()) {
            throw std::invalid_argument("Insufficient continuous signal horizon for STL formula");
        }
        return evaluate(f, t);
    }
};

} // namespace

Bool satisfies(const STLFormula& f, const ContinuousTimeSignalInterface<ApproximateTag>& s, const Rational& t,
               const STLContinuousMonitorOptions& options) {
    return ContinuousMonitor<ApproximateTag>(s, options).at(f, {t, t}).satisfaction;
}
ValidatedKleenean satisfies(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t,
                            const STLContinuousMonitorOptions& options) {
    return ContinuousMonitor<ValidatedTag>(s, options).at(f, {t, t}).satisfaction;
}
FloatDPApproximation robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ApproximateTag>& s, const Rational& t,
                                const STLContinuousMonitorOptions& options) {
    return ContinuousMonitor<ApproximateTag>(s, options).at(f, {t, t}).margin;
}
FloatDPBounds robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t,
                         const STLContinuousMonitorOptions& options) {
    return ContinuousMonitor<ValidatedTag>(s, options).at(f, {t, t}).margin;
}
ValidatedKleenean satisfies(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t,
                            const STLContinuousMonitorOptions& options) {
    return ContinuousMonitor<ValidatedTag>(s, options).at(f, {t.lower_bound(), t.upper_bound()}).satisfaction;
}
FloatDPBounds robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t,
                         const STLContinuousMonitorOptions& options) {
    return ContinuousMonitor<ValidatedTag>(s, options).at(f, {t.lower_bound(), t.upper_bound()}).margin;
}

} // namespace Ariadne
