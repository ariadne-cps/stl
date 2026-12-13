/***************************************************************************
 *            src/smooth_monitor.cpp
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

/** @file src/smooth_monitor.cpp
 *  @brief Stable log-sum-exp aggregation for finite STL semantics.
 */

#include "stl/smooth_monitor.hpp"

#include "function/taylor_model.hpp"

#include <limits>
#include <map>
#include <stdexcept>
#include <type_traits>

namespace Ariadne {

STLSmoothMonitorOptions::STLSmoothMonitorOptions(Rational beta)
    : _beta(beta) {
    if (!is_finite(beta) || beta <= 0) { throw std::invalid_argument("STL smoothing requires finite positive beta"); }
    const FloatDPBounds b(beta, dp);
    if (!is_finite(b.upper_raw()) || b.lower_raw() <= 0) {
        throw std::invalid_argument("STL smoothing beta is outside the positive FloatDP range");
    }
}

namespace {

// Internal semantics; the public paradigm determines the returned quantity.
enum class STLSmoothMode { LowerRobustness, UpperRobustness, Conventional };

STLSmoothMode dual_mode(STLSmoothMode mode) {
    switch (mode) {
        case STLSmoothMode::LowerRobustness: return STLSmoothMode::UpperRobustness;
        case STLSmoothMode::UpperRobustness: return STLSmoothMode::LowerRobustness;
        case STLSmoothMode::Conventional: return mode;
        default: throw std::logic_error("Unknown STL smooth semantics");
    }
}

template<class X>
void check_margin(const X& x) {
    if constexpr (Same<X, FloatDPApproximation>) {
        if (is_nan(x.raw())) { throw std::domain_error("Undefined STL smooth robustness"); }
    } else {
        if (is_nan(x.lower_raw()) || is_nan(x.upper_raw()) || x.lower_raw() > x.upper_raw()) {
            throw std::domain_error("Undefined STL smooth robustness enclosure");
        }
    }
}

// Evaluate a binary log-sum-exp at exact floating endpoints. Translation by
// the larger endpoint keeps the exponential argument nonpositive.
template<class X>
X smooth_max_endpoints(const FloatDP& a, const FloatDP& b, const X& beta) {
    const FloatDP hi = a < b ? b : a;
    const FloatDP lo = a < b ? a : b;
    // Extended-real identities avoid infinity minus infinity.
    if (is_inf(hi) || is_inf(lo)) { return X(hi); }
    return X(hi) + softplus(beta * (X(lo) - X(hi))) / beta;
}

template<class X>
X smooth_max_pair(const X& a, const X& b, const X& beta) {
    if constexpr (Same<X, FloatDPApproximation>) {
        return smooth_max_endpoints(a.raw(), b.raw(), beta);
    } else {
        // Log-sum-exp is monotone in each argument, so endpoint evaluation
        // avoids dependency blow-up in interval-valued translations.
        const auto lower = smooth_max_endpoints(a.lower_raw(), b.lower_raw(), beta);
        const auto upper = smooth_max_endpoints(a.upper_raw(), b.upper_raw(), beta);
        return X(lower.lower_raw(), upper.upper_raw());
    }
}

// Maintain the unnormalized n-ary log-sum-exp, then normalize once using the
// total arity. Minima use the exact negation dual of the maximum operation.
template<class X>
class SmoothAggregate {
    const X& _beta;
    STLSmoothMode _mode;
    bool _minimum;
    SizeType _count = 0;
    X _sum;

  public:
    SmoothAggregate(const X& beta, STLSmoothMode mode, bool minimum)
        : _beta(beta), _mode(minimum ? dual_mode(mode) : mode), _minimum(minimum), _sum(-FloatDP::inf(dp)) {}

    void add(const X& value) {
        check_margin(value);
        const X term = _minimum ? -value : value;
        if (_count == 0) { _sum = term; }
        else { _sum = smooth_max_pair(_sum, term, _beta); }
        ++_count;
        check_margin(_sum);
    }

    X result() const {
        X value = _sum;
        if (_count > 1 && _mode == STLSmoothMode::LowerRobustness) {
            value = value - log(X(Integer(_count), dp)) / _beta;
        }
        check_margin(value);
        return _minimum ? -value : value;
    }
};

struct SmoothTimeWindow {
    Rational lower;
    Rational upper;
};

struct SmoothTimeLess {
    bool operator()(const SmoothTimeWindow& a, const SmoothTimeWindow& b) const {
        if (a.lower < b.lower) { return true; }
        if (b.lower < a.lower) { return false; }
        return a.upper < b.upper ? true : false;
    }
};

SmoothTimeWindow translated(const SmoothTimeWindow& t, const Rational& delay) {
    return {t.lower + delay, t.upper + delay};
}

template<class P, bool Continuous>
class SmoothMonitor {
    using X = typename STLSignalTraits<P>::ScalarType;
    using Signal = std::conditional_t<Continuous, ContinuousTimeSignalInterface<P>, SampledSignalInterface<P>>;
    const Signal& _signal;
    X _beta;
    Rational _step;
    SizeType _remaining;
    std::map<const void*, std::map<STLSmoothMode, std::map<SmoothTimeWindow, X, SmoothTimeLess>>> _cache;
    std::map<const STLAtomicPredicate*, EffectiveScalarMultivariateFunction> _functions;

    // Visit each admissible relative delay exactly once, including endpoints
    // of continuous grid windows. A sampled window may be empty.
    template<class Callback>
    void visit(const SmoothTimeWindow& t, const Rational& begin, const Rational& end, Callback callback) {
        if constexpr (Continuous) {
            Rational d = begin;
            for (;;) {
                callback(d);
                if (d == end) { break; }
                const Rational next_delay = d + _step;
                d = next_delay < end ? next_delay : end;
            }
        } else {
            const Rational first = t.lower + begin;
            const Rational last = t.lower + end;
            for (SizeType i = _signal.index(t.lower); i < _signal.size(); ++i) {
                const Rational ts = _signal.time(i);
                if (ts > last) { break; }
                if (ts < first) { continue; }
                callback(ts - t.lower);
            }
        }
    }

    X atom(const STLAtomicPredicate& p, const SmoothTimeWindow& t) {
        auto it = _functions.find(&p);
        if (it == _functions.end()) { it = _functions.emplace(&p, p.margin(_signal.space())).first; }
        if constexpr (!Continuous) {
            return _signal.evaluate_range(it->second, _signal.index(t.lower));
        } else if constexpr (Same<P, ApproximateTag>) {
            const auto point = _signal.evaluate(t.lower);
            if (point.dimension() != _signal.space().dimension() || it->second.argument_size() != point.dimension()) {
                throw std::invalid_argument("STL signal dimension mismatch");
            }
            return it->second(point.vector());
        } else {
            if (t.lower == t.upper) { return _signal.evaluate_range(it->second, t.lower); }
            return _signal.evaluate_range(it->second, RationalInterval(t.lower, t.upper));
        }
    }

    X binary(const X& a, const X& b, STLSmoothMode mode, bool minimum) {
        SmoothAggregate<X> aggregate(_beta, mode, minimum);
        aggregate.add(a);
        aggregate.add(b);
        return aggregate.result();
    }

    X temporal(const STLFormula& f, const SmoothTimeWindow& t, STLSmoothMode mode, bool minimum) {
        SmoothAggregate<X> aggregate(_beta, mode, minimum);
        visit(t, f.interval().lower(), f.interval().upper(), [&](const Rational& delay) {
            aggregate.add(evaluate(f.child(0), translated(t, delay), mode));
        });
        return aggregate.result();
    }

    X until_or_release(const STLFormula& f, const SmoothTimeWindow& t, STLSmoothMode mode, bool dual) {
        const STLSmoothMode inner_mode = dual ? dual_mode(mode) : mode;
        const auto operand = [&](const STLFormula& child, const Rational& delay) {
            const X value = evaluate(child, translated(t, delay), dual ? mode : inner_mode);
            return dual ? -value : value;
        };
        SmoothAggregate<X> prefix(_beta, inner_mode, true);
        SmoothAggregate<X> answer(_beta, inner_mode, false);
        const Rational begin = f.interval().lower();
        const Rational end = f.interval().upper();
        // Include the safety prefix before the first allowed witness, but
        // count the boundary at begin only in the second window.
        visit(t, Rational(0), begin, [&](const Rational& delay) {
            if (delay < begin) { prefix.add(operand(f.child(0), delay)); }
        });
        visit(t, begin, end, [&](const Rational& delay) {
            prefix.add(operand(f.child(0), delay));
            answer.add(binary(prefix.result(), operand(f.child(1), delay), inner_mode, true));
        });
        return dual ? -answer.result() : answer.result();
    }

    X compute(const STLFormula& f, const SmoothTimeWindow& t, STLSmoothMode mode) {
        switch (f.kind()) {
            case STLFormulaKind::TrueConstant: return X(FloatDP::inf(dp));
            case STLFormulaKind::FalseConstant: return X(-FloatDP::inf(dp));
            case STLFormulaKind::Atom: return atom(f.atomic_predicate(), t);
            case STLFormulaKind::Not: return -evaluate(f.child(0), t, dual_mode(mode));
            case STLFormulaKind::And: return binary(evaluate(f.child(0), t, mode), evaluate(f.child(1), t, mode), mode, true);
            case STLFormulaKind::Or: return binary(evaluate(f.child(0), t, mode), evaluate(f.child(1), t, mode), mode, false);
            case STLFormulaKind::Always: return temporal(f, t, mode, true);
            case STLFormulaKind::Eventually: return temporal(f, t, mode, false);
            case STLFormulaKind::Until: return until_or_release(f, t, mode, false);
            case STLFormulaKind::Release: return until_or_release(f, t, mode, true);
            default: throw std::logic_error("Unknown STL formula node");
        }
    }

    X evaluate(const STLFormula& f, const SmoothTimeWindow& t, STLSmoothMode mode) {
        if (_remaining == 0) { throw std::runtime_error("STL smooth monitor evaluation budget exhausted"); }
        --_remaining;
        auto& table = _cache[f.node_identity()][mode];
        const auto found = table.find(t);
        if (found != table.end()) { return found->second; }
        const X value = compute(f, t, mode);
        check_margin(value);
        return table.emplace(t, value).first->second;
    }

    X result(const STLFormula& f, const SmoothTimeWindow& t) {
        if constexpr (Same<P, ApproximateTag>) {
            return evaluate(f, t, STLSmoothMode::Conventional);
        } else {
            const X lower = evaluate(f, t, STLSmoothMode::LowerRobustness);
            const X upper = evaluate(f, t, STLSmoothMode::UpperRobustness);
            const X enclosure(lower.lower_raw(), upper.upper_raw());
            check_margin(enclosure);
            return enclosure;
        }
    }

  public:
    SmoothMonitor(const Signal& signal, const STLSmoothMonitorOptions& options)
        : _signal(signal), _beta(options.beta(), dp), _step(1),
          _remaining(std::numeric_limits<SizeType>::max()) {}
    SmoothMonitor(const Signal& signal, const STLSmoothMonitorOptions& options, const STLContinuousMonitorOptions& grid)
        : _signal(signal), _beta(options.beta(), dp), _step(grid.maximum_step()),
          _remaining(grid.maximum_evaluations()) {}

    X at(const STLFormula& f, const SmoothTimeWindow& t) {
        if (!is_finite(t.lower) || !is_finite(t.upper) || t.lower > t.upper) {
            throw std::invalid_argument("Invalid STL smooth monitoring time");
        }
        if constexpr (Continuous) {
            const auto domain = _signal.domain();
            if (!is_finite(domain.lower_bound()) || !is_finite(domain.upper_bound()) || domain.lower_bound() > domain.upper_bound()) {
                throw std::invalid_argument("Invalid STL continuous signal domain");
            }
            if (t.lower < domain.lower_bound() || t.upper + f.horizon() > domain.upper_bound()) {
                throw std::invalid_argument("Insufficient continuous signal horizon for STL formula");
            }
        } else {
            (void)_signal.index(t.lower);
            if (t.upper + f.horizon() > _signal.time(_signal.size() - 1)) {
                throw std::invalid_argument("Insufficient sampled signal horizon for STL formula");
            }
        }
        return result(f, t);
    }

    std::vector<X> trace(const STLFormula& f) {
        std::vector<X> values;
        const Rational horizon = f.horizon();
        for (SizeType i = 0; i < _signal.size(); ++i) {
            const Rational t = _signal.time(i);
            if (t + horizon > _signal.time(_signal.size() - 1)) { break; }
            values.push_back(result(f, {t, t}));
        }
        return values;
    }
};

} // namespace

FloatDPApproximation smooth_robustness(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s,
                                       const Rational& t, const STLSmoothMonitorOptions& options) {
    return SmoothMonitor<ApproximateTag, false>(s, options).at(f, {t, t});
}
FloatDPBounds smooth_robustness(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s,
                                const Rational& t, const STLSmoothMonitorOptions& options) {
    return SmoothMonitor<ValidatedTag, false>(s, options).at(f, {t, t});
}
std::vector<FloatDPApproximation> smooth_robustness_trace(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s,
                                                         const STLSmoothMonitorOptions& options) {
    return SmoothMonitor<ApproximateTag, false>(s, options).trace(f);
}
std::vector<FloatDPBounds> smooth_robustness_trace(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s,
                                                  const STLSmoothMonitorOptions& options) {
    return SmoothMonitor<ValidatedTag, false>(s, options).trace(f);
}
FloatDPApproximation smooth_robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ApproximateTag>& s,
                                       const Rational& t, const STLSmoothMonitorOptions& options, const STLContinuousMonitorOptions& grid) {
    return SmoothMonitor<ApproximateTag, true>(s, options, grid).at(f, {t, t});
}
FloatDPBounds smooth_robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s,
                                const Rational& t, const STLSmoothMonitorOptions& options, const STLContinuousMonitorOptions& grid) {
    return SmoothMonitor<ValidatedTag, true>(s, options, grid).at(f, {t, t});
}
FloatDPBounds smooth_robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s,
                                const RationalInterval& t, const STLSmoothMonitorOptions& options, const STLContinuousMonitorOptions& grid) {
    return SmoothMonitor<ValidatedTag, true>(s, options, grid).at(f, {t.lower_bound(), t.upper_bound()});
}

} // namespace Ariadne
