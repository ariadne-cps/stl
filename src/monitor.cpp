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
 *  @brief Shared temporal traversal and independent quantitative aggregation policies.
 */

#include "stl/monitor.hpp"

#include <deque>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "formula_dispatch.hpp"
#include "function/taylor_model.hpp"
#include "stl/gradient.hpp"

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

STLSmoothSemantics::STLSmoothSemantics(Rational beta)
    : _beta(beta) {
    if (!is_finite(beta) || beta <= 0) {
        throw std::invalid_argument("STL smoothing requires finite positive beta");
    }
}

namespace {

enum class STLSmoothMode { LowerRobustness = -1,
                           Conventional = 0,
                           UpperRobustness = 1 };

STLSmoothMode dual_mode(STLSmoothMode mode) {
    // Negation swaps the directed bounds and leaves conventional smoothing fixed.
    return static_cast<STLSmoothMode>(-static_cast<int>(mode));
}

template<class P>
struct StandardTraits;
template<>
struct StandardTraits<ApproximateTag> {
    using Truth = Bool;
    template<class F>
    static Truth classify(const Approximation<F>& x, Bool strict) {
        if (is_nan(x.raw())) {
            throw std::domain_error("Undefined STL predicate value");
        }
        return strict ? x.raw() > 0 : x.raw() >= 0;
    }
};
template<>
struct StandardTraits<ValidatedTag> {
    using Truth = ValidatedKleenean;
    template<class F>
    static Truth classify(const Bounds<F>& x, Bool strict) {
        if (is_nan(x.lower_raw()) || is_nan(x.upper_raw()) || x.lower_raw() > x.upper_raw()) {
            throw std::domain_error("Undefined STL predicate enclosure");
        }
        if (strict ? x.lower_raw() > 0 : x.lower_raw() >= 0) {
            return Truth(true);
        }
        if (strict ? x.upper_raw() <= 0 : x.upper_raw() < 0) {
            return Truth(false);
        }
        return Truth(LogicalValue::INDETERMINATE);
    }
};

template<class X>
void check_margin(const X& x) {
    if constexpr (Same<X, Approximation<typename X::RawType>>) {
        if (is_nan(x.raw())) {
            throw std::domain_error("Undefined STL smooth robustness");
        }
    } else {
        if (is_nan(x.lower_raw()) || is_nan(x.upper_raw()) || x.lower_raw() > x.upper_raw()) {
            throw std::domain_error("Undefined STL smooth robustness enclosure");
        }
    }
}

// Subtract first for like-signed operands, retaining accuracy near a tie.
// For opposite signs, scale before subtraction: the unscaled difference
// may overflow even though its product with a small beta is representable.
template<class X>
X scaled_difference(const typename X::RawType& a, const typename X::RawType& b, const X& beta) {
    if ((a < 0 && b > 0) || (a > 0 && b < 0)) {
        return beta * X(a) - beta * X(b);
    }
    return beta * (X(a) - X(b));
}

// Evaluate a binary softmax weight using the monotonicity in each margin.
template<class X>
X smooth_weight(const X& a, const X& b, const X& beta) {
    if constexpr (Same<X, Approximation<typename X::RawType>>) {
        return sigmoid(scaled_difference(a.raw(), b.raw(), beta));
    } else {
        const X lower = sigmoid(scaled_difference(a.lower_raw(), b.upper_raw(), beta));
        const X upper = sigmoid(scaled_difference(a.upper_raw(), b.lower_raw(), beta));
        return X(lower.lower_raw(), upper.upper_raw());
    }
}

// Evaluate a binary log-sum-exp at exact floating endpoints. Translation by
// the larger endpoint keeps the exponential argument nonpositive.
template<class X>
X smooth_max_endpoints(const typename X::RawType& a, const typename X::RawType& b, const X& beta) {
    using F = typename X::RawType;
    const F hi = a < b ? b : a;
    const F lo = a < b ? a : b;
    // Extended-real identities avoid infinity minus infinity.
    if (is_inf(hi) || is_inf(lo)) {
        return X(hi);
    }
    return X(hi) + softplus(scaled_difference(lo, hi, beta)) / beta;
}

template<class X>
X smooth_max_pair(const X& a, const X& b, const X& beta) {
    if constexpr (Same<X, Approximation<typename X::RawType>>) {
        return smooth_max_endpoints(a.raw(), b.raw(), beta);
    } else {
        // Log-sum-exp is monotone in each argument, so endpoint evaluation
        // avoids dependency blow-up in interval-valued translations.
        const auto lower = smooth_max_endpoints(a.lower_raw(), b.lower_raw(), beta);
        const auto upper = smooth_max_endpoints(a.upper_raw(), b.upper_raw(), beta);
        return X(lower.lower_raw(), upper.upper_raw());
    }
}

// Optional reverse-mode tape; ordinary monitoring uses the same traversal
// without recording any edges.
template<class X>
struct SmoothValue {
    X margin;
    SizeType node;
};

template<class X>
class SmoothArithmetic {
    static constexpr SizeType inactive = std::numeric_limits<SizeType>::max();
    using Edge = std::pair<SizeType, X>;
    using Value = SmoothValue<X>;
    bool _record = false;
    std::vector<std::vector<Edge>> _tape;

    static bool finite(const X& value) {
        if constexpr (Same<X, Approximation<typename X::RawType>>) {
            return is_finite(value.raw()) ? true : false;
        } else {
            return is_finite(value.lower_raw()) && is_finite(value.upper_raw()) ? true : false;
        }
    }

    SizeType record(std::vector<Edge> edges) {
        for (const auto& edge: edges) {
            check_margin(edge.second);
        }
        const SizeType i = _tape.size();
        _tape.push_back(std::move(edges));
        return i;
    }

  public:
    void enable_recording() { _record = true; }
    bool recording() const { return _record; }

    Value constant(const X& x) const { return {x, inactive}; }

    Value leaf(const X& x) {
        if (!_record) {
            return constant(x);
        }
        if (!finite(x)) {
            throw std::domain_error("STL smooth gradient requires finite atomic margins");
        }
        return {x, record({})};
    }

    Value negate(const Value& a) {
        const X result = -a.margin;
        if (a.node == inactive) {
            return constant(result);
        }
        return {
            result, record({{a.node, X(-1, a.margin.precision())}}
             )
        };
    }

    Value maximum(const Value& a, const Value& b, const X& beta) {
        const X result = smooth_max_pair(a.margin, b.margin, beta);
        if (!_record) {
            return constant(result);
        }
        const bool fa = finite(a.margin);
        const bool fb = finite(b.margin);
        if (!fa || !fb) {
            // Recording uses conventional smoothing. Atomic margins are finite,
            // negation preserves finiteness, and a nonfinite result carries no
            // tape node. A finite result here inherits its sole finite operand.
            return finite(result) ? Value{result, fa ? a.node : b.node} : constant(result);
        }
        if (!finite(result)) {
            throw std::domain_error("Nonfinite STL smooth gradient intermediate");
        }
        // If both arguments are the very same recorded expression, the
        // sum of their local weights is identically one, even for uncertain
        // margins. Preserve that correlation instead of interval-summing.
        if (a.node == b.node) {
            return {result, a.node};
        }
        return {
            result, record({{a.node, smooth_weight(a.margin, b.margin, beta)},
                            {b.node, smooth_weight(b.margin, a.margin, beta)}}
             )
        };
    }

    Value subtract_constant(const Value& a, const X& offset) const {
        return {a.margin - offset, a.node};
    }

    std::vector<X> adjoints(const Value& root) const {
        if (!finite(root.margin)) {
            throw std::domain_error("STL smooth gradient requires finite robustness");
        }
        std::vector<X> result(_tape.size(), X(0, root.margin.precision()));
        result[root.node] = X(1, root.margin.precision());
        for (SizeType i = _tape.size(); i > 0; --i) {
            for (const auto& edge: _tape[i - 1]) {
                result[edge.first] += result[i - 1] * edge.second;
                check_margin(result[edge.first]);
            }
        }
        return result;
    }
};

// Maintain the unnormalized n-ary log-sum-exp, then normalize once using the
// total arity. Minima use the exact negation dual of the maximum operation.
template<class X>
class SmoothAggregate {
    using Value = SmoothValue<X>;
    using F = typename X::RawType;
    SmoothArithmetic<X>& _arithmetic;
    const X& _beta;
    STLSmoothMode _mode;
    bool _minimum;
    SizeType _count = 0;
    Value _sum;

  public:
    SmoothAggregate(SmoothArithmetic<X>& arithmetic, const X& beta, STLSmoothMode mode, bool minimum)
        : _arithmetic(arithmetic), _beta(beta), _mode(minimum ? dual_mode(mode) : mode), _minimum(minimum),
          _sum(arithmetic.constant(X(-F::inf(beta.precision())))) {}

    void add(const Value& value) {
        check_margin(value.margin);
        const Value term = _minimum ? _arithmetic.negate(value) : value;
        if (_count == 0) {
            _sum = term;
        } else {
            _sum = _arithmetic.maximum(_sum, term, _beta);
        }
        ++_count;
        check_margin(_sum.margin);
    }

    Value result() const {
        Value value = _sum;
        if (_count > 1 && _mode == STLSmoothMode::LowerRobustness) {
            value = _arithmetic.subtract_constant(value, log(X(Integer(_count), _beta.precision())) / _beta);
        }
        check_margin(value.margin);
        return _minimum ? _arithmetic.negate(value) : value;
    }
};

// Standard qualitative and quantitative algebra. Paradigm and arithmetic
// are independent; strict zero comparisons remain independent of the margin.
template<class P, class F>
class StandardPolicy {
  public:
    using X = typename STLNumericTraits<P, F>::ScalarType;
    using Truth = typename StandardTraits<P>::Truth;
    struct Value {
        Truth satisfaction;
        X margin;
    };
    static constexpr bool cover_cells = true;

  private:
    typename F::PrecisionType _precision;

  public:
    explicit StandardPolicy(const STLStandardSemantics&, typename F::PrecisionType precision) : _precision(precision) {}
    Value constant(Bool value) const {
        return {Truth(value), X(value ? F::inf(_precision) : -F::inf(_precision))};
    }
    Value unknown() const
        requires Same<P, ValidatedTag>
    {
        return {Truth(LogicalValue::INDETERMINATE), X(-F::inf(_precision), F::inf(_precision))};
    }
    static Value atom(const X& value, Bool strict) {
        return {StandardTraits<P>::classify(value, strict), value};
    }
    static Value negate(const Value& a) { return {!a.satisfaction, -a.margin}; }
    static Value combine(const Value& a, const Value& b, bool minimum) {
        if (minimum) {
            return {a.satisfaction && b.satisfaction, min(a.margin, b.margin)};
        }
        return {a.satisfaction || b.satisfaction, max(a.margin, b.margin)};
    }

    class Aggregate {
        bool _minimum;
        Value _value;

      public:
        Aggregate(const StandardPolicy& policy, STLSmoothMode, bool minimum)
            : _minimum(minimum), _value(policy.constant(minimum)) {}
        void add(const Value& value) { _value = combine(_value, value, _minimum); }
        Value result() const { return _value; }
    };

    // The true prefix at an intermediate witness lies between the prefix
    // ending at the left endpoint and the prefix ending at the right endpoint.
    static Value prefix_range(const Value& before, const Value& after)
        requires Same<P, ValidatedTag>
    {
        const Truth evidence = definitely(after.satisfaction) ? Truth(true)
                                                              : (!possibly(before.satisfaction) ? Truth(false) : Truth(LogicalValue::INDETERMINATE));
        return {evidence, X(after.margin.lower_raw(), before.margin.upper_raw())};
    }
};

template<class P, class F>
class SatisfactionPolicy {
  public:
    using X = typename STLNumericTraits<P, F>::ScalarType;
    using Value = typename StandardTraits<P>::Truth;
    static constexpr bool cover_cells = true;

    explicit SatisfactionPolicy(const STLStandardSemantics&, typename F::PrecisionType) {}
    static Value constant(Bool value) { return Value(value); }
    static Value unknown()
        requires Same<P, ValidatedTag>
    { return Value(LogicalValue::INDETERMINATE); }
    static Value atom(const X& value, Bool strict) { return StandardTraits<P>::classify(value, strict); }
    static Value negate(const Value& value) { return !value; }
    static bool decisive(const Value& value, bool minimum) {
        if constexpr (Same<P, ApproximateTag>) {
            return minimum ? !value : value;
        } else {
            return minimum ? !possibly(value) : definitely(value);
        }
    }

    class Aggregate {
        bool _minimum;
        Value _value;

      public:
        Aggregate(const SatisfactionPolicy&, STLSmoothMode, bool minimum)
            : _minimum(minimum), _value(constant(minimum)) {}
        void add(const Value& value) {
            _value = _minimum ? Value(_value && value) : Value(_value || value);
        }
        Value result() const { return _value; }
    };

    static Value prefix_range(const Value& before, const Value& after)
        requires Same<P, ValidatedTag>
    {
        return definitely(after) ? Value(true)
                                 : (!possibly(before) ? Value(false) : Value(LogicalValue::INDETERMINATE));
    }
};

template<class P, class F>
class SmoothPolicy {
  public:
    using X = typename STLNumericTraits<P, F>::ScalarType;
    using Value = SmoothValue<X>;
    static constexpr bool cover_cells = false;

  private:
    static X checked_beta(const Rational& beta, typename F::PrecisionType precision) {
        const Bounds<F> b(beta, precision);
        if (!is_finite(b.upper_raw()) || b.lower_raw() <= 0) {
            if constexpr (Same<F, FloatDP>) {
                throw std::invalid_argument("STL smoothing beta is outside the positive FloatDP range");
            } else {
                throw std::invalid_argument("STL smoothing beta is outside the positive FloatMP range");
            }
        }
        return X(beta, precision);
    }

    X _beta;
    SmoothArithmetic<X> _arithmetic;

  public:
    explicit SmoothPolicy(const STLSmoothSemantics& semantics, typename F::PrecisionType precision)
        : _beta(checked_beta(semantics.beta(), precision)) {}
    Value constant(Bool value) const { return _arithmetic.constant(X(value ? F::inf(_beta.precision()) : -F::inf(_beta.precision()))); }
    Value unknown()
        requires Same<P, ValidatedTag>
    {
        return _arithmetic.constant(X(-F::inf(_beta.precision()), F::inf(_beta.precision())));
    }
    Value atom(const X& value, Bool) {
        check_margin(value);
        return _arithmetic.leaf(value);
    }
    Value negate(const Value& a) { return _arithmetic.negate(a); }
    void enable_recording() { _arithmetic.enable_recording(); }
    bool recording() const { return _arithmetic.recording(); }
    std::vector<X> adjoints(const Value& root) const { return _arithmetic.adjoints(root); }

    class Aggregate {
        SmoothAggregate<X> _aggregate;

      public:
        Aggregate(SmoothPolicy& policy, STLSmoothMode mode, bool minimum)
            : _aggregate(policy._arithmetic, policy._beta, mode, minimum) {}
        void add(const Value& value) { _aggregate.add(value); }
        Value result() const { return _aggregate.result(); }
    };
};

/** Closed start-time window, also used to enclose a translated cell. */
struct TimeWindow {
    Rational lower;
    Rational upper;
};

struct TimeWindowLess {
    bool operator()(const TimeWindow& a, const TimeWindow& b) const {
        if (a.lower < b.lower) {
            return true;
        }
        if (b.lower < a.lower) {
            return false;
        }
        return a.upper < b.upper ? true : false;
    }
};

TimeWindow shift(const TimeWindow& t, const Rational& a, const Rational& b) {
    return {t.lower + a, t.upper + b};
}

// Independent temporal access and coverage policy. Integer-step signals
// inherit the sampled interface and need no separate monitor implementation.
template<class P, bool Continuous, class F>
class TimeDomain {
  public:
    using X = typename STLNumericTraits<P, F>::ScalarType;
    using Signal = std::conditional_t<Continuous, ContinuousTimeSignalInterface<P>, SampledSignalInterface<P>>;

  private:
    const Signal& _signal;
    Rational _step;

  public:
    TimeDomain(const Signal& signal, const Rational& step) : _signal(signal), _step(step) {
        if (!std::holds_alternative<typename F::PrecisionType>(signal.precision())) {
            throw std::invalid_argument("STL monitor arithmetic does not match signal precision");
        }
    }
    const RealSpace& space() const { return _signal.space(); }
    typename F::PrecisionType precision() const { return std::get<typename F::PrecisionType>(_signal.precision()); }

    bool check_query(const STLFormula& f, const TimeWindow& t, bool allow_partial = false) const {
        if (!is_finite(t.lower) || !is_finite(t.upper) || t.lower > t.upper) {
            throw std::invalid_argument("Invalid STL monitoring time");
        }
        if constexpr (Continuous) {
            const auto domain = _signal.domain();
            if (!is_finite(domain.lower_bound()) || !is_finite(domain.upper_bound()) || domain.lower_bound() > domain.upper_bound()) {
                throw std::invalid_argument("Invalid STL continuous signal domain");
            }
            const bool complete = t.lower >= domain.lower_bound() && t.upper + f.horizon() <= domain.upper_bound();
            if (!complete && !allow_partial) {
                throw std::invalid_argument("Insufficient continuous signal horizon for STL formula");
            }
            return complete;
        } else {
            if (_signal.size() == 0) {
                if (!allow_partial) {
                    throw std::invalid_argument("STL evaluation time is not a sample");
                }
                return false;
            }
            if (allow_partial && dynamic_cast<const DiscreteTimeSignalInterface<P>*>(&_signal)) {
                if (Rational(floor(t.lower)) != t.lower) {
                    throw std::invalid_argument("STL discrete query requires an integer step");
                }
            } else if (!allow_partial || (t.lower >= _signal.time(0) && t.lower <= _signal.time(_signal.size() - 1))) {
                (void)_signal.index(t.lower);
            }
            const bool complete = t.lower >= _signal.time(0) && t.upper + f.horizon() <= _signal.time(_signal.size() - 1);
            if (!complete && !allow_partial) {
                throw std::invalid_argument("Insufficient sampled signal horizon for STL formula");
            }
            return complete;
        }
    }

    bool observed(const TimeWindow& t) const {
        if constexpr (Continuous) {
            const auto domain = _signal.domain();
            return t.lower >= domain.lower_bound() && t.upper <= domain.upper_bound();
        } else {
            if (_signal.size() == 0) {
                return false;
            }
            return t.lower >= _signal.time(0) && t.upper <= _signal.time(_signal.size() - 1);
        }
    }

    // An arbitrary sampled signal has no known clock lattice outside its
    // recorded domain. Without a recorded start, no sampled query is defined.
    bool has_sampled_start(const TimeWindow& t) const
        requires(!Continuous)
    {
        return _signal.size() != 0 &&
               (dynamic_cast<const DiscreteTimeSignalInterface<P>*>(&_signal) || observed(t));
    }

    X observe(const EffectiveScalarMultivariateFunction& f, const TimeWindow& t) const {
        if constexpr (!Continuous) {
            return std::get<X>(_signal.observe(f, _signal.index(t.lower)));
        } else if constexpr (Same<P, ApproximateTag>) {
            return std::get<X>(_signal.observe(f, t.lower));
        } else {
            if (t.lower == t.upper) {
                return std::get<X>(_signal.observe(f, t.lower));
            }
            return std::get<X>(_signal.observe(f, RationalInterval(t.lower, t.upper)));
        }
    }

    template<bool Cells, bool Partial, class Point, class Cell, class Missing>
    void visit(const TimeWindow& t, const Rational& begin, const Rational& end, Point point, Cell cell, Missing missing) const {
        if constexpr (Continuous) {
            Rational left = begin;
            if (!point(left)) {
                return;
            }
            while (left < end) {
                const Rational next = left + _step;
                Rational right = next < end ? next : end;
                if constexpr (Partial) {
                    // Include the exact observation boundary even when it
                    // falls inside a grid cell. Never query a clipped cell
                    // as if the omitted portion were known.
                    const auto domain = _signal.domain();
                    for (const Rational& boundary: {domain.lower_bound() - t.lower,
                                                    domain.lower_bound() - t.upper,
                                                    domain.upper_bound() - t.lower,
                                                    domain.upper_bound() - t.upper}) {
                        if (left < boundary && boundary < right) {
                            right = boundary;
                        }
                    }
                }
                if constexpr (Cells) {
                    if (!cell(left, right)) {
                        return;
                    }
                }
                if (!point(right)) {
                    return;
                }
                left = right;
            }
        } else {
            const Rational first = t.lower + begin;
            const Rational last = t.lower + end;
            if constexpr (Partial) {
                if (dynamic_cast<const DiscreteTimeSignalInterface<P>*>(&_signal)) {
                    // The integer clock lattice is known even outside the
                    // observed prefix. A fractional window can contain no
                    // integer step and then retains its usual identity.
                    const Integer last_step = floor(last);
                    for (Integer k = ceil(first); k <= last_step; k += Integer(1)) {
                        if (!point(Rational(k) - t.lower)) {
                            return;
                        }
                    }
                    return;
                }
            }
            for (SizeType i = _signal.index(t.lower); i < _signal.size(); ++i) {
                const Rational ts = _signal.time(i);
                if (ts > last) {
                    break;
                }
                if (ts < first) {
                    continue;
                }
                if (!point(ts - t.lower)) {
                    return;
                }
            }
            if constexpr (Partial) {
                // Future irregular sample timestamps and even their count
                // are unknown. Do not invent a sample or a vacuous window.
                if (last > _signal.time(_signal.size() - 1)) {
                    missing();
                }
            }
        }
    }

    template<class Callback>
    void trace_times(const STLFormula& f, Callback callback) const
        requires(!Continuous)
    {
        const Rational horizon = f.horizon();
        for (SizeType i = 0; i < _signal.size(); ++i) {
            const Rational t = _signal.time(i);
            if (t + horizon > _signal.time(_signal.size() - 1)) {
                break;
            }
            callback(TimeWindow{t, t});
        }
    }
};

// One formula traversal, irrespective of arithmetic, aggregation or signal
// representation. Only full continuous standard monitoring requests cells.
template<class P, bool Continuous, class Policy>
class MonitorEngine {
  public:
    using Value = typename Policy::Value;
    using X = typename Policy::X;
    using F = typename X::RawType;
    using Signal = typename TimeDomain<P, Continuous, F>::Signal;

  private:
    static constexpr bool cells = Continuous && Same<P, ValidatedTag> && Policy::cover_cells;
    static constexpr bool allow_partial_horizon = Same<P, ValidatedTag> && Policy::cover_cells;
    TimeDomain<P, Continuous, F> _time;
    Policy _policy;
    struct Leaf {
        SizeType node;
        TimeWindow time;
        const STLAtomicPredicate* predicate;
    };
    std::vector<Leaf> _leaves;
    SizeType _remaining;
    std::map<const void*, std::map<STLSmoothMode, std::map<TimeWindow, Value, TimeWindowLess>>> _cache;
    std::map<const STLAtomicPredicate*, EffectiveScalarMultivariateFunction> _functions;

    Value atom(const STLAtomicPredicate& p, const TimeWindow& t) {
        auto it = _functions.find(&p);
        if (it == _functions.end()) {
            it = _functions.emplace(&p, p.margin(_time.space())).first;
        }
        const Bool strict = p.comparison() == STLComparison::Less || p.comparison() == STLComparison::Greater;
        if constexpr (allow_partial_horizon) {
            if (!_time.observed(t)) {
                return _policy.unknown();
            }
        }
        const Value value = _policy.atom(_time.observe(it->second, t), strict);
        if constexpr (!Policy::cover_cells) {
            if (_policy.recording()) {
                _leaves.push_back({value.node, t, &p});
            }
        }
        return value;
    }

    static bool decisive(const Value& value, bool minimum) {
        if constexpr (requires { Policy::decisive(value, minimum); }) {
            return Policy::decisive(value, minimum);
        } else {
            return false;
        }
    }

    Value boolean(const STLFormula& f, const TimeWindow& t, STLSmoothMode mode, bool minimum) {
        const auto first = evaluate(f.child(0), t, mode);
        if (decisive(first, minimum)) {
            return first;
        }
        return binary(first, evaluate(f.child(1), t, mode), mode, minimum);
    }

    Value binary(const Value& a, const Value& b, STLSmoothMode mode, bool minimum) {
        typename Policy::Aggregate aggregate(_policy, mode, minimum);
        aggregate.add(a);
        aggregate.add(b);
        return aggregate.result();
    }

    Value temporal(const STLFormula& f, const TimeWindow& t, STLSmoothMode mode, bool minimum) {
        typename Policy::Aggregate aggregate(_policy, mode, minimum);
        const auto add = [&](const TimeWindow& window) {
            aggregate.add(evaluate(f.child(0), window, mode));
            return !decisive(aggregate.result(), minimum);
        };
        _time.template visit<cells, allow_partial_horizon>(t, f.interval().lower(), f.interval().upper(), [&](const Rational& delay) { return add(shift(t, delay, delay)); }, [&](const Rational& a, const Rational& b) { return add(shift(t, a, b)); }, [&]() {
                if constexpr (allow_partial_horizon) { aggregate.add(_policy.unknown()); } });
        return aggregate.result();
    }

    Value until_or_release(const STLFormula& f, const TimeWindow& t, STLSmoothMode mode, bool dual) {
        const auto inner_mode = dual ? dual_mode(mode) : mode;
        const auto operand = [&](const STLFormula& child, const TimeWindow& window) {
            const Value value = evaluate(child, window, mode);
            return dual ? _policy.negate(value) : value;
        };
        typename Policy::Aggregate prefix(_policy, inner_mode, true);
        typename Policy::Aggregate answer(_policy, inner_mode, false);
        const Rational begin = f.interval().lower();
        const Rational end = f.interval().upper();
        // Cover the inclusive prefix before begin. Count begin itself only
        // once, in the witness traversal.
        _time.template visit<cells, allow_partial_horizon>(t, Rational(0), begin, [&](const Rational& d) {
                if (d < begin) { prefix.add(operand(f.child(0), shift(t, d, d))); }
                return !decisive(prefix.result(), true); }, [&](const Rational& a, const Rational& b) {
                prefix.add(operand(f.child(0), shift(t, a, b)));
                return !decisive(prefix.result(), true); }, [&]() {
                if constexpr (allow_partial_horizon) { prefix.add(_policy.unknown()); } });
        if (decisive(prefix.result(), true)) {
            return dual ? _policy.negate(answer.result()) : answer.result();
        }

        std::optional<Value> before;
        std::optional<TimeWindow> candidate_cell;
        _time.template visit<cells, allow_partial_horizon>(t, begin, end, [&](const Rational& d) {
                const auto point = shift(t, d, d);
                prefix.add(operand(f.child(0), point));
                if constexpr (cells) {
                    if (before) {
                        const auto range = _policy.prefix_range(*before, prefix.result());
                        if (!decisive(range, true)) {
                            answer.add(binary(range, operand(f.child(1), *candidate_cell), inner_mode, true));
                        }
                        if (decisive(answer.result(), false)) { return false; }
                        before.reset();
                        candidate_cell.reset();
                    }
                }
                if (decisive(prefix.result(), true)) { return false; }
                answer.add(binary(prefix.result(), operand(f.child(1), point), inner_mode, true));
                return !decisive(answer.result(), false); }, [&](const Rational& a, const Rational& b) {
                if constexpr (cells) {
                    before = prefix.result();
                    candidate_cell = shift(t, a, b);
                    prefix.add(operand(f.child(0), *candidate_cell));
                }
                return true; }, [&]() {
                if constexpr (allow_partial_horizon) {
                    // Any unobserved witness is constrained by the known
                    // inclusive prefix. This preserves prefix refutation
                    // and one-sided quantitative bounds.
                    answer.add(binary(prefix.result(), _policy.unknown(), inner_mode, true));
                } });
        const Value value = answer.result();
        return dual ? _policy.negate(value) : value;
    }

    Value compute(const STLFormula& f, const TimeWindow& t, STLSmoothMode mode) {
        return STLFormulaDetail::dispatch(f.kind(), [&](auto tag) -> Value {
            constexpr auto kind = decltype(tag)::value;
            if constexpr (kind == STLFormulaKind::TrueConstant) {
                return _policy.constant(true);
            } else if constexpr (kind == STLFormulaKind::FalseConstant) {
                return _policy.constant(false);
            } else if constexpr (kind == STLFormulaKind::Atom) {
                return atom(f.atomic_predicate(), t);
            } else if constexpr (kind == STLFormulaKind::Not) {
                return _policy.negate(evaluate(f.child(0), t, dual_mode(mode)));
            } else if constexpr (kind == STLFormulaKind::And) {
                return boolean(f, t, mode, true);
            } else if constexpr (kind == STLFormulaKind::Or) {
                return boolean(f, t, mode, false);
            } else if constexpr (kind == STLFormulaKind::Always) {
                return temporal(f, t, mode, true);
            } else if constexpr (kind == STLFormulaKind::Eventually) {
                return temporal(f, t, mode, false);
            } else if constexpr (kind == STLFormulaKind::Until) {
                return until_or_release(f, t, mode, false);
            } else {
                static_assert(kind == STLFormulaKind::Release);
                return until_or_release(f, t, mode, true);
            }
        });
    }

    Value evaluate(const STLFormula& f, const TimeWindow& t, STLSmoothMode mode) {
        if (_remaining == 0) {
            throw std::runtime_error("STL monitor evaluation budget exhausted");
        }
        --_remaining;
        auto& table = _cache[f.node_identity()][mode];
        const auto found = table.find(t);
        if (found != table.end()) {
            return found->second;
        }
        return table.emplace(t, compute(f, t, mode)).first->second;
    }

  public:
    template<class Semantics>
    MonitorEngine(const Signal& signal, const Semantics& semantics)
        : _time(signal, Rational(1)), _policy(semantics, std::get<typename F::PrecisionType>(signal.precision())), _remaining(std::numeric_limits<SizeType>::max()) {}
    template<class Semantics>
    MonitorEngine(const Signal& signal, const Semantics& semantics, const STLContinuousMonitorOptions& grid)
        : _time(signal, grid.maximum_step()), _policy(semantics, std::get<typename F::PrecisionType>(signal.precision())), _remaining(grid.maximum_evaluations()) {}

    Value at(const STLFormula& f, const TimeWindow& t, STLSmoothMode mode = STLSmoothMode::Conventional) {
        [[maybe_unused]] const bool complete = _time.check_query(f, t, Same<P, ValidatedTag>);
        if constexpr (Same<P, ValidatedTag>) {
            if constexpr (!allow_partial_horizon) {
                // The finite smooth objective depends on the full grid.
                if (!complete) {
                    return _policy.unknown();
                }
            } else if constexpr (!Continuous) {
                if (!_time.has_sampled_start(t)) {
                    return _policy.unknown();
                }
            }
        }
        return evaluate(f, t, mode);
    }

    X enclosure(const STLFormula& f, const TimeWindow& t)
        requires(Same<P, ValidatedTag> && !Policy::cover_cells)
    {
        if (!_time.check_query(f, t, true)) {
            return _policy.unknown().margin;
        }
        const X lower = evaluate(f, t, STLSmoothMode::LowerRobustness).margin;
        const X upper = evaluate(f, t, STLSmoothMode::UpperRobustness).margin;
        const X result(lower.lower_raw(), upper.upper_raw());
        check_margin(result);
        return result;
    }

    std::vector<std::pair<Rational, Vector<X>>> gradient(const STLFormula& f, const TimeWindow& t)
        requires(!Policy::cover_cells)
    {
        _time.check_query(f, t);
        _policy.enable_recording();
        const Value root = evaluate(f, t, STLSmoothMode::Conventional);
        const auto adjoints = _policy.adjoints(root);
        // Accumulate all occurrences (including shared formula nodes) at
        // the same relative time in the signal's declared coordinate order.
        std::map<TimeWindow, Vector<X>, TimeWindowLess> gradients;
        std::map<const STLAtomicPredicate*, std::vector<EffectiveScalarMultivariateFunction>> derivatives;
        const SizeType dimension = _time.space().dimension();
        for (const auto& leaf: _leaves) {
            auto g = gradients.try_emplace(leaf.time, dimension, X(0, _time.precision())).first;
            const X& weight = adjoints[leaf.node];
            if constexpr (Same<X, Approximation<typename X::RawType>>) {
                if (weight.raw() == 0) {
                    continue;
                }
            } else {
                if (weight.lower_raw() == 0 && weight.upper_raw() == 0) {
                    continue;
                }
            }
            auto d = derivatives.find(leaf.predicate);
            if (d == derivatives.end()) {
                std::vector<EffectiveScalarMultivariateFunction> partials;
                const auto& function = _functions.at(leaf.predicate);
                for (SizeType k = 0; k < dimension; ++k) {
                    partials.push_back(function.derivative(k));
                }
                d = derivatives.emplace(leaf.predicate, std::move(partials)).first;
            }
            for (SizeType k = 0; k < dimension; ++k) {
                const X partial = _time.observe(d->second[k], leaf.time);
                check_margin(partial);
                const X accumulated = g->second.get(k) + weight * partial;
                check_margin(accumulated);
                g->second.set(k, accumulated);
            }
        }
        std::vector<std::pair<Rational, Vector<X>>> result;
        for (auto& entry: gradients) {
            result.emplace_back(entry.first.lower - t.lower, std::move(entry.second));
        }
        return result;
    }

    template<class Project>
    auto trace(const STLFormula& f, Project project)
        requires(!Continuous)
    {
        using R = std::decay_t<decltype(project(TimeWindow{Rational(0), Rational(0)}))>;
        std::vector<R> result;
        _time.trace_times(f, [&](const TimeWindow& t) { result.push_back(project(t)); });
        return result;
    }

    std::vector<Value> trace(const STLFormula& f)
        requires(!Continuous)
    {
        return trace(f, [&](const TimeWindow& t) { return evaluate(f, t, STLSmoothMode::Conventional); });
    }
};

// Select the arithmetic once from the input trace, independently of semantics.
template<class P, bool Continuous, template<class, class> class Policy,
         class Signal, class Semantics, class Evaluate, class... Options>
auto dispatch_monitor(const Signal& signal, const Semantics& semantics, Evaluate evaluate, const Options&... options) {
    if (std::holds_alternative<MultiplePrecision>(signal.precision())) {
        MonitorEngine<P, Continuous, Policy<P, FloatMP>> monitor(signal, semantics, options...);
        return evaluate(monitor);
    }
    MonitorEngine<P, Continuous, Policy<P, FloatDP>> monitor(signal, semantics, options...);
    return evaluate(monitor);
}

template<class P, bool Continuous, template<class, class> class Policy, bool Enclosure = false,
         class Signal, class Semantics, class... Options>
STLObservation<P> quantitative_margin(const STLFormula& f, const Signal& signal,
                                      const TimeWindow& t, const Semantics& semantics, const Options&... options) {
    return dispatch_monitor<P, Continuous, Policy>(signal, semantics, [&](auto& monitor) -> STLObservation<P> {
        if constexpr (Enclosure) {
            return monitor.enclosure(f, t);
        } else {
            return monitor.at(f, t).margin;
        }
    }, options...);
}

template<class P, template<class, class> class Policy, bool Enclosure = false, class Semantics>
STLRobustnessTrace<P> quantitative_trace(const STLFormula& f, const SampledSignalInterface<P>& signal,
                                        const Semantics& semantics) {
    return dispatch_monitor<P, false, Policy>(signal, semantics, [&](auto& monitor) -> STLRobustnessTrace<P> {
        using X = typename std::decay_t<decltype(monitor)>::X;
        std::vector<X> result;
        if constexpr (Enclosure) {
            result = monitor.trace(f, [&](const TimeWindow& t) { return monitor.enclosure(f, t); });
        } else {
            for (const auto& value: monitor.trace(f)) {
                result.push_back(value.margin);
            }
        }
        using Values = typename STLRobustnessTrace<P>::Values;
        return STLRobustnessTrace<P>(signal.precision(), Values(std::in_place_type<std::vector<X>>, std::move(result)));
    });
}

template<class P, bool Continuous, class Signal, class... Options>
STLRobustnessGradient<P> quantitative_gradient(const STLFormula& f, const Signal& signal,
                                              const TimeWindow& t, const STLSmoothSemantics& semantics,
                                              const Options&... options) {
    return dispatch_monitor<P, Continuous, SmoothPolicy>(signal, semantics, [&](auto& monitor) -> STLRobustnessGradient<P> {
        auto result = monitor.gradient(f, t);
        using Result = decltype(result);
        using Values = typename STLRobustnessGradient<P>::Values;
        return STLRobustnessGradient<P>(signal.precision(), Values(std::in_place_type<Result>, std::move(result)));
    }, options...);
}

} // namespace

Bool satisfies(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const Rational& t) {
    return dispatch_monitor<ApproximateTag, false, SatisfactionPolicy>(s, STLStandardSemantics(), [&](auto& monitor) {
        return monitor.at(f, {t, t});
    });
}
FloatDPApproximation robustness(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const Rational& t) {
    return robustness(f, s, t, STLStandardSemantics());
}
FloatDPApproximation robustness(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const Rational& t, const STLStandardSemantics&) {
    stl_require_dp(s.precision());
    return std::get<FloatDPApproximation>(standard_robustness(f, s, t));
}
STLObservation<ApproximateTag> standard_robustness(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const Rational& t) {
    return quantitative_margin<ApproximateTag, false, StandardPolicy>(f, s, {t, t}, STLStandardSemantics());
}
FloatDPApproximation robustness(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const Rational& t, const STLSmoothSemantics& semantics) {
    stl_require_dp(s.precision());
    return std::get<FloatDPApproximation>(smooth_robustness(f, s, t, semantics));
}
STLObservation<ApproximateTag> smooth_robustness(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const Rational& t, const STLSmoothSemantics& semantics) {
    return quantitative_margin<ApproximateTag, false, SmoothPolicy>(f, s, {t, t}, semantics);
}

Bool satisfies(const STLFormula& f, const ContinuousTimeSignalInterface<ApproximateTag>& s, const Rational& t, const STLContinuousMonitorOptions& grid) {
    return dispatch_monitor<ApproximateTag, true, SatisfactionPolicy>(s, STLStandardSemantics(), [&](auto& monitor) {
        return monitor.at(f, {t, t});
    }, grid);
}
FloatDPApproximation robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ApproximateTag>& s, const Rational& t, const STLContinuousMonitorOptions& grid) {
    return robustness(f, s, t, STLStandardSemantics(), grid);
}
FloatDPApproximation robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ApproximateTag>& s, const Rational& t, const STLStandardSemantics&, const STLContinuousMonitorOptions& grid) {
    stl_require_dp(s.precision());
    return std::get<FloatDPApproximation>(standard_robustness(f, s, t, grid));
}
STLObservation<ApproximateTag> standard_robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ApproximateTag>& s, const Rational& t, const STLContinuousMonitorOptions& grid) {
    return quantitative_margin<ApproximateTag, true, StandardPolicy>(f, s, {t, t}, STLStandardSemantics(), grid);
}
FloatDPApproximation robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ApproximateTag>& s, const Rational& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    stl_require_dp(s.precision());
    return std::get<FloatDPApproximation>(smooth_robustness(f, s, t, semantics, grid));
}
STLObservation<ApproximateTag> smooth_robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ApproximateTag>& s, const Rational& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    return quantitative_margin<ApproximateTag, true, SmoothPolicy>(f, s, {t, t}, semantics, grid);
}

ValidatedKleenean satisfies(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t) {
    return dispatch_monitor<ValidatedTag, false, SatisfactionPolicy>(s, STLStandardSemantics(), [&](auto& monitor) {
        return monitor.at(f, {t, t});
    });
}
FloatDPBounds robustness(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t) {
    return robustness(f, s, t, STLStandardSemantics());
}
FloatDPBounds robustness(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t, const STLStandardSemantics&) {
    stl_require_dp(s.precision());
    return std::get<FloatDPBounds>(standard_robustness(f, s, t));
}
STLObservation<ValidatedTag> standard_robustness(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t) {
    return quantitative_margin<ValidatedTag, false, StandardPolicy>(f, s, {t, t}, STLStandardSemantics());
}
FloatDPBounds robustness(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t, const STLSmoothSemantics& semantics) {
    stl_require_dp(s.precision());
    return std::get<FloatDPBounds>(smooth_robustness(f, s, t, semantics));
}
STLObservation<ValidatedTag> smooth_robustness(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t, const STLSmoothSemantics& semantics) {
    return quantitative_margin<ValidatedTag, false, SmoothPolicy>(f, s, {t, t}, semantics);
}
FloatDPBounds smooth_robustness_enclosure(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t,
                                          const STLSmoothSemantics& semantics) {
    stl_require_dp(s.precision());
    return std::get<FloatDPBounds>(smooth_robustness_bounds(f, s, t, semantics));
}
STLObservation<ValidatedTag> smooth_robustness_bounds(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t, const STLSmoothSemantics& semantics) {
    return quantitative_margin<ValidatedTag, false, SmoothPolicy, true>(f, s, {t, t}, semantics);
}

ValidatedKleenean satisfies(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t, const STLContinuousMonitorOptions& grid) {
    return dispatch_monitor<ValidatedTag, true, SatisfactionPolicy>(s, STLStandardSemantics(), [&](auto& monitor) {
        return monitor.at(f, {t, t});
    }, grid);
}
FloatDPBounds robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t, const STLContinuousMonitorOptions& grid) {
    return robustness(f, s, t, STLStandardSemantics(), grid);
}
FloatDPBounds robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t, const STLStandardSemantics&, const STLContinuousMonitorOptions& grid) {
    stl_require_dp(s.precision());
    return std::get<FloatDPBounds>(standard_robustness(f, s, t, grid));
}
STLObservation<ValidatedTag> standard_robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t, const STLContinuousMonitorOptions& grid) {
    return quantitative_margin<ValidatedTag, true, StandardPolicy>(f, s, {t, t}, STLStandardSemantics(), grid);
}
FloatDPBounds robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    stl_require_dp(s.precision());
    return std::get<FloatDPBounds>(smooth_robustness(f, s, t, semantics, grid));
}
STLObservation<ValidatedTag> smooth_robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    return quantitative_margin<ValidatedTag, true, SmoothPolicy>(f, s, {t, t}, semantics, grid);
}
FloatDPBounds smooth_robustness_enclosure(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t,
                                          const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    stl_require_dp(s.precision());
    return std::get<FloatDPBounds>(smooth_robustness_bounds(f, s, t, semantics, grid));
}
STLObservation<ValidatedTag> smooth_robustness_bounds(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    return quantitative_margin<ValidatedTag, true, SmoothPolicy, true>(f, s, {t, t}, semantics, grid);
}

ValidatedKleenean satisfies(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t, const STLContinuousMonitorOptions& grid) {
    return dispatch_monitor<ValidatedTag, true, SatisfactionPolicy>(s, STLStandardSemantics(), [&](auto& monitor) {
        return monitor.at(f, {t.lower_bound(), t.upper_bound()});
    }, grid);
}
FloatDPBounds robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t, const STLContinuousMonitorOptions& grid) {
    return robustness(f, s, t, STLStandardSemantics(), grid);
}
FloatDPBounds robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t, const STLStandardSemantics&, const STLContinuousMonitorOptions& grid) {
    stl_require_dp(s.precision());
    return std::get<FloatDPBounds>(standard_robustness(f, s, t, grid));
}
STLObservation<ValidatedTag> standard_robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t, const STLContinuousMonitorOptions& grid) {
    return quantitative_margin<ValidatedTag, true, StandardPolicy>(f, s, {t.lower_bound(), t.upper_bound()}, STLStandardSemantics(), grid);
}
FloatDPBounds robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    stl_require_dp(s.precision());
    return std::get<FloatDPBounds>(smooth_robustness(f, s, t, semantics, grid));
}
STLObservation<ValidatedTag> smooth_robustness(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    return quantitative_margin<ValidatedTag, true, SmoothPolicy>(f, s, {t.lower_bound(), t.upper_bound()}, semantics, grid);
}
FloatDPBounds smooth_robustness_enclosure(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t,
                                          const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    stl_require_dp(s.precision());
    return std::get<FloatDPBounds>(smooth_robustness_bounds(f, s, t, semantics, grid));
}
STLObservation<ValidatedTag> smooth_robustness_bounds(const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    return quantitative_margin<ValidatedTag, true, SmoothPolicy, true>(f, s, {t.lower_bound(), t.upper_bound()}, semantics, grid);
}

std::vector<Bool> satisfaction_trace(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s) {
    return dispatch_monitor<ApproximateTag, false, SatisfactionPolicy>(s, STLStandardSemantics(), [&](auto& monitor) {
        return monitor.trace(f);
    });
}
std::vector<FloatDPApproximation> robustness_trace(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s) {
    return robustness_trace(f, s, STLStandardSemantics());
}
std::vector<FloatDPApproximation> robustness_trace(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const STLStandardSemantics&) {
    stl_require_dp(s.precision());
    return std::get<std::vector<FloatDPApproximation>>(standard_robustness_trace(f, s).values());
}
STLRobustnessTrace<ApproximateTag> standard_robustness_trace(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s) {
    return quantitative_trace<ApproximateTag, StandardPolicy>(f, s, STLStandardSemantics());
}
std::vector<FloatDPApproximation> robustness_trace(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const STLSmoothSemantics& semantics) {
    stl_require_dp(s.precision());
    return std::get<std::vector<FloatDPApproximation>>(smooth_robustness_trace(f, s, semantics).values());
}
STLRobustnessTrace<ApproximateTag> smooth_robustness_trace(const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const STLSmoothSemantics& semantics) {
    return quantitative_trace<ApproximateTag, SmoothPolicy>(f, s, semantics);
}

std::vector<ValidatedKleenean> satisfaction_trace(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s) {
    return dispatch_monitor<ValidatedTag, false, SatisfactionPolicy>(s, STLStandardSemantics(), [&](auto& monitor) {
        return monitor.trace(f);
    });
}
std::vector<FloatDPBounds> robustness_trace(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s) {
    return robustness_trace(f, s, STLStandardSemantics());
}
std::vector<FloatDPBounds> robustness_trace(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const STLStandardSemantics&) {
    stl_require_dp(s.precision());
    return std::get<std::vector<FloatDPBounds>>(standard_robustness_trace(f, s).values());
}
STLRobustnessTrace<ValidatedTag> standard_robustness_trace(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s) {
    return quantitative_trace<ValidatedTag, StandardPolicy>(f, s, STLStandardSemantics());
}
std::vector<FloatDPBounds> robustness_trace(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const STLSmoothSemantics& semantics) {
    stl_require_dp(s.precision());
    return std::get<std::vector<FloatDPBounds>>(smooth_robustness_trace(f, s, semantics).values());
}
STLRobustnessTrace<ValidatedTag> smooth_robustness_trace(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const STLSmoothSemantics& semantics) {
    return quantitative_trace<ValidatedTag, SmoothPolicy>(f, s, semantics);
}

std::vector<FloatDPBounds> smooth_robustness_enclosure_trace(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s,
                                                             const STLSmoothSemantics& semantics) {
    stl_require_dp(s.precision());
    return std::get<std::vector<FloatDPBounds>>(smooth_robustness_bounds_trace(f, s, semantics).values());
}
STLRobustnessTrace<ValidatedTag> smooth_robustness_bounds_trace(const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s,
                                                             const STLSmoothSemantics& semantics) {
    return quantitative_trace<ValidatedTag, SmoothPolicy, true>(f, s, semantics);
}

std::vector<std::pair<Rational, Vector<FloatDPApproximation>>> robustness_gradient(
    const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const Rational& t,
    const STLSmoothSemantics& semantics) {
    stl_require_dp(s.precision());
    return std::get<std::vector<std::pair<Rational, Vector<FloatDPApproximation>>>>(smooth_robustness_gradient(f, s, t, semantics).values());
}
STLRobustnessGradient<ApproximateTag> smooth_robustness_gradient(
    const STLFormula& f, const SampledSignalInterface<ApproximateTag>& s, const Rational& t,
    const STLSmoothSemantics& semantics) {
    return quantitative_gradient<ApproximateTag, false>(f, s, {t, t}, semantics);
}

std::vector<std::pair<Rational, Vector<FloatDPBounds>>> robustness_gradient(
    const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t,
    const STLSmoothSemantics& semantics) {
    stl_require_dp(s.precision());
    return std::get<std::vector<std::pair<Rational, Vector<FloatDPBounds>>>>(smooth_robustness_gradient(f, s, t, semantics).values());
}
STLRobustnessGradient<ValidatedTag> smooth_robustness_gradient(
    const STLFormula& f, const SampledSignalInterface<ValidatedTag>& s, const Rational& t,
    const STLSmoothSemantics& semantics) {
    return quantitative_gradient<ValidatedTag, false>(f, s, {t, t}, semantics);
}

std::vector<std::pair<Rational, Vector<FloatDPApproximation>>> robustness_gradient(
    const STLFormula& f, const ContinuousTimeSignalInterface<ApproximateTag>& s, const Rational& t,
    const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    stl_require_dp(s.precision());
    return std::get<std::vector<std::pair<Rational, Vector<FloatDPApproximation>>>>(smooth_robustness_gradient(f, s, t, semantics, grid).values());
}
STLRobustnessGradient<ApproximateTag> smooth_robustness_gradient(
    const STLFormula& f, const ContinuousTimeSignalInterface<ApproximateTag>& s, const Rational& t,
    const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    return quantitative_gradient<ApproximateTag, true>(f, s, {t, t}, semantics, grid);
}

std::vector<std::pair<Rational, Vector<FloatDPBounds>>> robustness_gradient(
    const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t,
    const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    stl_require_dp(s.precision());
    return std::get<std::vector<std::pair<Rational, Vector<FloatDPBounds>>>>(smooth_robustness_gradient(f, s, t, semantics, grid).values());
}
STLRobustnessGradient<ValidatedTag> smooth_robustness_gradient(
    const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const Rational& t,
    const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    return quantitative_gradient<ValidatedTag, true>(f, s, {t, t}, semantics, grid);
}

std::vector<std::pair<Rational, Vector<FloatDPBounds>>> robustness_gradient(
    const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t,
    const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    stl_require_dp(s.precision());
    return std::get<std::vector<std::pair<Rational, Vector<FloatDPBounds>>>>(smooth_robustness_gradient(f, s, t, semantics, grid).values());
}
STLRobustnessGradient<ValidatedTag> smooth_robustness_gradient(
    const STLFormula& f, const ContinuousTimeSignalInterface<ValidatedTag>& s, const RationalInterval& t,
    const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
    return quantitative_gradient<ValidatedTag, true>(f, s, {t.lower_bound(), t.upper_bound()}, semantics, grid);
}

namespace {

/** @brief Search provider candidates without knowing their numerical representation. */
template<class Signal, class Evaluate>
typename SignalFamilyInterface<Signal>::WitnessHandle search_signal_witness(
    const SignalFamilyInterface<Signal>& family, const STLSignalFamilyMonitorOptions& options, Evaluate evaluate) {
    using Handle = typename SignalFamilyInterface<Signal>::WitnessHandle;
    struct Work {
        Handle candidate;
        SizeType depth;
    };
    std::deque<Work> pending;
    SizeType tested = 0u;
    const auto enqueue = [&](const Handle& candidate, SizeType depth) {
        if (pending.size() >= options.maximum_witness_candidates - tested) {
            return false;
        }
        if (!candidate) {
            throw std::invalid_argument("Null STL witness candidate");
        }
        stl_require_same_precision(candidate->precision(), family.precision());
        pending.push_back({candidate, depth});
        return pending.size() < options.maximum_witness_candidates - tested;
    };
    if (options.maximum_witness_candidates != 0u) {
        family.visit_witness_candidates([&](const Handle& candidate) { return enqueue(candidate, 0u); });
    }
    while (!pending.empty() && tested < options.maximum_witness_candidates) {
        auto work = std::move(pending.front());
        pending.pop_front();
        ++tested;
        if (const auto signal = work.candidate->certify()) {
            stl_require_same_precision(signal->precision(), work.candidate->precision());
            const auto result = evaluate(*signal);
            if (definitely(result)) {
                return work.candidate;
            }
            if (!possibly(result)) {
                continue;
            }
        }
        if (work.depth < options.maximum_refinement_depth &&
            pending.size() < options.maximum_witness_candidates - tested) {
            for (const auto& child: work.candidate->refine()) {
                if (!enqueue(child, work.depth + 1u)) {
                    break;
                }
            }
        }
    }
    return {};
}

/** @brief Quantify over provider evidence without knowing its numerical representation. */
template<class Signal, class Evaluate>
ValidatedKleenean quantify_exists(const SignalFamilyInterface<Signal>& family,
                                  const STLSignalFamilyMonitorOptions& options, Evaluate evaluate) {
    // Refutation requires a complete outer cover, never just a failed
    // witness search or an inconclusive signal.
    SizeType covered = 0u;
    bool refuted = true;
    const bool complete_cover = family.visit_cover([&](const Signal& signal) {
        if (!refuted || covered >= options.maximum_cover_signals) {
            refuted = false;
            return false;
        }
        ++covered;
        stl_require_same_precision(signal.precision(), family.precision());
        refuted = !possibly(evaluate(signal));
        return refuted;
    });
    if (complete_cover && refuted) {
        return ValidatedKleenean(false);
    }

    if (search_signal_witness(family, options, evaluate)) {
        return ValidatedKleenean(true);
    }
    return ValidatedKleenean(LogicalValue::INDETERMINATE);
}

void check_family_query_time(const Rational& time) {
    if (!is_finite(time)) {
        throw std::invalid_argument("STL family query requires a finite time");
    }
}

} // namespace

SampledSignalFamilyInterface::WitnessHandle find_signal_witness(
    const STLFormula& formula, const SampledSignalFamilyInterface& family, const Rational& time,
    const STLSignalFamilyMonitorOptions& options) {
    check_family_query_time(time);
    return search_signal_witness(family, options, [&](const auto& signal) { return satisfies(formula, signal, time); });
}

DiscreteTimeSignalFamilyInterface::WitnessHandle find_signal_witness(
    const STLFormula& formula, const DiscreteTimeSignalFamilyInterface& family, const Rational& time,
    const STLSignalFamilyMonitorOptions& options) {
    check_family_query_time(time);
    return search_signal_witness(family, options, [&](const auto& signal) { return satisfies(formula, signal, time); });
}

ContinuousTimeSignalFamilyInterface::WitnessHandle find_signal_witness(
    const STLFormula& formula, const ContinuousTimeSignalFamilyInterface& family, const Rational& time,
    const STLSignalFamilyMonitorOptions& options, const STLContinuousMonitorOptions& continuous) {
    check_family_query_time(time);
    return search_signal_witness(family, options, [&](const auto& signal) { return satisfies(formula, signal, time, continuous); });
}

ValidatedKleenean exists(const STLFormula& formula, const SampledSignalFamilyInterface& family, const Rational& time,
                         const STLSignalFamilyMonitorOptions& options) {
    check_family_query_time(time);
    return quantify_exists(family, options, [&](const auto& signal) { return satisfies(formula, signal, time); });
}

ValidatedKleenean all(const STLFormula& formula, const SampledSignalFamilyInterface& family, const Rational& time,
                      const STLSignalFamilyMonitorOptions& options) {
    return !exists(!formula, family, time, options);
}

ValidatedKleenean exists(const STLFormula& formula, const DiscreteTimeSignalFamilyInterface& family, const Rational& time,
                         const STLSignalFamilyMonitorOptions& options) {
    check_family_query_time(time);
    return quantify_exists(family, options, [&](const auto& signal) { return satisfies(formula, signal, time); });
}

ValidatedKleenean all(const STLFormula& formula, const DiscreteTimeSignalFamilyInterface& family, const Rational& time,
                      const STLSignalFamilyMonitorOptions& options) {
    return !exists(!formula, family, time, options);
}

ValidatedKleenean exists(const STLFormula& formula, const ContinuousTimeSignalFamilyInterface& family, const Rational& time,
                         const STLSignalFamilyMonitorOptions& options, const STLContinuousMonitorOptions& continuous) {
    check_family_query_time(time);
    return quantify_exists(family, options, [&](const auto& signal) { return satisfies(formula, signal, time, continuous); });
}

ValidatedKleenean all(const STLFormula& formula, const ContinuousTimeSignalFamilyInterface& family, const Rational& time,
                      const STLSignalFamilyMonitorOptions& options, const STLContinuousMonitorOptions& continuous) {
    return !exists(!formula, family, time, options, continuous);
}

} // namespace Ariadne
