/***************************************************************************
 *            tests/benchmark_stl_precision.cpp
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

/** @file tests/benchmark_stl_precision.cpp
 *  @brief Local comparison of STL DP and MP at identical numerical workloads.
 */

#include <algorithm>
#include <array>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "ariadne-stl.hpp"

using namespace Ariadne;

namespace {

constexpr SizeType sample_count = 64u;
constexpr SizeType trial_count = 5u;

// Both arithmetic types use the same numerical observation provider, not
// DP compact-set geometry versus MP interval vectors. State generation and
// allocation are outside the timed interval. No data are converted from DP.
template<class P, class Float>
class BenchmarkTrace final : public SampledSignalInterface<P> {
    using Base = SampledSignalInterface<P>;
    using X = typename STLNumericTraits<P, Float>::ScalarType;
    using PR = typename Float::PrecisionType;
    RealSpace _space;
    PR _pr;
    std::vector<Vector<X>> _states;
    mutable SizeType _observations = 0u;

  protected:
    typename Base::ObservationType observe_impl(const EffectiveScalarMultivariateFunction& f, SizeType i) const override {
        ++_observations;
        return stl_observation_range(f, _states.at(i), _pr);
    }

  public:
    BenchmarkTrace(const RealSpace& space, PR pr, const Rational& shift)
        : Base(pr), _space(space), _pr(pr) {
        _states.reserve(sample_count);
        for (SizeType i = 0; i < sample_count; ++i) {
            const Rational x = Rational(2) + shift + Rational(Integer(i % 8u), Integer(16));
            const Rational y = Rational(2) + Rational(Integer(i % 5u), Integer(16));
            if constexpr (Same<P, ValidatedTag>) {
                const Rational radius(1, 16);
                _states.emplace_back(Vector<X>{X(x - radius, x + radius, pr), X(y - radius, y + radius, pr)});
            } else {
                _states.emplace_back(Vector<X>{X(x, pr), X(y, pr)});
            }
        }
    }
    const RealSpace& space() const override { return _space; }
    SizeType size() const override { return _states.size(); }
    Rational time(SizeType i) const override { return Rational(Integer(i)); }
    typename Base::ValueType value(SizeType) const override {
        throw std::logic_error("Benchmark uses the common numerical observation oracle");
    }
    SizeType observations() const { return _observations; }
};

class BenchmarkWitness final : public SampledSignalFamilyInterface::WitnessCandidate {
    using Base = SignalWitnessCandidateInterface<SampledSignalInterface<ValidatedTag>>;
    SignalHandle _signal;
  public:
    explicit BenchmarkWitness(SignalHandle signal)
        : Base(signal->precision()), _signal(std::move(signal)) {}
    SignalHandle certify() const override { return _signal; }
};

class BenchmarkFamily final : public SampledSignalFamilyInterface {
    using SignalHandle = WitnessCandidate::SignalHandle;
    SignalHandle _first;
    SignalHandle _second;
    WitnessHandle _witness;
  public:
    BenchmarkFamily(SignalHandle first, SignalHandle second)
        : SampledSignalFamilyInterface(first->precision()), _first(std::move(first)), _second(std::move(second)),
          _witness(std::make_shared<BenchmarkWitness>(_first)) {
        stl_require_same_precision(_second->precision(), precision());
    }
    bool visit_cover(const CoverVisitor& visit) const override {
        return visit(*_first) && visit(*_second);
    }
    void visit_witness_candidates(const WitnessVisitor& visit) const override {
        (void)visit(_witness);
    }
};

template<class... X>
SizeType positive_margin(const std::variant<X...>& value) {
    return std::visit([](const auto& concrete) -> SizeType {
        using Scalar = std::decay_t<decltype(concrete)>;
        if constexpr (Same<Scalar, Approximation<typename Scalar::RawType>>) {
            return is_finite(concrete.raw()) && concrete.raw() > 0 ? 1u : 0u;
        } else {
            return is_finite(concrete.lower_raw()) && is_finite(concrete.upper_raw()) && concrete.lower_raw() > 0 ? 1u : 0u;
        }
    }, value);
}

template<class Result>
SizeType result_size(const Result& value) {
    return std::visit([](const auto& data) -> SizeType { return data.size(); }, value.values());
}

// One warm-up, then five identical timed batches. The observation counts
// and result signatures must be stable. CSV is written directly to stdout,
// without logger wrapping or output in the measured interval.
template<class Operation, class Counter>
void measure(const char* precision, const char* paradigm, const char* operation,
             SizeType repetitions, Operation invoke, Counter count) {
    const auto warm_before = count();
    const SizeType expected = invoke();
    const SizeType calls = count() - warm_before;
    if (expected == 0u || calls == 0u) {
        throw std::runtime_error(std::string("Invalid benchmark workload: ") + operation);
    }
    std::array<double, trial_count> timings{};
    for (auto& timing: timings) {
        const SizeType before = count();
        SizeType digest = 0u;
        const auto start = std::chrono::steady_clock::now();
        for (SizeType i = 0; i < repetitions; ++i) {
            digest += invoke();
        }
        const auto stop = std::chrono::steady_clock::now();
        if (digest != expected * repetitions || count() - before != calls * repetitions) {
            throw std::runtime_error(std::string("Benchmark workload changed: ") + operation);
        }
        timing = std::chrono::duration<double, std::nano>(stop - start).count() / static_cast<double>(repetitions);
    }
    std::sort(timings.begin(), timings.end());
    std::cout << precision << ',' << paradigm << ',' << operation << ',' << sample_count << ','
              << repetitions << ',' << trial_count << ',' << calls << ',' << expected << ','
              << std::fixed << std::setprecision(1) << timings[trial_count / 2u] << ',' << timings.front() << '\n';
}

template<class P, class Float>
void run(const char* label, typename Float::PrecisionType pr, SizeType repetitions) {
    const char* paradigm = Same<P, ApproximateTag> ? "approximate" : "validated";
    const RealVariable x("x"), y("y");
    const RealSpace space({x, y});
    const auto f = make_function(space, sqr(RealExpression(x)) + RealExpression(y));
    const auto p = predicate(sqr(RealExpression(x)) + RealExpression(y) > 0);
    const auto q = predicate(RealExpression(x) + 2 * RealExpression(y) > 0);
    const auto formula = G(p && q, {0, 8});
    const STLSmoothSemantics smooth(2);
    using Trace = BenchmarkTrace<P, Float>;
    const auto trace = std::make_shared<Trace>(space, pr, Rational(0));
    const auto& signal = *trace;
    const auto counter = [&]() { return trace->observations(); };

    // Validate the native result descriptor before timing.
    stl_require_same_precision(stl_observation_precision(signal.observe(f, 0u)), signal.precision());
    stl_require_same_precision(stl_observation_precision(standard_robustness(formula, signal, 0)), signal.precision());
    stl_require_same_precision(stl_observation_precision(smooth_robustness(formula, signal, 0, smooth)), signal.precision());
    stl_require_same_precision(smooth_robustness_gradient(formula, signal, 0, smooth).precision(), signal.precision());

    measure(label, paradigm, "observations_batch64", repetitions, [&]() {
        SizeType result = 0u;
        for (SizeType i = 0; i < sample_count; ++i) {
            result += positive_margin(signal.observe(f, i));
        }
        return result;
    }, counter);
    measure(label, paradigm, "qualitative", repetitions, [&]() -> SizeType {
        const auto result = satisfies(formula, signal, 0);
        if constexpr (Same<P, ApproximateTag>) {
            return result ? 1u : 0u;
        } else {
            return definitely(result) ? 1u : 0u;
        }
    }, counter);
    measure(label, paradigm, "standard", repetitions, [&]() {
        return positive_margin(standard_robustness(formula, signal, 0));
    }, counter);
    measure(label, paradigm, "smooth", repetitions, [&]() {
        return positive_margin(smooth_robustness(formula, signal, 0, smooth));
    }, counter);
    measure(label, paradigm, "standard_trace", repetitions, [&]() {
        return result_size(standard_robustness_trace(formula, signal));
    }, counter);
    measure(label, paradigm, "smooth_trace", repetitions, [&]() {
        return result_size(smooth_robustness_trace(formula, signal, smooth));
    }, counter);
    measure(label, paradigm, "gradient", repetitions, [&]() {
        return result_size(smooth_robustness_gradient(formula, signal, 0, smooth));
    }, counter);

    if constexpr (Same<P, ValidatedTag>) {
        measure(label, paradigm, "smooth_bounds", repetitions, [&]() {
            return positive_margin(smooth_robustness_bounds(formula, signal, 0, smooth));
        }, counter);
        // Each candidate encloses an explicitly generated exact dyadic
        // trajectory. The two outer pieces cover this two-trajectory family.
        const auto second = std::make_shared<Trace>(space, pr, Rational(1, 8));
        const BenchmarkFamily family(trace, second);
        const auto both = [&]() { return trace->observations() + second->observations(); };
        measure(label, paradigm, "forall_two_traces", repetitions, [&]() -> SizeType {
            return definitely(A(formula, family, 0)) ? 1u : 0u;
        }, both);
        measure(label, paradigm, "exists_witness", repetitions, [&]() -> SizeType {
            return definitely(E(formula, family, 0)) ? 1u : 0u;
        }, both);
    }
}

template<class Float>
void run_precision(const char* label, typename Float::PrecisionType pr, SizeType repetitions) {
    run<ApproximateTag, Float>(label, pr, repetitions);
    run<ValidatedTag, Float>(label, pr, repetitions);
}

} // namespace

int main(int argc, char** argv) {
    try {
        SizeType repetitions = 20u;
        if (argc > 2) {
            throw std::invalid_argument("Usage: benchmark_stl_precision [repetitions]");
        }
        if (argc == 2) {
            std::size_t consumed = 0u;
            const std::string argument(argv[1]);
            const auto n = std::stoull(argument, &consumed);
            if (consumed != argument.size() || n == 0u || n > 100000u) {
                throw std::invalid_argument("Repetitions must be in [1,100000]");
            }
            repetitions = static_cast<SizeType>(n);
        }
        std::cout << "precision,paradigm,operation,samples,repetitions,trials,observations_per_call,result_signature,median_ns_per_call,min_ns_per_call\n";
        run_precision<FloatDP>("DP53", dp, repetitions);
        run_precision<FloatMP>("MP53", MultiplePrecision(53u), repetitions);
        run_precision<FloatMP>("MP128", MultiplePrecision(128u), repetitions);
        run_precision<FloatMP>("MP256", MultiplePrecision(256u), repetitions);
    } catch (const std::exception& e) {
        std::cerr << "STL benchmark failed: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
