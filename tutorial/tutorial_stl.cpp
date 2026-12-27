/***************************************************************************
 *            tutorial/tutorial_stl.cpp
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

/** @file tutorial/tutorial_stl.cpp
 *  @brief Monitor sampled reach-avoid and continuous-time safety specifications.
 */

#include <iostream>
#include <memory>
#include <utility>
#include <variant>

#include "ariadne-stl.hpp"

using namespace Ariadne;

namespace {

template<class... X>
void print_observation(const std::variant<X...>& observation) {
    std::visit([](const auto& value) { std::cout << value << '\n'; }, observation);
}

template<class P>
void print_gradient(const STLRobustnessGradient<P>& gradient) {
    std::visit([](const auto& entries) {
        for (const auto& entry: entries) {
            std::cout << "Sensitivity at delay " << entry.first << ": " << entry.second << '\n';
        }
    },
               gradient.values());
}

// Each of these candidates represents one explicitly constructed physical
// trajectory. Its certification is not inferred from an arbitrary outer box.
class ConstantTraceWitness final : public SampledSignalFamilyInterface::WitnessCandidate {
    SignalHandle _signal;

  public:
    explicit ConstantTraceWitness(SignalHandle signal)
        : SignalWitnessCandidateInterface<SampledSignalInterface<ValidatedTag>>(signal->precision()), _signal(std::move(signal)) {}
    SignalHandle certify() const override { return _signal; }
};

class TwoTraceFamily final : public SampledSignalFamilyInterface {
    using SignalHandle = WitnessCandidate::SignalHandle;
    SignalHandle _first;
    SignalHandle _second;
    WitnessHandle _first_witness;
    WitnessHandle _second_witness;

  public:
    TwoTraceFamily(SignalHandle first, SignalHandle second)
        : SampledSignalFamilyInterface(first->precision()), _first(std::move(first)), _second(std::move(second)),
          _first_witness(std::make_shared<ConstantTraceWitness>(_first)),
          _second_witness(std::make_shared<ConstantTraceWitness>(_second)) {
        stl_require_same_precision(_second->precision(), precision());
    }
    bool visit_cover(const CoverVisitor& visit) const override {
        return visit(*_first) && visit(*_second);
    }
    void visit_witness_candidates(const WitnessVisitor& visit) const override {
        if (visit(_first_witness)) {
            (void)visit(_second_witness);
        }
    }
};

} // namespace

int main() {
    RealVariable x("x"), y("y");
    const auto safe = predicate(sqr(x - 2) + sqr(y) > Real(Rational(169, 400)));
    const auto goal = predicate(sqr(x - 4) + sqr(y) <= Real(Rational(1, 16)));
    const auto specification = U(safe, goal, {0, 6});

    STLSampledSignal signal(RealSpace({x, y}));
    signal.append(0, {FloatDPApproximation(0, dp), FloatDPApproximation(0, dp)});
    signal.append(1, {FloatDPApproximation(0.8, dp), FloatDPApproximation(0.5, dp)});
    signal.append(2, {FloatDPApproximation(1.5, dp), FloatDPApproximation(0.9, dp)});
    signal.append(3, {FloatDPApproximation(2.3, dp), FloatDPApproximation(0.9, dp)});
    signal.append(4, {FloatDPApproximation(3.1, dp), FloatDPApproximation(0.5, dp)});
    signal.append(5, {FloatDPApproximation(4, dp), FloatDPApproximation(0, dp)});
    signal.append(6, {FloatDPApproximation(4.8, dp), FloatDPApproximation(0, dp)});

    std::cout << specification << '\n';
    std::cout << "Sampled satisfaction: " << satisfies(specification, signal, 0) << '\n';
    std::cout << "Sampled robustness: ";
    print_observation(standard_robustness(specification, signal, 0));
    const STLSmoothSemantics smooth_semantics(Rational(10));
    std::cout << "Sampled smooth robustness: ";
    print_observation(smooth_robustness(specification, signal, 0, smooth_semantics));
    print_gradient(smooth_robustness_gradient(specification, signal, 0, smooth_semantics));
    // A separate exact trajectory x(t)=t on [0,2].
    // The interval callback encloses every state between the endpoints.
    const auto enclosure = [](const Rational& lower, const Rational& upper) {
        const FloatDPBounds bounds(lower, upper, dp);
        return stl_compact_set(FloatDPExactBox{FloatDPExactInterval(bounds.lower_raw(), bounds.upper_raw())});
    };
    const FunctionalContinuousTimeSignal<ValidatedTag> continuous(
        RealSpace({x}), RationalInterval(Rational(0), Rational(2)),
        [enclosure](const Rational& t) { return enclosure(t, t); },
        [enclosure](const RationalInterval& t) { return enclosure(t.lower_bound(), t.upper_bound()); });
    const auto property = G(predicate(RealExpression(x) >= 0), {0, 2});
    const STLContinuousMonitorOptions options(Rational(1, 4));
    const auto verified = satisfies(property, continuous, Rational(0), options);
    std::cout << "Continuous satisfaction: " << verified << '\n';
    std::cout << "Continuous robustness: ";
    print_observation(standard_robustness(property, continuous, Rational(0), options));
    std::cout << "Smooth grid robustness: ";
    print_observation(smooth_robustness(property, continuous, Rational(0), smooth_semantics, options));
    std::cout << "Smoothing enclosure on grid: ";
    print_observation(smooth_robustness_bounds(property, continuous, Rational(0), smooth_semantics, options));
    print_gradient(smooth_robustness_gradient(property, continuous, Rational(0), smooth_semantics, options));

    // Independent producers enclose the same exact state in DP and MP.
    // The strictly positive margin 2^-80 cannot be resolved by a DP
    // enclosure of 1+2^-80; MP128 can certify it without promotion.
    const RealSpace space({x});
    const MultiplePrecision pr(128u);
    const Rational delta = pow(Rational(2), Int(-80));
    const Rational above = Rational(1) + delta;
    const Rational below = Rational(1) - delta;
    const auto near_boundary = predicate(RealExpression(x) > 1);
    ValidatedSTLSampledSignal dp_trace(space);
    dp_trace.append(0, {FloatDPBounds(above, above, dp)});
    auto mp_trace = std::make_shared<ValidatedSTLSampledSignal>(space, pr);
    mp_trace->append_native(0, STLMPState<ValidatedTag>{FloatMPBounds(above, above, pr)});
    auto negative_trace = std::make_shared<ValidatedSTLSampledSignal>(space, pr);
    negative_trace->append_native(0, STLMPState<ValidatedTag>{FloatMPBounds(below, below, pr)});
    // The same monitor calls work on the two different producers.
    for (const auto* trace: {&dp_trace, mp_trace.get()}) {
        const auto margin = standard_robustness(near_boundary, *trace, 0);
        std::visit([](const auto& precision) { std::cout << precision << ": "; }, stl_observation_precision(margin));
        print_observation(margin);
        std::cout << "Strict satisfaction: " << satisfies(near_boundary, *trace, 0) << '\n';
    }
    const auto margins = standard_robustness_trace(near_boundary, *mp_trace);
    std::visit([](const auto& precision) { std::cout << "Trace result precision: " << precision << '\n'; }, margins.precision());
    print_gradient(smooth_robustness_gradient(near_boundary, *mp_trace, 0, smooth_semantics));

    // Native MP continuous callbacks enclose every point in the queried
    // window. This constant trajectory has the same state throughout.
    using MPContinuous = FunctionalContinuousTimeSignal<ValidatedTag>;
    const auto mp_box = [above, pr](const auto&) -> MPContinuous::SampleValueType {
        return STLMPState<ValidatedTag>{FloatMPBounds(above, above, pr)};
    };
    const MPContinuous mp_continuous(space, RationalInterval(Rational(0), Rational(2)), pr, mp_box, mp_box);
    const auto always_above = G(near_boundary, {0, 2});
    std::cout << "MP continuous robustness: ";
    print_observation(standard_robustness(always_above, mp_continuous, Rational(0), options));

    // The family and its candidates inherit the precision of their traces.
    const TwoTraceFamily family(mp_trace, negative_trace);
    std::cout << "All traces satisfy: " << A(near_boundary, family, 0) << '\n';
    std::cout << "Some trace satisfies: " << E(near_boundary, family, 0) << '\n';
}
