/***************************************************************************
 *            tests/test_monitor.cpp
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

/** @file tests/test_monitor.cpp
 *  @brief Semantic and numerical tests of STL monitor.
 */

#include <limits>
#include <sstream>
#include <stdexcept>

#include "ariadne-stl.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

namespace {

template<class P>
class ObservationSignal final : public BasicSTLSampledSignal<P> {
    using ScalarType = typename BasicSTLSampledSignal<P>::ScalarType;
    using MPScalarType = typename STLNumericTraits<P, FloatMP>::ScalarType;
    STLObservation<P> _observation;

  protected:
    STLObservation<P> observe_impl(const EffectiveScalarMultivariateFunction&, SizeType) const override { return _observation; }

  public:
    ObservationSignal(const RealSpace& space, const ScalarType& observation)
        : BasicSTLSampledSignal<P>(space), _observation(observation) {
        this->append(0, {ScalarType(0, dp)});
    }

    ObservationSignal(const RealSpace& space, const MPScalarType& observation)
        : BasicSTLSampledSignal<P>(space, observation.precision()), _observation(observation) {
        this->append_native(0, STLMPState<P>{MPScalarType(0, observation.precision())});
    }
};

template<class Signal>
class TestSignalCandidate final : public SignalWitnessCandidateInterface<Signal> {
    using Base = SignalWitnessCandidateInterface<Signal>;

  public:
    explicit TestSignalCandidate(STLPrecision precision = dp) : Base(precision) {}
    typename Base::SignalHandle signal;
    std::vector<typename Base::Handle> children;
    typename Base::SignalHandle certify() const override { return signal; }
    std::vector<typename Base::Handle> refine() const override { return children; }
};

template<class Signal>
class TestSignalFamily final : public SignalFamilyInterface<Signal> {
    using Base = SignalFamilyInterface<Signal>;

  public:
    explicit TestSignalFamily(STLPrecision precision = dp) : Base(precision) {}
    bool complete = false;
    std::vector<std::shared_ptr<const Signal>> cover;
    std::vector<typename Base::WitnessHandle> candidates;
    bool visit_cover(const typename Base::CoverVisitor& visit) const override {
        for (const auto& signal: cover) {
            if (!visit(*signal)) {
                return false;
            }
        }
        return complete;
    }
    void visit_witness_candidates(const typename Base::WitnessVisitor& visit) const override {
        for (const auto& candidate: candidates) {
            if (!visit(candidate)) {
                return;
            }
        }
    }
};

class UnresolvedSampledCandidate final
    : public SignalWitnessCandidateInterface<SampledSignalInterface<ValidatedTag>> {
  public:
    SignalHandle certify() const override { return {}; }
};

class CompleteSampledCover final : public SampledSignalFamilyInterface {
    const SignalType& _piece;

  public:
    explicit CompleteSampledCover(const SignalType& piece)
        : SampledSignalFamilyInterface(piece.precision()), _piece(piece) {}
    bool visit_cover(const CoverVisitor& visit) const override {
        // Visiting the last piece completes the cover even if the visitor can stop.
        (void)visit(_piece);
        return true;
    }
};

} // namespace

class Fixture : public Ariadne::Testing::ContextFixture {
  public:
    explicit Fixture(Ariadne::Testing::Context& context) : ContextFixture(context) {}
    void test_quantified_signal_families() {
        using Signal = SampledSignalInterface<ValidatedTag>;
        using Candidate = TestSignalCandidate<Signal>;
        const RealVariable x("x");
        const RealSpace space({x});
        const auto atom = predicate(RealExpression(x) > 0);
        const auto eventual = F(atom, {0, 1});
        const auto always = G(atom, {0, 1});
        const auto unknown = [](const ValidatedKleenean& result) {
            return !definitely(result) && possibly(result);
        };
        auto left = std::make_shared<ValidatedSTLSampledSignal>(space);
        left->append(0, {FloatDPBounds(1, dp)});
        left->append(1, {FloatDPBounds(-1, dp)});
        auto right = std::make_shared<ValidatedSTLSampledSignal>(space);
        right->append(0, {FloatDPBounds(-1, dp)});
        right->append(1, {FloatDPBounds(1, dp)});
        auto hull = std::make_shared<ValidatedSTLSampledSignal>(space);
        hull->append(0, {FloatDPBounds(-1, 1, dp)});
        hull->append(1, {FloatDPBounds(-1, 1, dp)});
        TestSignalFamily<Signal> family;
        ARIADNE_TESTING_PROVE(unknown(exists(atom, family, 0)));
        ARIADNE_TESTING_PROVE(unknown(all(atom, family, 0)));
        ARIADNE_TESTING_PROVE(unknown(A(atom, family, 0)));
        ARIADNE_TESTING_PROVE(unknown(E(atom, family, 0)));
        family.complete = true;
        ARIADNE_TESTING_PROVE(definitely(A(atom, family, 0)));
        ARIADNE_TESTING_PROVE(!possibly(E(atom, family, 0)));
        ARIADNE_TESTING_PROVE(!possibly(exists(atom, family, 0)));
        ARIADNE_TESTING_PROVE(definitely(all(atom, family, 0)));
        family.cover = {left, right};
        ARIADNE_TESTING_PROVE(unknown(satisfies(eventual, *hull, 0)));
        ARIADNE_TESTING_PROVE(definitely(all(eventual, family, 0)));
        ARIADNE_TESTING_PROVE(!possibly(exists(always, family, 0)));
        ARIADNE_TESTING_PROVE(unknown(exists(eventual, family, 0)));
        ARIADNE_TESTING_PROVE(unknown(all(always, family, 0)));
        ARIADNE_TESTING_PROVE(unknown(all(atom, family, 0)));
        ARIADNE_TESTING_PROVE(unknown(all(eventual, family, 0, {1u, 0u, 0u})));

        auto witness_left = std::make_shared<Candidate>();
        witness_left->signal = left;
        auto witness_right = std::make_shared<Candidate>();
        witness_right->signal = right;
        auto unresolved = std::make_shared<Candidate>();
        unresolved->children = {witness_left, witness_right};
        family.candidates = {unresolved};
        ARIADNE_TESTING_PROVE(find_signal_witness(atom, family, 0) == witness_left);
        ARIADNE_TESTING_PROVE(find_signal_witness(!atom, family, 0) == witness_right);
        ARIADNE_TESTING_PROVE(!find_signal_witness(always, family, 0));
        ARIADNE_TESTING_PROVE(!find_signal_witness(atom, family, 0, {0u, 1u, 8u}));
        ARIADNE_TESTING_PROVE(unknown(exists(atom, family, 0, {0u, 1u, 8u})));
        ARIADNE_TESTING_PROVE(unknown(exists(atom, family, 0, {0u, 8u, 0u})));
        ARIADNE_TESTING_PROVE(definitely(exists(atom, family, 0)));
        ARIADNE_TESTING_PROVE(!possibly(all(atom, family, 0)));
        ARIADNE_TESTING_PROVE(definitely(exists(eventual, family, 0)));
        ARIADNE_TESTING_PROVE(definitely(E(atom, family, 0)));
        ARIADNE_TESTING_PROVE(!possibly(A(atom, family, 0)));
        ARIADNE_TESTING_PROVE(unknown(E(atom, family, 0, {0u, 1u, 8u})));
        ARIADNE_TESTING_PROVE(!possibly(all(always, family, 0)));

        // A cover that uses exactly the budget can still certify a result.
        ARIADNE_TESTING_PROVE(definitely(A(eventual, family, 0, {2u, 0u, 0u})));
        ARIADNE_TESTING_PROVE(unknown(A(eventual, family, 0, {1u, 0u, 0u})));

        // Initial alternatives precede refined children in the shared budget.
        // The second root must be inspected before the first root's child.
        family.candidates = {unresolved, witness_right};
        ARIADNE_TESTING_PROVE(find_signal_witness(!atom, family, 0, {0u, 2u, 8u}) == witness_right);
        ARIADNE_TESTING_PROVE(!find_signal_witness(atom, family, 0, {0u, 2u, 8u}));
        ARIADNE_TESTING_PROVE(find_signal_witness(atom, family, 0, {0u, 3u, 8u}) == witness_left);

        family.complete = false;
        family.cover = {right};
        family.candidates.clear();
        // An incomplete refuting cover is not a proof of absence.
        ARIADNE_TESTING_PROVE(unknown(exists(atom, family, 0)));
        family.cover.clear();
        ARIADNE_TESTING_PROVE(unknown(exists(atom, family, 0)));
        family.candidates = {witness_right};
        ARIADNE_TESTING_PROVE(unknown(exists(atom, family, 0)));
        ARIADNE_TESTING_PROVE(!possibly(all(atom, family, 0)));
    }

    void test_missing_family_evidence() {
        using Signal = SampledSignalInterface<ValidatedTag>;
        const RealVariable x("x");
        const auto atom = predicate(RealExpression(x) >= 0);
        const auto unknown = [](const ValidatedKleenean& result) {
            return !definitely(result) && possibly(result);
        };
        const SampledSignalFamilyInterface default_family;
        ARIADNE_TESTING_PROVE(unknown(exists(atom, default_family, 0)));
        ARIADNE_TESTING_PROVE(unknown(all(atom, default_family, 0)));
        ARIADNE_TESTING_PROVE(!find_signal_witness(atom, default_family, 0));

        TestSignalFamily<Signal> family;
        family.candidates = {std::make_shared<UnresolvedSampledCandidate>()};
        ARIADNE_TESTING_PROVE(unknown(exists(atom, family, 0)));
        ARIADNE_TESTING_PROVE(!find_signal_witness(atom, family, 0));
    }

    void test_complete_cover_without_witness() {
        const RealVariable x("x");
        ValidatedSTLSampledSignal signal(RealSpace({x}));
        signal.append(0, {FloatDPBounds(-1, 1, dp)});
        const CompleteSampledCover family(signal);
        const auto mixed = exists(predicate(RealExpression(x) >= 0), family, 0);
        ARIADNE_TESTING_PROVE(!definitely(mixed) && possibly(mixed));
        ARIADNE_TESTING_PROVE(!possibly(exists(predicate(RealExpression(x) > 1), family, 0)));
    }

    void test_invalid_family_evidence() {
        using Signal = SampledSignalInterface<ValidatedTag>;
        const RealVariable x("x");
        const auto atom = predicate(RealExpression(x) >= 0);
        const SampledSignalFamilyInterface family;
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)exists(atom, family, Rational::inf()),
                                              "family query requires a finite time");
        TestSignalFamily<Signal> malformed;
        malformed.candidates = {nullptr};
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)find_signal_witness(atom, malformed, 0),
                                              "Null STL witness candidate");
    }

    void test_unrestricted_monitor_defaults() {
        using Signal = SampledSignalInterface<ValidatedTag>;
        using Candidate = TestSignalCandidate<Signal>;
        const RealVariable x("x");
        const auto atom = predicate(RealExpression(x) > 0);
        const auto positive = std::make_shared<ValidatedSTLSampledSignal>(RealSpace({x}));
        positive->append(0, {FloatDPBounds(1, dp)});
        const auto limit = std::numeric_limits<SizeType>::max();
        const STLSignalFamilyMonitorOptions defaults;
        ARIADNE_TESTING_PROVE(defaults.maximum_cover_signals == limit);
        ARIADNE_TESTING_PROVE(defaults.maximum_witness_candidates == limit);
        ARIADNE_TESTING_PROVE(defaults.maximum_refinement_depth == limit);
        ARIADNE_TESTING_PROVE(STLContinuousMonitorOptions().maximum_evaluations() == limit);

        TestSignalFamily<Signal> family;
        family.complete = true;
        family.cover.assign(257u, positive);
        ARIADNE_TESTING_PROVE(definitely(A(atom, family, 0)));
        ARIADNE_TESTING_PROVE(!definitely(A(atom, family, 0, {256u, 0u, 0u})));

        family.complete = false;
        family.cover.clear();
        const auto witness = std::make_shared<Candidate>();
        witness->signal = positive;
        const auto unresolved = std::make_shared<Candidate>();
        family.candidates.assign(256u, unresolved);
        family.candidates.push_back(witness);
        ARIADNE_TESTING_PROVE(find_signal_witness(atom, family, 0) == witness);
        ARIADNE_TESTING_PROVE(!find_signal_witness(atom, family, 0, {0u, 256u, 8u}));

        auto root = witness;
        for (SizeType i = 0u; i != 9u; ++i) {
            auto parent = std::make_shared<Candidate>();
            parent->children = {root};
            root = std::move(parent);
        }
        family.candidates = {root};
        ARIADNE_TESTING_PROVE(find_signal_witness(atom, family, 0) == witness);
        ARIADNE_TESTING_PROVE(!find_signal_witness(atom, family, 0, {0u, 256u, 8u}));
    }

    void test_quantified_time_domains() {
        const RealVariable x("x");
        const RealSpace space({x});
        const auto atom = predicate(RealExpression(x) > 0);
        const auto positive = stl_compact_set(FloatDPExactBox{FloatDPExactInterval(1, 1)});
        using Discrete = DiscreteTimeSignalInterface<ValidatedTag>;
        auto discrete = std::make_shared<FunctionalDiscreteTimeSignal<ValidatedTag>>(
            space, Integer(3), 2u, [positive](const Integer&) { return positive; });
        TestSignalFamily<Discrete> discrete_family;
        discrete_family.complete = true;
        discrete_family.cover = {discrete};
        ARIADNE_TESTING_PROVE(definitely(all(G(atom, {0, 1}), discrete_family, 3)));
        ARIADNE_TESTING_PROVE(definitely(A(G(atom, {0, 1}), discrete_family, 3)));
        ARIADNE_TESTING_PROVE(!possibly(E(!atom, discrete_family, 3)));
        const auto evidence = exists(atom, discrete_family, 3);
        ARIADNE_TESTING_PROVE(!definitely(evidence) && possibly(evidence));
        using Continuous = ContinuousTimeSignalInterface<ValidatedTag>;
        // Explicit Rational endpoints select the interval constructor,
        // not the generic singleton value/precision constructor.
        const RationalInterval domain(Rational(0), Rational(1));
        auto continuous = std::make_shared<FunctionalContinuousTimeSignal<ValidatedTag>>(
            space, domain, [positive](const Rational&) { return positive; },
            [positive](const RationalInterval&) { return positive; });
        ARIADNE_TESTING_REQUIRE(continuous->domain().lower_bound() == Rational(0));
        ARIADNE_TESTING_REQUIRE(continuous->domain().upper_bound() == Rational(1));
        ARIADNE_TESTING_PROVE(definitely(satisfies(G(atom, {0, 1}), *continuous, Rational(0))));
        TestSignalFamily<Continuous> continuous_family;
        continuous_family.complete = true;
        continuous_family.cover = {continuous};
        ARIADNE_TESTING_PROVE(definitely(all(G(atom, {0, 1}), continuous_family, 0)));
        auto candidate = std::make_shared<TestSignalCandidate<Continuous>>();
        candidate->signal = continuous;
        continuous_family.candidates = {candidate};
        ARIADNE_TESTING_PROVE(definitely(exists(G(atom, {0, 1}), continuous_family, 0)));
        ARIADNE_TESTING_PROVE(find_signal_witness(atom, continuous_family, 0) == candidate);

        // A non-urgent alternative can violate the entire specification
        // while a different physical signal remains satisfying.
        const auto negative = stl_compact_set(FloatDPExactBox{FloatDPExactInterval(-1, -1)});
        auto violating = std::make_shared<FunctionalContinuousTimeSignal<ValidatedTag>>(
            space, domain, [negative](const Rational&) { return negative; },
            [negative](const RationalInterval&) { return negative; });
        ARIADNE_TESTING_REQUIRE(violating->domain().lower_bound() == Rational(0));
        ARIADNE_TESTING_REQUIRE(violating->domain().upper_bound() == Rational(1));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(G(atom, {0, 1}), *violating, Rational(0))));
        continuous_family.cover.push_back(violating);
        ARIADNE_TESTING_PROVE(!definitely(all(G(atom, {0, 1}), continuous_family, 0)));
        ARIADNE_TESTING_PROVE(possibly(all(G(atom, {0, 1}), continuous_family, 0)));
        auto counterexample = std::make_shared<TestSignalCandidate<Continuous>>();
        counterexample->signal = violating;
        continuous_family.candidates.push_back(counterexample);
        const STLSignalFamilyMonitorOptions family_options;
        const STLContinuousMonitorOptions continuous_options(Rational(1, 2));
        ARIADNE_TESTING_PROVE(!possibly(A(G(atom, {0, 1}), continuous_family, 0, family_options, continuous_options)));
        ARIADNE_TESTING_PROVE(definitely(E(G(atom, {0, 1}), continuous_family, 0, family_options, continuous_options)));
        ARIADNE_TESTING_PROVE(!possibly(all(G(atom, {0, 1}), continuous_family, 0)));
        ARIADNE_TESTING_PROVE(definitely(exists(G(atom, {0, 1}), continuous_family, 0)));
    }

    void test_mp_family_precision() {
        using Signal = SampledSignalInterface<ValidatedTag>;
        using Candidate = TestSignalCandidate<Signal>;
        const RealVariable x("x");
        const RealSpace space({x});
        const auto atom = predicate(RealExpression(x) > 1);
        const Rational delta = pow(Rational(2), Int(-80));
        const Rational above = Rational(1) + delta;
        const Rational below = Rational(1) - delta;
        auto dp_signal = std::make_shared<ValidatedSTLSampledSignal>(space);
        dp_signal->append(0, {FloatDPBounds(above, above, dp)});
        const auto unknown = [](const ValidatedKleenean& result) {
            return !definitely(result) && possibly(result);
        };
        for (const auto pr: {MultiplePrecision(128u), MultiplePrecision(256u)}) {
            TestSignalFamily<Signal> family(pr);
            ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(family.precision()) == pr);
            ARIADNE_TESTING_PROVE(unknown(E(atom, family, 0)));
            family.complete = true;
            ARIADNE_TESTING_PROVE(!possibly(E(atom, family, 0)));
            ARIADNE_TESTING_PROVE(definitely(A(atom, family, 0)));
            auto positive = std::make_shared<ValidatedSTLSampledSignal>(space, pr);
            auto negative = std::make_shared<ValidatedSTLSampledSignal>(space, pr);
            auto hull = std::make_shared<ValidatedSTLSampledSignal>(space, pr);
            positive->append_native(0, STLMPState<ValidatedTag>{FloatMPBounds(above, above, pr)});
            negative->append_native(0, STLMPState<ValidatedTag>{FloatMPBounds(below, below, pr)});
            hull->append_native(0, STLMPState<ValidatedTag>{FloatMPBounds(below, above, pr)});
            family.cover = {positive};
            ARIADNE_TESTING_PROVE(definitely(A(atom, family, 0)));
            ARIADNE_TESTING_PROVE(!possibly(E(!atom, family, 0)));
            family.cover = {negative};
            ARIADNE_TESTING_PROVE(!possibly(E(atom, family, 0)));
            family.cover = {positive, negative};
            ARIADNE_TESTING_PROVE(unknown(E(atom, family, 0)));
            ARIADNE_TESTING_PROVE(unknown(A(atom, family, 0)));
            auto witness = std::make_shared<Candidate>(family.precision());
            witness->signal = positive;
            auto counterexample = std::make_shared<Candidate>(family.precision());
            counterexample->signal = negative;
            auto unresolved = std::make_shared<Candidate>(family.precision());
            auto uncertain = std::make_shared<Candidate>(family.precision());
            uncertain->signal = hull;
            uncertain->children = {witness, counterexample};
            unresolved->children = {uncertain};
            family.candidates = {unresolved};
            ARIADNE_TESTING_PROVE(find_signal_witness(atom, family, 0) == witness);
            ARIADNE_TESTING_PROVE(find_signal_witness(!atom, family, 0) == counterexample);
            ARIADNE_TESTING_PROVE(definitely(E(atom, family, 0)));
            ARIADNE_TESTING_PROVE(!possibly(A(atom, family, 0)));
            ARIADNE_TESTING_PROVE(!find_signal_witness(atom, family, 0, {0u, 4u, 1u}));
            ARIADNE_TESTING_PROVE(unknown(E(atom, family, 0, {0u, 1u, 8u})));

            // Every consumed edge of the evidence graph must agree with
            // the family, even when a mismatching oracle could decide it.
            auto wrong_bits = std::make_shared<ValidatedSTLSampledSignal>(space, MultiplePrecision(64u));
            wrong_bits->append_native(0, STLMPState<ValidatedTag>{FloatMPBounds(2, MultiplePrecision(64u))});
            family.candidates.clear();
            family.cover = {dp_signal};
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)E(atom, family, 0));
            family.cover = {wrong_bits};
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)A(atom, family, 0));
            family.cover.clear();
            family.complete = false;
            auto wrong_candidate = std::make_shared<Candidate>(MultiplePrecision(64u));
            wrong_candidate->signal = wrong_bits;
            family.candidates = {wrong_candidate};
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)find_signal_witness(atom, family, 0));
            family.candidates = {unresolved};
            unresolved->children = {wrong_candidate};
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)find_signal_witness(atom, family, 0));
            unresolved->children = {witness};
            witness->signal = wrong_bits;
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)E(atom, family, 0));
            witness->signal = dp_signal;
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)A(atom, family, 0));
            // An unvisited child must not be forced past the depth budget.
            ARIADNE_TESTING_PROVE(!find_signal_witness(atom, family, 0, {0u, 8u, 0u}));
        }
        const MultiplePrecision p53(53u);
        TestSignalFamily<Signal> mp53(p53);
        mp53.cover = {dp_signal};
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)E(atom, mp53, 0));
    }

    void test_mp_family_time_domains() {
        const RealVariable x("x");
        const RealSpace space({x});
        const auto atom = predicate(RealExpression(x) > 1);
        const auto formula = G(atom, {0, 1});
        const MultiplePrecision pr(128u);
        const Rational above = Rational(1) + pow(Rational(2), Int(-80));
        using D = FunctionalDiscreteTimeSignal<ValidatedTag>;
        using DS = DiscreteTimeSignalInterface<ValidatedTag>;
        using C = FunctionalContinuousTimeSignal<ValidatedTag>;
        using CS = ContinuousTimeSignalInterface<ValidatedTag>;
        const auto discrete = std::make_shared<D>(space, Integer(3), 2u, pr, [pr, above](const Integer&) {
            return D::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>,
                                      STLMPState<ValidatedTag>{FloatMPBounds(above, above, pr)});
        });
        TestSignalFamily<DS> df(pr);
        df.cover = {discrete};
        df.complete = true;
        auto dc = std::make_shared<TestSignalCandidate<DS>>(df.precision());
        dc->signal = discrete;
        df.candidates = {dc};
        ARIADNE_TESTING_PROVE(definitely(A(formula, df, 3)));
        ARIADNE_TESTING_PROVE(definitely(E(formula, df, 3)));
        ARIADNE_TESTING_PROVE(find_signal_witness(formula, df, 3) == dc);
        const RationalInterval domain(Rational(0), Rational(1));
        const auto box = [pr, above](const auto&) {
            return C::SampleValueType(std::in_place_type<STLMPState<ValidatedTag>>,
                                      STLMPState<ValidatedTag>{FloatMPBounds(above, above, pr)});
        };
        const auto continuous = std::make_shared<C>(space, domain, pr, box, box);
        TestSignalFamily<CS> cf(pr);
        cf.cover = {continuous};
        cf.complete = true;
        auto cc = std::make_shared<TestSignalCandidate<CS>>(cf.precision());
        cc->signal = continuous;
        cf.candidates = {cc};
        const STLContinuousMonitorOptions grid(Rational(1, 2));
        ARIADNE_TESTING_PROVE(definitely(A(formula, cf, 0, {}, grid)));
        ARIADNE_TESTING_PROVE(definitely(E(formula, cf, 0, {}, grid)));
        ARIADNE_TESTING_PROVE(find_signal_witness(formula, cf, 0, {}, grid) == cc);
        auto mismatch = std::make_shared<TestSignalCandidate<CS>>(MultiplePrecision(256u));
        cf.candidates = {mismatch};
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)find_signal_witness(formula, cf, 0, {}, grid));
    }

    void test_empty_and_singleton() {
        RealVariable x("x");
        RealSpace sp({x});
        STLSampledSignal s(sp);
        ValidatedSTLSampledSignal v(sp);
        auto p = predicate(RealExpression(x) >= 0);
        auto f = G(p, {0, 0});
        ARIADNE_TESTING_PROVE(satisfaction_trace(f, s).empty());
        ARIADNE_TESTING_PROVE(robustness_trace(f, s).empty());
        ARIADNE_TESTING_PROVE(satisfaction_trace(f, v).empty());
        ARIADNE_TESTING_PROVE(robustness_trace(f, v).empty());
        Bool rejected = false;
        try {
            (void)satisfies(f, s, 0);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        s.append(0, {FloatDPApproximation(1, dp)});
        v.append(0, {FloatDPBounds(1, dp)});
        ARIADNE_TESTING_PROVE(satisfies(f, s, 0));
        ARIADNE_TESTING_PROVE(definitely(satisfies(f, v, 0)));
        ARIADNE_TESTING_PROVE(satisfies(U(p, p, {0, 0}), s, 0));
        ARIADNE_TESTING_PROVE(satisfaction_trace(f, s).size() == 1);
        ARIADNE_TESTING_PROVE(robustness_trace(f, v).size() == 1);
    }
    void test_classical() {
        RealVariable x("x");
        STLSampledSignal s(RealSpace({x}));
        for (int i = 0; i < 4; ++i) {
            s.append(i, {FloatDPApproximation(i - 1, dp)});
        }
        auto p = predicate(RealExpression(x) >= 0);
        auto strict = predicate(RealExpression(x) > 0);
        ARIADNE_TESTING_PROVE(!satisfies(G(p, {0, 3}), s, 0));
        ARIADNE_TESTING_PROVE(satisfies(F(strict, {0, 3}), s, 0));
        ARIADNE_TESTING_PROVE(robustness(G(p, {0, 3}), s, 0).raw() == -1);
        ARIADNE_TESTING_PROVE(robustness(F(p, {0, 3}), s, 0).raw() == 2);
        ARIADNE_TESTING_PROVE(satisfies(p, s, 1));
        ARIADNE_TESTING_PROVE(!satisfies(strict, s, 1));
        ARIADNE_TESTING_PROVE(satisfies(truth(), s, 0));
        ARIADNE_TESTING_PROVE(!satisfies(falsity(), s, 0));
        ARIADNE_TESTING_PROVE(is_inf(robustness(truth(), s, 0).raw()));
        ARIADNE_TESTING_PROVE(is_inf(robustness(falsity(), s, 0).raw()));
        ARIADNE_TESTING_PROVE(!satisfies(!p, s, 1));
        ARIADNE_TESTING_PROVE(satisfies(p || !p, s, 1));
        ARIADNE_TESTING_PROVE(!satisfies(p && !p, s, 1));
        ARIADNE_TESTING_PROVE(satisfies(G(F(p, {0, 1}), {0, 2}), s, 0));
        ARIADNE_TESTING_PROVE(robustness(G(F(p, {0, 1}), {0, 2}), s, 0).raw() == 0);
        ARIADNE_TESTING_PROVE(robustness_trace(F(p, {0, 2}), s).size() == 2);
    }
    void test_until() {
        RealVariable x("x"), y("y");
        STLSampledSignal s(RealSpace({x, y}));
        s.append(0, {FloatDPApproximation(2, dp), FloatDPApproximation(-2, dp)});
        s.append(1, {FloatDPApproximation(1, dp), FloatDPApproximation(3, dp)});
        s.append(2, {FloatDPApproximation(-1, dp), FloatDPApproximation(4, dp)});
        auto safe = predicate(RealExpression(x) > 0);
        auto goal = predicate(RealExpression(y) >= 0);
        auto f = U(safe, goal, {0, 2});
        ARIADNE_TESTING_PROVE(satisfies(f, s, 0));
        ARIADNE_TESTING_PROVE(robustness(f, s, 0).raw() == 1);
        ARIADNE_TESTING_PROVE(!satisfies(U(safe, goal, {2, 2}), s, 0));
        ARIADNE_TESTING_PROVE(robustness(U(safe, goal, {2, 2}), s, 0).raw() == -1);
        ARIADNE_TESTING_PROVE(!satisfies(U(safe, falsity(), {0, 2}), s, 0));
        ARIADNE_TESTING_PROVE(satisfies(R(!safe, !goal, {0, 2}), s, 0) == !satisfies(f, s, 0));
        ARIADNE_TESTING_PROVE(robustness(R(!safe, !goal, {0, 2}), s, 0).raw() == -1);
        ARIADNE_TESTING_PROVE(robustness(negation_normal_form(!f), s, 0).raw() == -1);
    }
    void test_irregular_and_incomplete() {
        RealVariable x("x");
        STLSampledSignal s(RealSpace({x}));
        s.append(0, {FloatDPApproximation(-1, dp)});
        s.append(Rational(1, 3), {FloatDPApproximation(2, dp)});
        s.append(2, {FloatDPApproximation(-1, dp)});
        auto p = predicate(RealExpression(x) > 0);
        ARIADNE_TESTING_PROVE(satisfies(F(p, {Rational(1, 3), Rational(1, 3)}), s, 0));
        ARIADNE_TESTING_PROVE(!satisfies(F(p, {1, 1}), s, 0));
        ARIADNE_TESTING_PROVE(satisfies(G(p, {1, 1}), s, 0));
        Bool rejected = false;
        try {
            (void)robustness(F(p, {0, 3}), s, 0);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
        rejected = false;
        try {
            (void)satisfies(p, s, 1);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);
    }
    void test_validated() {
        RealVariable x("x");
        ValidatedSTLSampledSignal s(RealSpace({x}));
        s.append(0, {FloatDPBounds(-1, 2, dp)});
        s.append(1, {FloatDPBounds(2, 3, dp)});
        s.append(2, {FloatDPBounds(0, dp)});
        auto strict = predicate(RealExpression(x) > 0);
        auto nonstrict = predicate(RealExpression(x) >= 0);
        const auto r = robustness(G(strict, {0, 2}), s, 0);
        ARIADNE_TESTING_EXPECT_SAME(r, FloatDPBounds(-1, 0, dp));
        ARIADNE_TESTING_EXPECT_SAME(robustness(G(strict, {0, 2}), s, 0, STLStandardSemantics()), r);
        ARIADNE_TESTING_PROVE(robustness_trace(nonstrict, s, STLStandardSemantics()).size() == 3);
        ARIADNE_TESTING_PROVE(!possibly(satisfies(G(strict, {0, 2}), s, 0)));
        ARIADNE_TESTING_PROVE(definitely(satisfies(F(strict, {0, 2}), s, 0)));
        ARIADNE_TESTING_PROVE(!definitely(satisfies(strict, s, 0)) && possibly(satisfies(strict, s, 0)));
        ARIADNE_TESTING_PROVE(definitely(satisfies(nonstrict, s, 2)));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(strict, s, 2)));
        ARIADNE_TESTING_EXPECT_SAME(robustness(F(strict, {0, 2}), s, 0), FloatDPBounds(2, 3, dp));
        ARIADNE_TESTING_PROVE(satisfaction_trace(nonstrict, s).size() == 3);
    }
    void test_partial_validated_horizon() {
        RealVariable x("x");
        RealSpace sp({x});
        FunctionalDiscreteTimeSignal<ValidatedTag> steps(sp, Integer(0), 2u,
                                                         [](const Integer& k) {
                                                             const FloatDP v(k == 0 ? 1 : -2, dp);
                                                             return stl_compact_set(FloatDPExactBox{FloatDPExactInterval(v, v)});
                                                         });
        ValidatedSTLSampledSignal sampled(sp);
        sampled.append(0, {FloatDPBounds(1, dp)});
        sampled.append(1, {FloatDPBounds(-2, dp)});
        const auto p = predicate(RealExpression(x) > 0);
        const auto unknown = [](const ValidatedKleenean& v) { return !definitely(v) && possibly(v); };
        for (const SampledSignalInterface<ValidatedTag>* signal: {static_cast<const SampledSignalInterface<ValidatedTag>*>(&steps),
                                                                  static_cast<const SampledSignalInterface<ValidatedTag>*>(&sampled)}) {
            ARIADNE_TESTING_PROVE(!possibly(satisfies(G(p, {0, 3}), *signal, 0)));
            ARIADNE_TESTING_PROVE(definitely(satisfies(F(p, {0, 3}), *signal, 0)));
            ARIADNE_TESTING_PROVE(unknown(satisfies(G(p, {2, 3}), *signal, 0)));
            ARIADNE_TESTING_PROVE(unknown(satisfies(F(p, {2, 3}), *signal, 0)));
            ARIADNE_TESTING_PROVE(!possibly(satisfies(U(p, truth(), {2, 3}), *signal, 0)));
            ARIADNE_TESTING_PROVE(definitely(satisfies(U(p, p, {0, 3}), *signal, 0)));
            ARIADNE_TESTING_PROVE(definitely(satisfies(R(!p, falsity(), {2, 3}), *signal, 0)));
            const auto g = robustness(G(p, {0, 3}), *signal, 0);
            const auto e = robustness(F(p, {0, 3}), *signal, 0);
            ARIADNE_TESTING_PROVE(g.lower_raw() == -FloatDP::inf(dp) && g.upper_raw() == -2);
            ARIADNE_TESTING_PROVE(e.lower_raw() == 1 && e.upper_raw() == FloatDP::inf(dp));
            const auto smooth = robustness(G(p, {0, 3}), *signal, 0, STLSmoothSemantics(2));
            ARIADNE_TESTING_PROVE(smooth.lower_raw() == -FloatDP::inf(dp) && smooth.upper_raw() == FloatDP::inf(dp));
        }
        ARIADNE_TESTING_PROVE(unknown(satisfies(p, steps, 3)));
        ARIADNE_TESTING_PROVE(definitely(satisfies(G(p, {Rational(5, 2), Rational(5, 2)}), steps, 0)));
        ARIADNE_TESTING_PROVE(!possibly(satisfies(F(p, {Rational(5, 2), Rational(5, 2)}), steps, 0)));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)satisfies(p, steps, Rational(3, 2)));
        ARIADNE_TESTING_PROVE(unknown(satisfies(p, ValidatedSTLSampledSignal(sp), 0)));
        for (const Rational& outside: {Rational(-1), Rational(2)}) {
            ARIADNE_TESTING_PROVE(unknown(satisfies(p, sampled, outside)));
            const auto margin = robustness(p, sampled, outside);
            ARIADNE_TESTING_PROVE(margin.lower_raw() == -FloatDP::inf(dp));
            ARIADNE_TESTING_PROVE(margin.upper_raw() == FloatDP::inf(dp));
        }
    }

    void test_until_missing_irregular_samples() {
        const RealVariable x("x");
        ValidatedSTLSampledSignal signal(RealSpace({x}));
        signal.append(0, {FloatDPBounds(2, dp)});
        const auto safe = predicate(RealExpression(x) > 0);
        const auto goal = predicate(RealExpression(x) > 3);

        // The observed prefix caps future witnesses at 2; the observed
        // witness at zero contributes a margin of -1.
        const auto including_start = U(safe, goal, {0, 2});
        const auto including_margin = robustness(including_start, signal, 0);
        ARIADNE_TESTING_EXPECT_SAME(including_margin, FloatDPBounds(-1, 2, dp));
        const auto satisfied = satisfies(including_start, signal, 0);
        ARIADNE_TESTING_PROVE(!definitely(satisfied) && possibly(satisfied));

        // Delaying the first witness beyond the trace also leaves part of
        // the inclusive prefix unobserved, with no finite lower bound.
        const auto after_trace = U(safe, goal, {1, 2});
        const auto after_margin = robustness(after_trace, signal, 0);
        ARIADNE_TESTING_PROVE(after_margin.lower_raw() == -FloatDP::inf(dp));
        ARIADNE_TESTING_PROVE(after_margin.upper_raw() == 2);
        const auto released = robustness(R(!safe, !goal, {1, 2}), signal, 0);
        ARIADNE_TESTING_PROVE(released.lower_raw() == -2);
        ARIADNE_TESTING_PROVE(released.upper_raw() == FloatDP::inf(dp));
    }

    void test_mp_qualitative() {
        const RealVariable x("x");
        const RealSpace space({x});
        Rational delta(1);
        for (SizeType i = 0; i < 80u; ++i) {
            delta = delta / Rational(2);
        }
        const Rational above = Rational(1) + delta;
        const Rational below = Rational(1) - delta;
        const auto strict = predicate(RealExpression(x) > 1);
        const auto nonstrict = predicate(RealExpression(x) >= 1);
        const auto goal = predicate(RealExpression(x) <= 1);
        for (const auto pr: {MultiplePrecision(128u), MultiplePrecision(256u)}) {
            ApproximateSTLSampledSignal a(space, pr);
            ValidatedSTLSampledSignal v(space, pr);
            a.append_native(Rational(0), STLMPState<ApproximateTag>{FloatMPApproximation(above, pr)});
            a.append_native(Rational(1), STLMPState<ApproximateTag>{FloatMPApproximation(Rational(1), pr)});
            a.append_native(Rational(2), STLMPState<ApproximateTag>{FloatMPApproximation(below, pr)});
            v.append_native(Rational(0), STLMPState<ValidatedTag>{FloatMPBounds(above, above, pr)});
            v.append_native(Rational(1), STLMPState<ValidatedTag>{FloatMPBounds(1, pr)});
            v.append_native(Rational(2), STLMPState<ValidatedTag>{FloatMPBounds(below, below, pr)});
            ARIADNE_TESTING_PROVE(satisfies(strict, a, 0));
            ARIADNE_TESTING_PROVE(!satisfies(strict, a, 1));
            ARIADNE_TESTING_PROVE(satisfies(nonstrict, a, 1));
            ARIADNE_TESTING_PROVE(definitely(satisfies(strict, v, 0)));
            ARIADNE_TESTING_PROVE(!possibly(satisfies(strict, v, 1)));
            ARIADNE_TESTING_PROVE(definitely(satisfies(nonstrict, v, 1)));
            ARIADNE_TESTING_PROVE(!possibly(satisfies(nonstrict, v, 2)));
            ARIADNE_TESTING_PROVE(satisfies(F(strict, {0, 2}), a, 0));
            ARIADNE_TESTING_PROVE(!satisfies(G(strict, {0, 2}), a, 0));
            const auto until = U(nonstrict, goal, {1, 2});
            ARIADNE_TESTING_PROVE(satisfies(until, a, 0));
            ARIADNE_TESTING_PROVE(definitely(satisfies(until, v, 0)));
            ARIADNE_TESTING_PROVE(!possibly(satisfies(R(!nonstrict, !goal, {1, 2}), v, 0)));
            ARIADNE_TESTING_PROVE(definitely(satisfies(F(strict, {0, 3}), v, 0)));
            ARIADNE_TESTING_PROVE(!possibly(satisfies(G(nonstrict, {0, 3}), v, 0)));
            const auto future_evidence = satisfies(F(strict, {3, 4}), v, 0);
            ARIADNE_TESTING_PROVE(!definitely(future_evidence) && possibly(future_evidence));
            const auto at = satisfaction_trace(strict, a);
            const auto vt = satisfaction_trace(strict, v);
            ARIADNE_TESTING_PROVE(at.size() == 3u);
            ARIADNE_TESTING_PROVE(vt.size() == 3u);
            ARIADNE_TESTING_PROVE(at[0] && !at[1] && !at[2]);
            ARIADNE_TESTING_PROVE(definitely(vt[0]) && !possibly(vt[1]) && !possibly(vt[2]));
        }
        // The same exact rational state cannot certify a strict positive
        // margin in DP, whereas MP128/256 above do certify it.
        ValidatedSTLSampledSignal d(space);
        d.append(Rational(0), {FloatDPBounds(above, above, dp)});
        const auto dp_evidence = satisfies(strict, d, 0);
        ARIADNE_TESTING_PROVE(!definitely(dp_evidence) && possibly(dp_evidence));
        const MultiplePrecision p53(53u);
        ValidatedSTLSampledSignal m(space, p53);
        m.append_native(Rational(0), STLMPState<ValidatedTag>{FloatMPBounds(2, p53)});
        ARIADNE_TESTING_PROVE(definitely(satisfies(strict, m, 0)));
    }

    void test_mp_standard_robustness() {
        const RealVariable x("x");
        const RealSpace space({x});
        Rational delta(1);
        for (SizeType i = 0; i < 80u; ++i) {
            delta = delta / Rational(2);
        }
        const Rational above = Rational(1) + delta;
        const Rational below = Rational(1) - delta;
        const auto positive = predicate(RealExpression(x) > 1);
        for (const auto pr: {MultiplePrecision(128u), MultiplePrecision(256u)}) {
            const FloatMP eps(delta, pr);
            ApproximateSTLSampledSignal a(space, pr);
            ValidatedSTLSampledSignal v(space, pr);
            a.append_native(Rational(0), STLMPState<ApproximateTag>{FloatMPApproximation(above, pr)});
            a.append_native(Rational(1), STLMPState<ApproximateTag>{FloatMPApproximation(below, pr)});
            v.append_native(Rational(0), STLMPState<ValidatedTag>{FloatMPBounds(above, above, pr)});
            v.append_native(Rational(1), STLMPState<ValidatedTag>{FloatMPBounds(below, below, pr)});
            const auto approximate = [&](const STLFormula& formula) {
                const auto margin = std::get<FloatMPApproximation>(standard_robustness(formula, a, 0));
                ARIADNE_TESTING_PROVE(margin.precision() == pr);
                return margin;
            };
            const auto validated = [&](const STLFormula& formula) {
                const auto margin = std::get<FloatMPBounds>(standard_robustness(formula, v, 0));
                ARIADNE_TESTING_PROVE(margin.precision() == pr);
                return margin;
            };
            const auto check = [&](const STLFormula& formula, const FloatMP& expected) {
                const auto am = approximate(formula);
                const auto vm = validated(formula);
                ARIADNE_TESTING_PROVE(am.raw() == expected);
                ARIADNE_TESTING_PROVE(vm.lower_raw() == expected && vm.upper_raw() == expected);
            };
            check(positive, eps);
            check(!positive, -eps);
            check(F(positive, {0, 1}), eps);
            check(G(positive, {0, 1}), -eps);
            check(U(positive, positive, {0, 1}), eps);
            check(R(!positive, !positive, {0, 1}), -eps);
            check(positive && !positive, -eps);
            check(positive || !positive, eps);
            check(truth(), FloatMP::inf(pr));
            check(falsity(), -FloatMP::inf(pr));
            const auto partial = validated(G(positive, {0, 2}));
            ARIADNE_TESTING_PROVE(partial.lower_raw() == -FloatMP::inf(pr) && partial.upper_raw() == -eps);
            const auto eventual = validated(F(positive, {0, 2}));
            ARIADNE_TESTING_PROVE(eventual.lower_raw() == eps && eventual.upper_raw() == FloatMP::inf(pr));
            const auto unknown = validated(F(positive, {2, 3}));
            ARIADNE_TESTING_PROVE(unknown.lower_raw() == -FloatMP::inf(pr) && unknown.upper_raw() == FloatMP::inf(pr));
            const auto at = standard_robustness_trace(positive, a);
            const auto vt = standard_robustness_trace(positive, v);
            const auto& av = std::get<std::vector<FloatMPApproximation>>(at.values());
            const auto& vv = std::get<std::vector<FloatMPBounds>>(vt.values());
            ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(at.precision()) == pr);
            ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(vt.precision()) == pr);
            ARIADNE_TESTING_PROVE(av.size() == 2u && vv.size() == 2u);
            ARIADNE_TESTING_PROVE(av.at(0).raw() == eps && av.at(1).raw() == -eps);
            ARIADNE_TESTING_PROVE(vv.at(0).lower_raw() == eps && vv.at(1).upper_raw() == -eps);
            const ValidatedSTLSampledSignal empty(space, pr);
            const auto empty_trace = standard_robustness_trace(positive, empty);
            ARIADNE_TESTING_PROVE(std::get<MultiplePrecision>(empty_trace.precision()) == pr);
            ARIADNE_TESTING_PROVE(std::get<std::vector<FloatMPBounds>>(empty_trace.values()).empty());
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)robustness(positive, v, 0));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, (void)robustness_trace(positive, v));
        }
        const MultiplePrecision p53(53u);
        ValidatedSTLSampledSignal m(space, p53);
        m.append_native(Rational(0), STLMPState<ValidatedTag>{FloatMPBounds(2, 3, p53)});
        const auto mp_margin = std::get<FloatMPBounds>(standard_robustness(positive, m, 0));
        ARIADNE_TESTING_PROVE(mp_margin.precision() == p53);
        ARIADNE_TESTING_PROVE(mp_margin.lower_raw() == FloatMP(1, p53) && mp_margin.upper_raw() == FloatMP(2, p53));
        ValidatedSTLSampledSignal d(space);
        d.append(Rational(0), {FloatDPBounds(above, above, dp)});
        const auto dp_margin = std::get<FloatDPBounds>(standard_robustness(positive, d, 0));
        ARIADNE_TESTING_PROVE(dp_margin.lower_raw() <= 0 && dp_margin.upper_raw() > 0);
        ARIADNE_TESTING_EXPECT_SAME(dp_margin, robustness(positive, d, 0));
    }

    void test_robustness_trace_precision_contract() {
        using Trace = STLRobustnessTrace<ValidatedTag>;
        const MultiplePrecision precision(128u), other_precision(256u);
        const std::vector<FloatMPBounds> values{FloatMPBounds(1, precision)};
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)Trace(dp, values), "robustness trace precision mismatch");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, (void)Trace(other_precision, values), "numerical precision mismatch");
    }

    void test_observation_errors() {
        const RealVariable x("x");
        const RealSpace space({x});
        const auto atom = predicate(RealExpression(x) >= 0);
        const auto nan = FloatDP::nan(dp);
        const FloatDP zero(0, dp), one(1, dp);
        const STLSmoothSemantics smooth(1);
        const ObservationSignal<ApproximateTag> approximate(space, FloatDPApproximation(nan));
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)satisfies(atom, approximate, 0), "Undefined STL predicate value");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)robustness(atom, approximate, 0, smooth), "Undefined STL smooth robustness");
        for (const auto& invalid: {FloatDPBounds(nan, zero), FloatDPBounds(zero, nan), FloatDPBounds(one, zero)}) {
            const ObservationSignal<ValidatedTag> validated(space, invalid);
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)satisfies(atom, validated, 0), "Undefined STL predicate enclosure");
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)robustness(atom, validated, 0, smooth), "Undefined STL smooth robustness enclosure");
        }
    }

    void test_mp_observation_errors() {
        const RealVariable x("x");
        const RealSpace space({x});
        const auto atom = predicate(RealExpression(x) >= 0);
        const MultiplePrecision precision(128u);
        const auto nan = FloatMP::nan(precision);
        const FloatMP zero(0, precision), one(1, precision);
        const STLSmoothSemantics smooth(1);
        const ObservationSignal<ApproximateTag> approximate(space, FloatMPApproximation(nan));
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)satisfies(atom, approximate, 0), "Undefined STL predicate value");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)smooth_robustness(atom, approximate, 0, smooth), "Undefined STL smooth robustness");
        for (const auto& invalid: {FloatMPBounds(nan, zero), FloatMPBounds(zero, nan), FloatMPBounds(one, zero)}) {
            const ObservationSignal<ValidatedTag> validated(space, invalid);
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)satisfies(atom, validated, 0), "Undefined STL predicate enclosure");
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)smooth_robustness(atom, validated, 0, smooth), "Undefined STL smooth robustness enclosure");
        }
    }

    void test_nonfinite_gradients() {
        const RealVariable x("x");
        const RealSpace space({x});
        const auto atom = predicate(RealExpression(x) >= 0);
        const auto positive_inf = FloatDP::inf(dp);
        const FloatDP zero(0, dp);
        const STLSmoothSemantics smooth(1);
        const ObservationSignal<ApproximateTag> approximate(space, FloatDPApproximation(positive_inf));
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)robustness_gradient(atom, approximate, 0, smooth), "finite atomic margins");
        for (const auto& bounds: {FloatDPBounds(-positive_inf, zero), FloatDPBounds(zero, positive_inf)}) {
            const ObservationSignal<ValidatedTag> validated(space, bounds);
            ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::domain_error, (void)robustness_gradient(atom, validated, 0, smooth), "finite atomic margins");
        }
    }
};
int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_monitor");
    ARIADNE_TESTING_ADD_TEST(Fixture, test_classical);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_quantified_signal_families);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_missing_family_evidence);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_complete_cover_without_witness);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_invalid_family_evidence);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_unrestricted_monitor_defaults);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_quantified_time_domains);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_mp_family_precision);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_mp_family_time_domains);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_empty_and_singleton);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_until);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_irregular_and_incomplete);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_validated);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_partial_validated_horizon);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_until_missing_irregular_samples);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_mp_qualitative);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_mp_standard_robustness);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_observation_errors);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_mp_observation_errors);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_robustness_trace_precision_contract);
    ARIADNE_TESTING_ADD_TEST(Fixture, test_nonfinite_gradients);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
