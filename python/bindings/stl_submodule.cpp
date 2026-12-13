/***************************************************************************
 *            python/bindings/stl_submodule.cpp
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

/** @file python/bindings/stl_submodule.cpp
 *  @brief Expose STL formula construction and sampled monitors to Python.
 */

#include "pybind11.hpp"
#include "ariadne-stl.hpp"

#include <sstream>

using namespace Ariadne;
namespace py = pybind11;
namespace {
template<class X> std::string printed(const X& x) {
    std::ostringstream stream;
    stream << x;
    return stream.str();
}
Rational exact_time(const py::handle& obj) {
    if (py::isinstance<py::int_>(obj)) { return Rational(py::cast<std::int64_t>(obj)); }
    return py::cast<Rational>(obj);
}
STLTimeInterval interval_from_python(const py::object& obj) {
    if (py::isinstance<STLTimeInterval>(obj)) { return obj.cast<STLTimeInterval>(); }
    if (py::isinstance<py::tuple>(obj) || py::isinstance<py::list>(obj)) {
        auto seq = obj.cast<py::sequence>();
        if (seq.size() != 2) { throw py::value_error("STL time interval requires two endpoints"); }
        return STLTimeInterval(exact_time(seq[0]), exact_time(seq[1]));
    }
    throw py::type_error("Expected STLTimeInterval or an endpoint pair");
}
std::vector<std::string> names_of(const Set<Identifier>& vars) {
    std::vector<std::string> names;
    for (const auto& v : vars) { names.push_back(printed(v)); }
    return names;
}
template<class X>
void export_signal(py::module& m, const char* name) {
    using Signal = BasicSTLSampledSignal<X>;
    py::class_<Signal>(m, name)
        .def(py::init<const RealSpace&>())
        .def("append", [](Signal& s, const py::object& t, const Vector<X>& values) { s.append(exact_time(t), values); })
        .def("space", &Signal::space, py::return_value_policy::copy)
        .def("dimension", &Signal::dimension)
        .def("size", &Signal::size)
        .def("__len__", &Signal::size)
        .def("empty", &Signal::empty)
        .def("time", &Signal::time, py::return_value_policy::copy)
        .def("values", &Signal::values, py::return_value_policy::copy)
        .def("index", [](const Signal& s, const py::object& t) { return s.index(exact_time(t)); });
    m.def("satisfies", [](const STLFormula& f, const Signal& s, const py::object& t) { return satisfies(f, s, exact_time(t)); });
    m.def("robustness", [](const STLFormula& f, const Signal& s, const py::object& t) { return robustness(f, s, exact_time(t)); });
    m.def("satisfaction_trace", [](const STLFormula& f, const Signal& s) { return satisfaction_trace(f, s); });
    m.def("robustness_trace", [](const STLFormula& f, const Signal& s) { return robustness_trace(f, s); });
}
} // namespace
void stl_submodule(py::module& m) {
    py::class_<STLTimeInterval>(m, "STLTimeInterval")
        .def(py::init([](const py::object& a, const py::object& b) { return STLTimeInterval(exact_time(a), exact_time(b)); }))
        .def("lower", &STLTimeInterval::lower, py::return_value_policy::copy)
        .def("upper", &STLTimeInterval::upper, py::return_value_policy::copy)
        .def("width", &STLTimeInterval::width)
        .def("contains", [](const STLTimeInterval& i, const py::object& t) { return i.contains(exact_time(t)); })
        .def("__eq__", [](const STLTimeInterval& a, const STLTimeInterval& b) { return a == b; })
        .def("__str__", &printed<STLTimeInterval>);
    py::enum_<STLComparison>(m, "STLComparison")
        .value("Less", STLComparison::Less).value("LessEqual", STLComparison::LessEqual)
        .value("Greater", STLComparison::Greater).value("GreaterEqual", STLComparison::GreaterEqual);
    py::enum_<STLFormulaKind>(m, "STLFormulaKind")
        .value("True", STLFormulaKind::True).value("False", STLFormulaKind::False)
        .value("Atom", STLFormulaKind::Atom).value("Not", STLFormulaKind::Not)
        .value("And", STLFormulaKind::And).value("Or", STLFormulaKind::Or)
        .value("Always", STLFormulaKind::Always).value("Eventually", STLFormulaKind::Eventually)
        .value("Until", STLFormulaKind::Until).value("Release", STLFormulaKind::Release);
    py::class_<STLAtomicPredicate>(m, "STLAtomicPredicate")
        .def(py::init<const ContinuousPredicate&>())
        .def(py::init<const RealExpression&, STLComparison>())
        .def(py::init<const EffectiveScalarMultivariateFunction&, STLComparison>())
        .def("comparison", &STLAtomicPredicate::comparison)
        .def("is_symbolic", &STLAtomicPredicate::is_symbolic)
        .def("expression", &STLAtomicPredicate::expression, py::return_value_policy::copy)
        .def("function", &STLAtomicPredicate::function, py::return_value_policy::copy)
        .def("variables", [](const STLAtomicPredicate& p) { return names_of(p.variables()); })
        .def("margin", &STLAtomicPredicate::margin)
        .def("complement", &STLAtomicPredicate::complement)
        .def("__str__", &printed<STLAtomicPredicate>);
    m.def("identical", [](const STLAtomicPredicate& a, const STLAtomicPredicate& b) { return identical(a, b); });
    py::class_<STLFormula>(m, "STLFormula")
        .def(py::init<Bool>())
        .def(py::init<const STLAtomicPredicate&>())
        .def("kind", &STLFormula::kind)
        .def("arity", &STLFormula::arity)
        .def("child", &STLFormula::child, py::return_value_policy::copy)
        .def("atomic_predicate", &STLFormula::atomic_predicate, py::return_value_policy::copy)
        .def("interval", &STLFormula::interval, py::return_value_policy::copy)
        .def("horizon", &STLFormula::horizon)
        .def("variables", [](const STLFormula& f) { return names_of(f.variables()); })
        .def("__invert__", [](const STLFormula& f) { return !f; })
        .def("__and__", [](const STLFormula& a, const STLFormula& b) { return a && b; })
        .def("__or__", [](const STLFormula& a, const STLFormula& b) { return a || b; })
        .def("__bool__", [](const STLFormula&) -> bool { throw py::type_error("STL formulas are not Python booleans; use &, | and ~"); })
        .def("__str__", &printed<STLFormula>);
    m.def("truth", []() { return truth(); });
    m.def("falsity", []() { return falsity(); });
    m.def("predicate", [](const STLAtomicPredicate& p) { return predicate(p); });
    m.def("predicate", [](const ContinuousPredicate& p) { return predicate(p); });
    m.def("predicate", [](const RealExpression& e, STLComparison c) { return predicate(e, c); });
    m.def("predicate", [](const EffectiveScalarMultivariateFunction& f, STLComparison c) { return predicate(f, c); });
    m.def("implies", [](const STLFormula& a, const STLFormula& b) { return implies(a, b); });
    m.def("identical", [](const STLFormula& a, const STLFormula& b) { return identical(a, b); });
    m.def("negation_normal_form", &negation_normal_form);
    auto globally = [](const STLFormula& f, const py::object& i) { return G(f, interval_from_python(i)); };
    auto finally = [](const STLFormula& f, const py::object& i) { return F(f, interval_from_python(i)); };
    auto until_op = [](const STLFormula& f, const STLFormula& g, const py::object& i) { return U(f, g, interval_from_python(i)); };
    auto release_op = [](const STLFormula& f, const STLFormula& g, const py::object& i) { return R(f, g, interval_from_python(i)); };
    m.def("always", globally); m.def("G", globally);
    m.def("eventually", finally); m.def("F", finally);
    m.def("until", until_op); m.def("U", until_op);
    m.def("release", release_op); m.def("R", release_op);
    export_signal<FloatDPApproximation>(m, "STLSampledSignal");
    export_signal<FloatDPBounds>(m, "ValidatedSTLSampledSignal");
}
