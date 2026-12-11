#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/trigamma.hpp>

#include <limits>

namespace {
template <class Function>
double evaluate(Function &&function) noexcept {
    try {
        return function();
    } catch (...) {
        return std::numeric_limits<double>::quiet_NaN();
    }
}
}

extern "C" double spades_ionhammer_lgamma(double x) noexcept {
    return evaluate([&] { return boost::math::lgamma(x); });
}

extern "C" double spades_ionhammer_digamma(double x) noexcept {
    return evaluate([&] { return boost::math::digamma(x); });
}

extern "C" double spades_ionhammer_trigamma(double x) noexcept {
    return evaluate([&] { return boost::math::trigamma(x); });
}

extern "C" double spades_ionhammer_gamma_q(double a, double x) noexcept {
    return evaluate([&] { return boost::math::gamma_q(a, x); });
}

extern "C" double spades_ionhammer_gamma_q_inva(double x, double q) noexcept {
    return evaluate([&] { return boost::math::gamma_q_inva(x, q); });
}

extern "C" double spades_ionhammer_ibeta(double a, double b, double x) noexcept {
    return evaluate([&] { return boost::math::ibeta(a, b, x); });
}

extern "C" double spades_ionhammer_ibeta_inva(double b, double x, double p) noexcept {
    return evaluate([&] { return boost::math::ibeta_inva(b, x, p); });
}
