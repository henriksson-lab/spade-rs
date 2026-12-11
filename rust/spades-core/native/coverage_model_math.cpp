#include <boost/math/distributions/skew_normal.hpp>
#include <boost/math/special_functions/zeta.hpp>

#include <limits>

extern "C" double spades_boost_zeta(double exponent) noexcept {
    try {
        return boost::math::zeta(exponent);
    } catch (...) {
        return std::numeric_limits<double>::quiet_NaN();
    }
}

extern "C" double spades_boost_skew_normal_pdf(double value, double location,
                                               double scale, double shape) noexcept {
    try {
        const boost::math::skew_normal distribution(location, scale, shape);
        return boost::math::pdf(distribution, value);
    } catch (...) {
        return std::numeric_limits<double>::quiet_NaN();
    }
}
