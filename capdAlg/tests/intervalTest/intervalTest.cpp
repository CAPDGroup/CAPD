
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <cmath>
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN

#include "doctest.h"

#include "capd/rounding/DoubleRounding.h"
#include "capd/intervals/DoubleInterval.h"
#include "capd/intervals/IntervalError.h"

using namespace std;

using interval = capd::interval;

TEST_CASE("basics")
{
    interval a {};
    CHECK_EQ(a, interval(0.0, 0.0));
    CHECK_EQ(a.leftBound(), 0.0);
    CHECK_EQ(a.rightBound(), 0.0);
    CHECK_EQ(a.left(), interval(0.0, 0.0));
    CHECK_EQ(a.right(), interval(0.0, 0.0));

    interval b(1.0);
    CHECK_EQ(b, interval(1.0, 1.0));
    CHECK_EQ(b.leftBound(), 1.0);
    CHECK_EQ(b.rightBound(), 1.0);
    CHECK_EQ(b.left(), interval(1.0, 1.0));
    CHECK_EQ(b.right(), interval(1.0, 1.0));

    interval c(2.0, 3.0);
    CHECK_EQ(c, interval(2.0, 3.0));
    CHECK_EQ(c.leftBound(), 2.0);
    CHECK_EQ(c.rightBound(), 3.0);
    CHECK_EQ(c.left(), interval(2.0, 2.0));
    CHECK_EQ(c.right(), interval(3.0, 3.0));

    interval d(c);
    CHECK_EQ(d, interval(2.0, 3.0));
    CHECK_EQ(d.leftBound(), 2.0);
    CHECK_EQ(d.rightBound(), 3.0);
    CHECK_EQ(d.left(), interval(2.0, 2.0));
    CHECK_EQ(d.right(), interval(3.0, 3.0));

    interval e(2.5, 3.0);
    CHECK_EQ(e, interval(2.5, 3.0));
    CHECK_EQ(e.leftBound(), 2.5);
    CHECK_EQ(e.rightBound(), 3.0);
    CHECK_EQ(e.left(), interval(2.5, 2.5));
    CHECK_EQ(e.right(), interval(3.0, 3.0));

    CHECK_EQ(left(c), 2.0);
    CHECK_EQ(right(c), 3.0);

    CHECK(a < b);
    CHECK(a <= b);
    CHECK(!(a > b));
    CHECK(!(a >= b));

    CHECK(!(b==c));
    CHECK(b!=c);

    CHECK(b < c);
    CHECK(b <= c);
    CHECK(!(b > c));
    CHECK(!(b >= c));

    CHECK(b == 1.0);
    CHECK(!(b != 1.0));

    CHECK(!(b < 1.0));
    CHECK(b <= 1.0);
    CHECK(!(b > 1.0));
    CHECK(b >= 1.0);

    CHECK(c.contains(e));
    CHECK(!(c.containsInInterior(e)));
    CHECK(c.contains(2.5));
    CHECK(d.subset(c));
    CHECK(!(d.subsetInterior(c)));

    c.split(c,b);
    CHECK_EQ(c, interval(2.5, 2.5));
    CHECK_EQ(b, interval(-0.5, 0.5));
}

TEST_CASE("parse_from_sstream")
{
    interval a {};
    std::istringstream myStr("[3.21312312, 4.324324324]");
    myStr >> a;
    CHECK(std::abs(a.leftBound() - 3.2131312) <= 8.1e-6);
    CHECK_EQ(a.rightBound(), 4.324324324);
}
 
TEST_CASE("operators")
{
    interval c(2.0, 3.0);
    interval d = c;
    interval e(-1.0, 4.0);
    interval f(4.0, 5.0);
    
    c += e;
    CHECK_EQ(c, interval(1.0, 7.0));
    
    c -= e;
    CHECK_EQ(c, interval(-3.0, 8.0));
    
    c *= e;
    CHECK_EQ(c, interval(-12.0, 32.0));
    
    c /= f;
    CHECK_EQ(c, interval(-3.0, 8.0));
    
    interval b(1.0);
    b = (b*(c+(-d))/f - e);
    CHECK_EQ(b, interval(-5.5, 2.5));

    const interval y = interval(-3, -2);

    CHECK_EQ(y+3, interval(0.0, 1.0));
    CHECK_EQ(y-3, interval(-6.0, -5.0));
    CHECK_EQ(y*3, interval(-9.0, -6.0));
    CHECK_EQ(y/3, interval(-1.0, -2.0/3));
    CHECK_EQ(3+y, interval(0.0, 1.0));
    CHECK_EQ(3-y, interval(5.0, 6.0));
    CHECK_EQ(3*y, interval(-9.0, -6.0));
    CHECK_EQ(3/y, interval(-1.5, -1.0));
}

TEST_CASE("functions")
{
    interval e(-1.0, 4.0);

    constexpr double pi    = 3.14159265358979323;
    interval interval_pi = interval::pi();
    CHECK(interval_pi.contains(pi));
    CHECK_LE(interval_pi.rightBound() - interval_pi.leftBound(), 5.0e-16);

    constexpr double sqrt2 = 1.41421356237309504;
    interval interval_sqrt2 = sqrt(interval(2.0));
    CHECK(interval_sqrt2.contains(sqrt2));
    CHECK_LE(interval_sqrt2.rightBound() - interval_sqrt2.leftBound(), 3.0e-16);

    constexpr double sqrt3 = 1.73205080756887729;
    interval interval_sqrt3 = sqrt(interval(3.0));
    CHECK(interval_sqrt3.contains(sqrt3));
    CHECK_LE(interval_sqrt3.rightBound() - interval_sqrt3.leftBound(), 3.0e-16);

    interval x((interval::pi() / 6).leftBound(),
                (interval::pi() / 4).rightBound());

    auto sin_x = sin(x);
    CHECK(std::abs(sin_x.leftBound() - 0.5) <= 4.5e-16);
    CHECK(std::abs(sin_x.rightBound() - sqrt2 / 2) <= 2.3e-16);

    auto cos_x = cos(x);
    CHECK(std::abs(cos_x.leftBound() - sqrt2 / 2) <= 3.4e-16);
    CHECK(std::abs(cos_x.rightBound() - sqrt3 / 2) <= 4.5e-16);

    auto tan_x = tan(x);
    CHECK(std::abs(tan_x.leftBound() - 1 / sqrt3) <= 8.9e-16);
    CHECK(std::abs(tan_x.rightBound() - 1) <= 8.9e-16);

    auto cot_x = cot(x);
    CHECK(std::abs(cot_x.leftBound() - 1) <= 8.9e-16);
    CHECK(std::abs(cot_x.rightBound() - sqrt3) <= 2.5e-15);

    x = interval(1.0/3, 1.0/2);

    constexpr double atan_1_3 = 0.32175055439664219;
    constexpr double atan_1_2 = 0.46364760900080612;

    auto atan_x = atan(x);
    CHECK(std::abs(atan_x.leftBound() - atan_1_3) <= 0.0);
    CHECK(std::abs(atan_x.rightBound() - atan_1_2) <= 3.4e-16);

    constexpr double asin_1_3 = 0.33983690945412194;

    auto asin_x = asin(x);
    CHECK(std::abs(asin_x.leftBound() - asin_1_3) <= 5.6e-17);
    CHECK(std::abs(asin_x.rightBound() - pi / 6) <= 6.7e-16);

    constexpr double acos_1_3 = 1.23095941734077468;

    auto acos_x = acos(x);
    CHECK(std::abs(acos_x.leftBound() - pi / 3) <= 2.5e-15);
    CHECK(std::abs(acos_x.rightBound() - acos_1_3) <= 2.3e-15);
   
    interval y(1.0, 2.0);

    constexpr double e_constant = 2.71828182845904523536;
    auto exp_y = exp(y);
    CHECK(std::abs(exp_y.leftBound() - e_constant) <= 0.0);
    CHECK(std::abs(exp_y.rightBound() - e_constant * e_constant) <= 5.4e-15);

    constexpr double log_e_2 = 0.6931471805599453094;
    auto ln_y = log(y);
    CHECK(std::abs(ln_y.leftBound()) <= 0.0);
    CHECK(std::abs(ln_y.rightBound() - log_e_2) <= 3.4e-16);

    auto pow_y_2_3 = power(y, interval(2,3));
    CHECK(std::abs(pow_y_2_3.leftBound() - 1.0) <= 0.0);
    CHECK(std::abs(pow_y_2_3.rightBound() - 8.0) <= 1.6e-14);
   
    y = interval(-3, -2);

    auto sqr_y = y^2;
    CHECK_EQ(sqr_y, interval(4, 9));

    auto cube_y = y^3;
    CHECK_EQ(cube_y, interval(-27, -8));

    auto sqr_e = e^2;
    CHECK_EQ(sqr_e, interval(0, 16));

    y = interval(4, 9);
    auto pow_y = power(y, interval(-1.5));
    CHECK(std::abs(pow_y.leftBound() - 1.0/27) <= 1.2e-16);
    CHECK(std::abs(pow_y.rightBound() - 1.0/8) <= 2.8e-16);
}

TEST_CASE("multiplication")
{
    interval a(1.0, 2.0);

    CHECK_EQ(a * interval(1.0, 2.0), interval(1.0, 4.0));
    CHECK_EQ(a * interval(-2.0, -1.0), interval(-4.0, -1.0));
    CHECK_EQ(a * interval(-3.0, 2.0), interval(-6.0, 4.0));

    a = interval(-2.0, -1.0);
    CHECK_EQ(a * interval(1.0, 2.0), interval(-4.0, -1.0));
    CHECK_EQ(a * interval(-2.0, -1.0), interval(1.0, 4.0));
    CHECK_EQ(a * interval(-3.0, 2.0), interval(-4.0, 6.0));

    a = interval(-1.0, 3.0);
    CHECK_EQ(a * interval(1.0, 2.0), interval(-2.0, 6.0));
    CHECK_EQ(a * interval(-2.0, -1.0), interval(-6.0, 2.0));
    CHECK_EQ(a * interval(-3.0, 2.0), interval(-9.0, 6.0));
}

TEST_CASE("multiplication_with_assignment")
{
    interval a(1.0, 2.0);

    a *= interval(1.0, 2.0);
    CHECK_EQ(a, interval(1.0, 4.0));

    a = interval(1.0, 2.0);
    a *= interval(-2.0, -1.0);
    CHECK_EQ(a, interval(-4.0, -1.0));

    a = interval(1.0, 2.0);
    a *= interval(-3.0, 2.0);
    CHECK_EQ(a, interval(-6.0, 4.0));

    a = interval(-2.0, -1.0);
    a *= interval(1.0, 2.0);
    CHECK_EQ(a, interval(-4.0, -1.0));

    a = interval(-2.0, -1.0);
    a *= interval(-2.0, -1.0);
    CHECK_EQ(a, interval(1.0, 4.0));

    a = interval(-2.0, -1.0);
    a *= interval(-3.0, 2.0);
    CHECK_EQ(a, interval(-4.0, 6.0));

    a = interval(-1.0, 3.0);
    a *= interval(1.0, 2.0);
    CHECK_EQ(a, interval(-2.0, 6.0));

    a = interval(-1.0, 3.0);
    a *= interval(-2.0, -1.0);
    CHECK_EQ(a, interval(-6.0, 2.0));

    a = interval(-1.0, 3.0);
    a *= interval(-3.0, 2.0);
    CHECK_EQ(a, interval(-9.0, 6.0));
}

TEST_CASE("scalar")
{
    interval a(1.0, 2.0);

    CHECK_EQ(a * 2, interval(2.0, 4.0));
    CHECK_EQ(a * 2, interval(2.0, 4.0));
    CHECK_EQ(2 * a, interval(2.0, 4.0));

    CHECK_EQ(a / 2, interval(0.5, 1.0));
    CHECK_EQ(a / 2, interval(0.5, 1.0));
    CHECK_EQ(2 / a, interval(1.0, 2.0));

    CHECK_EQ(a + 2, interval(3.0, 4.0));
    CHECK_EQ(a + 2, interval(3.0, 4.0));
    CHECK_EQ(2 + a, interval(3.0, 4.0));

    CHECK_EQ(a - 2, interval(-1.0, 0.0));
    CHECK_EQ(a - 2, interval(-1.0, 0.0));
    CHECK_EQ(2 - a, interval(0.0, 1.0));
}

TEST_CASE("division")
{
     interval a(1.0, 2.0);
     CHECK_EQ(a / interval(1.0, 2.0), interval(0.5, 2.0));
     CHECK_EQ(a / interval(-2.0, -1.0), interval(-2.0, -0.5));

     a = interval(-2.0, -1.0);
     CHECK_EQ(a / interval(1.0, 2.0), interval(-2.0, -0.5));
     CHECK_EQ(a / interval(-2.0, -1.0), interval(0.5, 2.0));
     
     a = interval(-1.0, 3.0);
     CHECK_EQ(a / interval(1.0, 2.0), interval(-1.0, 3.0));
     CHECK_EQ(a / interval(-2.0, -1.0), interval(-3.0, 1.0));
}

TEST_CASE("divison_with_assignment")
{
     interval a(1.0, 2.0);
     a /= interval(1.0, 2.0);
     CHECK_EQ(a, interval(0.5, 2.0));

     a = interval(1.0, 2.0);
     a /= interval(-2.0, -1.0);
     CHECK_EQ(a, interval(-2.0, -0.5));

     a = interval(-2.0, -1.0);
     a /= interval(1.0, 2.0);
     CHECK_EQ(a, interval(-2.0, -0.5));

     a = interval(-2.0, -1.0);
     a /= interval(-2.0, -1.0);
     CHECK_EQ(a, interval(0.5, 2.0));
 
     a = interval(-1.0, 3.0);
     a /= interval(1.0, 2.0);
     CHECK_EQ(a, interval(-1.0, 3.0));

     a = interval(-1.0, 3.0);
     a /= interval(-2.0, -1.0);
     CHECK_EQ(a, interval(-3.0, 1.0));
}

TEST_CASE("irrational_division")
{
    auto div_1_10 = interval(1.0) / interval(10.0);

    CHECK_LT(div_1_10.leftBound(), div_1_10.rightBound());
    CHECK(std::abs(div_1_10.leftBound() - 1.0/10) <= 1.4e-17);
    CHECK(std::abs(div_1_10.rightBound() - 1.0/10) <= 0.0);
}

TEST_CASE("postive_negative_zero_comparison")
{
    interval a = interval(+0.0, +0.0);
    interval b = interval(-0.0, +0.0);
    interval c = interval(-0.0, -0.0);

    CHECK_EQ(a, b);
    CHECK_EQ(b, c);
    CHECK_EQ(c, a);

    CHECK(a == b);
    CHECK(b == c);
    CHECK(c == a);
}
