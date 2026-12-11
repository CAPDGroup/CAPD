
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <cmath>
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

//#include "capd/rounding/DoubleRounding.h"
//#include "capd/intervals/DoubleInterval.h"
//#include "capd/intervals/IntervalError.h"
#include "capd/intervals/lib.h"
#include "capd/fields/Complex.h"
using namespace std;

using IComplex = capd::fields::Complex<capd::interval>;
using interval = capd::interval;

TEST_SUITE_BEGIN("IComplexTest");
namespace IComplexTest {

TEST_CASE("placeholder") {}

TEST_CASE("constructorsTest")
{
  IComplex a;
  CHECK_EQ(a.real(), interval(0.0,0.0));
  CHECK_EQ(a.imag(), interval(0.0,0.0));
  IComplex b(1.0);
  CHECK_EQ(b.real(), interval(1.0));
  CHECK_EQ(b.imag(), interval(0.0));
  IComplex  c(2.0, 3.0);
  CHECK_EQ(c.real(), interval(2.0,2.0));
  CHECK_EQ(c.imag(), interval(3.0,3.0));
  IComplex  d(c);
  CHECK_EQ(d.real(), interval(2.0,2.0));
  CHECK_EQ(d.imag(), interval(3.0,3.0));
  IComplex  e({2.5, 3.0},{3.0, 5.0});
  CHECK_EQ(e.real(), interval(2.5,3.0));
  CHECK_EQ(e.imag(), interval(3.0,5.0));
}
 
TEST_CASE("operatorsTest")
{
  interval a{1.0, 4.0},
           b{2.0, 5.0},
		   c{2.0, 3.0},
		   d{1.0, 7.0};

  IComplex  x(a, b);
  IComplex  y(c, d);

  {
	IComplex z = x+y;
	CHECK_EQ(z.real(), a + c);
	CHECK_EQ(z.imag(), b + d);
  }

  {
	IComplex z = x-y;
	CHECK_EQ(z.real(), a - c);
	CHECK_EQ(z.imag(), b - d);
  }

  {
	IComplex z = x*y;
	CHECK_EQ(z.real(), a*c-b*d);
	CHECK_EQ(z.imag(), a*d + b*c);
  }
  {
	IComplex z = x/y;
//	CHECK_EQ(z.real(), a*c-b*d);
//	CHECK_EQ(z.imag(), a*d + b*c);
  }

}

TEST_CASE("operatorsTest2")
{
  interval a{2.0, 4.0},
	  b{0.0, 0.0},
	  c{2.0, 2.0},
	  d{0.0, 0.0};

  IComplex  x(a, b);
  IComplex  y(c, d);

  {
	IComplex z = x+y;
	CHECK_EQ(z.real(), a + c);
	CHECK_EQ(z.imag(), b + d);
  }

  {
	IComplex z = x-y;
	CHECK_EQ(z.real(), a - c);
	CHECK_EQ(z.imag(), b - d);
  }

  {
	IComplex z = x*y;
	CHECK_EQ(z.real(), a*c-b*d);
	CHECK_EQ(z.imag(), a*d + b*c);
  }
  {
	IComplex z = x/y;
    CHECK(z.real().contains(interval{1.0,2.0}));
    CHECK(z.imag().contains(interval{0.0}));
  }

}
TEST_CASE("functionsTest")
{
}

TEST_CASE("powerTest")
{
  IComplex a{2.0, 0.0};
  double expected_real_part = 1.0 / 1024;
  for(int i=-10; i<10; i++){
  	CHECK_EQ(power(a,i), IComplex(expected_real_part, 0.0));
        std::cout << power(a,i) << std::endl;

      expected_real_part *= 2;
  }
  IComplex b{0.0, 1.0};
  CHECK_EQ(power(b,2), IComplex(-1.0, 0.0));
  CHECK_EQ(power(b,3), IComplex(0.0, -1.0));
  CHECK_EQ(power(b,4), IComplex(1.0, 0.0));
}

  void test2(
    double intervalSize = 0.1,
    double stepSize =  0.1,
    interval r = interval(1.1, 1.6),
    double eps = 1.e-14
  ) {
    if(stepSize<=0) stepSize = intervalSize;
    bool testPassed = true;
    int count = 0;
    for (interval x = -interval::pi() + eps + interval(0., intervalSize); x < interval::pi() + 0.3; x += stepSize) {

      IComplex z(r * interval(cos(x)), r * interval(sin(x)));
      auto a = arg(z);

      CHECK(((a.contains(x)) or ((a + 2 * interval::pi()).contains(x)) or ((a - 2 * interval::pi()).contains(x))));
    }
  }

  TEST_CASE("Atan2Test")
  {
    test2(0.1);
    test2(0.1, 0.1, interval(0.000000001, 1.0));
    test2(0.1, 0.1, interval(0.1, 6.0));
    test2(0.1, 0.1, interval(1.0, 100000.0));
    test2(0.2);
  }

} // namespace IComplexTest
TEST_SUITE_END();
