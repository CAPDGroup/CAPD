#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include "capd/fields/Complex.h"

using DComplex = capd::fields::Complex<double>;

TEST_SUITE_BEGIN("DComplexTest");
namespace DComplexTest {

//TEST_CASE("placeholder") {}

TEST_CASE("constructorsTest")
{
  
	DComplex a;
	CHECK_EQ(a.real(), 0.0);
	CHECK_EQ(a.imag(), 0.0);
	DComplex b(1.0);
	CHECK_EQ(b.real(), 1.0);
	CHECK_EQ(b.imag(), 0.0);
	DComplex  c(2.0, 3.0);
	CHECK_EQ(c.real(), 2.0);
	CHECK_EQ(c.imag(), 3.0);
	DComplex  d(c);
	CHECK_EQ(d.real(), 2.0);
	CHECK_EQ(d.imag(), 3.0);
}

  TEST_CASE("operatorsTest")
  {
	double a{1.0},
		b{2.0},
		c{3.0},
		d{-4.0};

	DComplex  x(a, b);
	DComplex  y(c, d);

	{
	  DComplex z = x+y;
	  CHECK_EQ(z.real(), a + c);
	  CHECK_EQ(z.imag(), b + d);
	}

	{
	  DComplex z = x-y;
	  CHECK_EQ(z.real(), a - c);
	  CHECK_EQ(z.imag(), b - d);
	}

	{
	  DComplex z = x*y;
	  CHECK_EQ(z.real(), a*c-b*d);
	  CHECK_EQ(z.imag(), a*d + b*c);
	}
	{
	  DComplex z = x/y;
//	CHECK_EQ(z.real(), a*c-b*d);
//	CHECK_EQ(z.imag(), a*d + b*c);
	}

  }

  TEST_CASE("operatorsTest2")
  {
	double a{4.0},
		b{0.0},
		c{2.0},
		d{0.0};

	DComplex  x(a, b);
	DComplex  y(c, d);

	{
	  DComplex z = x+y;
	  CHECK_EQ(z.real(), a + c);
	  CHECK_EQ(z.imag(), b + d);
	}

	{
	  DComplex z = x-y;
	  CHECK_EQ(z.real(), a - c);
	  CHECK_EQ(z.imag(), b - d);
	}

	{
	  DComplex z = x*y;
	  CHECK_EQ(z.real(), a*c-b*d);
	  CHECK_EQ(z.imag(), a*d + b*c);
	}
	{
	  DComplex z = x/y;
	  CHECK_EQ(z.real(), 2.0);
	  CHECK_EQ(z.imag(), 0.0);
	}

  }
  TEST_CASE("functionsTest")
  {
  }



} // namespace DComplexTest
TEST_SUITE_END(); 