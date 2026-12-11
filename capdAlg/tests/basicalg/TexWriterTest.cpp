/////////////////////////////////////////////////////////////////////////////
/// @file TexWriterTest.cpp
///
/// @author Tomasz Kapela
///
/// @date 2015-11-04
/////////////////////////////////////////////////////////////////////////////

// Copyright (C) 2000-2015 by the CAPD Group.
//
// This file constitutes a part of the CAPD library,
// distributed under the terms of the GNU General Public License.
// Consult  http://capd.ii.edu.pl/ for details.



#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN

#include "doctest.h"

#include <cmath>
#include <sstream>

/// the check of BOOST_CHECK_CLOSE(a, b, percent): |a-b| is at most percent % of |a| and of |b|
inline bool capdCheckClose(double a, double b, double percent){
  const double d = std::abs(a - b), t = percent / 100.0;
  return d <= t * std::abs(a) && d <= t * std::abs(b);
}

#include <capd/auxil/Logger.h>
#include <capd/basicalg/TexWriter.h>

using namespace capd;
using namespace capd::basicalg;

TEST_SUITE_BEGIN("TexWriterDouble");
namespace TexWriterDouble {

TEST_CASE("numberOfDigits")
{

  std::ostringstream sout;
  capd::TexWriter out(sout);

  CHECK_EQ(3, out.numberOfDigits(112.1432453254));
  CHECK_EQ(31, out.numberOfDigits(1.1432453254e30));
  CHECK_EQ(256, out.numberOfDigits(1.1432453254e255));
  CHECK_EQ(1, out.numberOfDigits(0.123));
  CHECK_EQ(1, out.numberOfDigits(0.000123));
  CHECK_EQ(1, out.numberOfDigits(1.23e-42));
  CHECK_EQ(3, out.numberOfDigits(-112.1432453254));
  CHECK_EQ(31, out.numberOfDigits(-1.1432453254e30));
  CHECK_EQ(256, out.numberOfDigits(-1.1432453254e255));
  CHECK_EQ(1, out.numberOfDigits(-0.123));
  CHECK_EQ(1, out.numberOfDigits(-0.000123));
  CHECK_EQ(1, out.numberOfDigits(-1.23e-42));
  CHECK_EQ(1, out.numberOfDigits(0.0));

}

TEST_CASE("totalNumberOfDigits")
{
  {
  int precision = 10;
  int numDecDig = 0, length = 0, exponent=-1;
  double left = 1.0, right=1.0;
  capd::TexWriter::computeNumberOfDigitsForInterval(left, right, precision, TexWriter::FloatSci, numDecDig, length, exponent );
  CHECK_EQ(1, numDecDig);
  CHECK_EQ(11, length);
  CHECK_EQ(0, exponent);
  CHECK_EQ(1.0, left);
  CHECK_EQ(1.0, right);
  }
  {
  int precision = 10;
  int numDecDig = 0, length = 0, exponent=-1;
  double left = 1.0, right=0.01;
  capd::TexWriter::computeNumberOfDigitsForInterval(left, right, precision, TexWriter::FloatSci, numDecDig, length, exponent );
  CHECK_EQ(1, numDecDig);
  CHECK_EQ(11, length);
  CHECK_EQ(0, exponent);
  CHECK_EQ(1.0, left);
  CHECK_EQ(0.01, right);
  }
  {
  int precision = 10;
  int numDecDig = 0, length = 0, exponent=-1;
  double left = 0.01, right=1.0;
  capd::TexWriter::computeNumberOfDigitsForInterval(left, right, precision, TexWriter::FloatSci, numDecDig, length, exponent );
  CHECK_EQ(1, numDecDig);
  CHECK_EQ(11, length);
  CHECK_EQ(0, exponent);
  CHECK_EQ(0.01, left);
  CHECK_EQ(1.0, right);
  }
  {
  int precision = 10;
  int numDecDig = 0, length = 0, exponent=-1;
  double left = 10., right=10.0;
  capd::TexWriter::computeNumberOfDigitsForInterval(left, right, precision, TexWriter::FloatSci, numDecDig, length, exponent );
  CHECK_EQ(1, numDecDig);
  CHECK_EQ(11, length);
  CHECK_EQ(1, exponent);
  CHECK(capdCheckClose(1.0, left, 1./precision));
  CHECK(capdCheckClose(1.0, right, 1./precision));
  }
  {
  int precision = 10;
  int numDecDig = 0, length = 0, exponent=-1;
  double left = 10.0, right=1000.0;
  capd::TexWriter::computeNumberOfDigitsForInterval(left, right, precision, TexWriter::FloatSci, numDecDig, length, exponent );
  CHECK_EQ(1, numDecDig);
  CHECK_EQ(11, length);
  CHECK_EQ(3, exponent);
  CHECK(capdCheckClose(0.01, left, 1e-13));
  CHECK(capdCheckClose(1.0, right, 1e-13));
  }
  {
  int precision = 10;
  int numDecDig = 0, length = 0, exponent=-1;
  double left = 0.01, right=1.0;
  capd::TexWriter::computeNumberOfDigitsForInterval(left, right, precision, TexWriter::FloatSci, numDecDig, length, exponent );
  CHECK_EQ(1, numDecDig);
  CHECK_EQ(11, length);
  CHECK_EQ(0, exponent);
  CHECK(capdCheckClose(0.01, left, 1e-13));
//  CHECK_EQ(0.01, left);
  CHECK(capdCheckClose(1.0, right, 1e-13));
  }
  {
  int precision = 10;
  int numDecDig = 0, length = 0, exponent=-1;
  double left = -1.0, right=-1.0;
  capd::TexWriter::computeNumberOfDigitsForInterval(left, right, precision, TexWriter::FloatSci, numDecDig, length, exponent );
  CHECK_EQ(1, numDecDig);
  CHECK_EQ(11, length);
  CHECK_EQ(0, exponent);
  CHECK_EQ(-1.0, left);
  CHECK_EQ(-1.0, right);
  }
  {
  int precision = 10;
  int numDecDig = 0, length = 0, exponent=-1;
  double left = -1.0, right=1.0;
  capd::TexWriter::computeNumberOfDigitsForInterval(left, right, precision, TexWriter::FloatSci, numDecDig, length, exponent );
  CHECK_EQ(1, numDecDig);
  CHECK_EQ(11, length);
  CHECK_EQ(0, exponent);
  CHECK_EQ(-1.0, left);
  CHECK_EQ(1.0, right);
  }
  {
  int precision = 10;
  int numDecDig = 0, length = 0, exponent=-1;
  double left = 1.0e123, right=1.0e122;
  capd::TexWriter::computeNumberOfDigitsForInterval(left, right, precision, TexWriter::FloatSci, numDecDig, length, exponent );
  CHECK_EQ(1, numDecDig);
  CHECK_EQ(11, length);
  CHECK_EQ(123, exponent);
  CHECK(capdCheckClose(1.0, left, 1e-13));
  CHECK(capdCheckClose(0.1, right, 1e-13));
  }
  {
  int precision = 10;
  int numDecDig = 0, length = 0, exponent=-1;
  double left = 1.0e-124, right=1.0e-123;
  capd::TexWriter::computeNumberOfDigitsForInterval(left, right, precision, TexWriter::FloatSci, numDecDig, length, exponent );
  CHECK_EQ(1, numDecDig);
  CHECK_EQ(11, length);
  CHECK_EQ(-123, exponent);
  CHECK(capdCheckClose(0.1, left, 1e-12));
  CHECK(capdCheckClose(1., right, 1e-12));
  }
}


//  {
//
//    Vector<int, 0> v1 = {1, 2, 3};
//
//    CHECK_EQ(3, v1.dimension());
//    CHECK_EQ(1, v1[0]);
//    CHECK_EQ(2, v1[1]);
//    CHECK_EQ(3, v1[2]);
//  }
//
//  {
//    Vector<int, 0> v1({1, 2, 3});
//
//    CHECK_EQ(3, v1.dimension());
//    CHECK_EQ(1, v1[0]);
//    CHECK_EQ(2, v1[1]);
//    CHECK_EQ(3, v1[2]);
//  }
//
//  {
//    typedef Vector<int, 2> V2;
//    CHECK_THROWS_AS(V2 v1({1, 2, 3}), std::range_error);
//  }




} // namespace TexWriterDouble
TEST_SUITE_END();

//INIT_CAPD_CXX_LOGGER;

//INIT_CAPD_CXX_LOGGER;
