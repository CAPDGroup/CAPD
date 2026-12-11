//////////////////////////////////////////////////////////////////////////////
//   Package:          CAPD

/////////////////////////////////////////////////////////////////////////////
//
/// @file EmptyMaskTest.cpp
///
/// @author Daniel Wilczak
//
/////////////////////////////////////////////////////////////////////////////

// Copyright (C) CAPD group
//
// This file constitutes a part of the CAPD library,
// distributed under the terms of the GNU General Public License.
// Consult  http://capd.ii.uj.edu.pl/ for details.

#include "doctest.h"
#include "capd/capdlib.h"

using namespace capd;

DJet getPolyExpected();
DJet getIdExpected();
DJet getSwapExpected();
extern const DVector x;
extern const char formula[];

TEST_SUITE_BEGIN("EmptyMaskSuite");
namespace EmptyMaskSuite {

// C^0 tests -----------------------------------------------------------

void c0Test(DMap& f, DVector x, DJet expected){
  CHECK_EQ(f(x), DVector(expected));
  CHECK_EQ(f(10,x), DVector(expected));
  f.setMask((Multiindex*)0,(Multiindex*)0);
  CHECK_EQ(f(x), DVector(expected));
  CHECK_EQ(f(20,x), DVector(expected));

  f.setOrder(10);
  CHECK_EQ(f(x), DVector(expected));
  CHECK_EQ(f(30,x), DVector(expected));

  f.resetMask();
  CHECK_EQ(f(x), DVector(expected));
  CHECK_EQ(f(30,x), DVector(expected));
}

TEST_CASE("xc0PolyTest")
{
  DMap f(formula,3);
  c0Test(f,x,getPolyExpected());
}

TEST_CASE("xc0IdTest")
{
  DMap f("var:x,y,z;fun:x,y;",3);
  c0Test(f,x,getIdExpected());
}

TEST_CASE("xc0SwapTest")
{
  DMap f("var:x,y,z;fun:y,x;",3);
  c0Test(f,x,getSwapExpected());
}

// C^1 tests -----------------------------------------------------------

void c1Test(DMap& f, DVector x, DJet expected){
  DMatrix df(2,3), zero(2,3);
  DVector y(2);

  CHECK_EQ(f.derivative(x), DMatrix(expected));
  CHECK_EQ(f.derivative(10,x), DMatrix(expected));
  CHECK_EQ(f[x], DMatrix(expected));
  y=f(x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, DMatrix(expected));
  y=f(20,x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, DMatrix(expected));

  f.setMask((Multiindex*)0,(Multiindex*)0);
  CHECK_EQ(f.derivative(x), zero);
  CHECK_EQ(f.derivative(10,x), zero);
  CHECK_EQ(f[x], zero);
  y=f(x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  y=f(20,x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);

  f.setOrder(10);
  CHECK_EQ(f.derivative(x), zero);
  CHECK_EQ(f.derivative(10,x), zero);
  CHECK_EQ(f[x], zero);
  y=f(x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  y=f(20,x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);

  f.resetMask();
  CHECK_EQ(f.derivative(x), DMatrix(expected));
  CHECK_EQ(f.derivative(10,x), DMatrix(expected));
  CHECK_EQ(f[x], DMatrix(expected));
  y=f(x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, DMatrix(expected));
  y=f(20,x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, DMatrix(expected));

  f.setMask((Multiindex*)0,(Multiindex*)0);
  CHECK_EQ(f.derivative(x), zero);
  CHECK_EQ(f.derivative(10,x), zero);
  CHECK_EQ(f[x], zero);
  y=f(x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  y=f(20,x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
}

TEST_CASE("xc1PolyTest")
{
  DMap f(formula,3);
  c1Test(f,x,getPolyExpected());
}

TEST_CASE("xc1IdTest")
{
  DMap f("var:x,y,z;fun:x,y;",3);
  c1Test(f,x,getIdExpected());
}

TEST_CASE("xc1SwapTest")
{
  DMap f("var:x,y,z;fun:y,x;",3);
  c1Test(f,x,getSwapExpected());
}


// C^2 tests -----------------------------------------------------------

void c2Test(DMap& f, DVector x, DJet expected){
  DMatrix df(2,3), zero(2,3);
  DHessian d2f(2,3), z(2,3);
  DVector y(2);

  y=f(x,df,d2f);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, DMatrix(expected));
  CHECK_EQ(d2f, DHessian(expected));
  y=f(20,x,df,d2f);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, DMatrix(expected));
  CHECK_EQ(d2f, DHessian(expected));

  f.setMask((Multiindex*)0,(Multiindex*)0);
  y=f(x,df,d2f);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  CHECK_EQ(d2f, z);
  y=f(20,x,df,d2f);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  CHECK_EQ(d2f, z);

  f.setOrder(10);
  y=f(x,df,d2f);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  CHECK_EQ(d2f, z);
  y=f(20,x,df,d2f);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  CHECK_EQ(d2f, z);

  f.resetMask();
  y=f(x,df,d2f);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, DMatrix(expected));
  CHECK_EQ(d2f, DHessian(expected));
  y=f(20,x,df,d2f);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, DMatrix(expected));
  CHECK_EQ(d2f, DHessian(expected));

  f.setMask((Multiindex*)0,(Multiindex*)0);
  y=f(x,df,d2f);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  CHECK_EQ(d2f, z);
  y=f(20,x,df,d2f);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  CHECK_EQ(d2f, z);
}

TEST_CASE("xc2PolyTest")
{
  DMap f(formula,3);
  c2Test(f,x,getPolyExpected());
}

TEST_CASE("xc2IdTest")
{
  DMap f("var:x,y,z;fun:x,y;",3);
  c2Test(f,x,getIdExpected());
}

TEST_CASE("xc2SwapTest")
{
  DMap f("var:x,y,z;fun:y,x;",3);
  c2Test(f,x,getSwapExpected());
}

// C^n tests -----------------------------------------------------------

void cnTest(DMap& f, DVector x, DJet expected){
  DJet i(3,3,3);
  i() = x;
  i(0,0) = i(1,1) = i(2,2) = 1;
  DJet df(2,3,3), zero(2,3,3);
  zero() = expected();
  DVector y(2);

  df=f(i);
  CHECK_EQ(df, expected);
  df=f(10,i);
  CHECK_EQ(df, expected);
  y=f(x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, expected);
  y=f(20,x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, expected);

  f.setMask((Multiindex*)0,(Multiindex*)0);
  df=f(i);
  CHECK_EQ(df, zero);
  df=f(10,i);
  CHECK_EQ(df, zero);
  y=f(x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  y=f(20,x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);

  f.setOrder(10);
  df=f(i);
  CHECK_EQ(df, zero);
  df=f(10,i);
  CHECK_EQ(df, zero);
  y=f(x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  y=f(20,x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);

  f.resetMask();
  df=f(i);
  CHECK_EQ(df, expected);
  df=f(10,i);
  CHECK_EQ(df, expected);
  y=f(x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, expected);
  y=f(20,x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, expected);

  f.setMask((Multiindex*)0,(Multiindex*)0);
  df=f(i);
  CHECK_EQ(df, zero);
  df=f(10,i);
  CHECK_EQ(df, zero);
  y=f(x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
  y=f(20,x,df);
  CHECK_EQ(y, DVector(expected));
  CHECK_EQ(df, zero);
}

TEST_CASE("xcnPolyTest")
{
  DMap f(formula,3);
  cnTest(f,x,getPolyExpected());
}

TEST_CASE("xcnIdTest")
{
  DMap f("var:x,y,z;fun:x,y;",3);
  cnTest(f,x,getIdExpected());
}

TEST_CASE("xcnSwapTest")
{
  DMap f("var:x,y,z;fun:y,x;",3);
  cnTest(f,x,getSwapExpected());
}

} // namespace EmptyMaskSuite
TEST_SUITE_END();
