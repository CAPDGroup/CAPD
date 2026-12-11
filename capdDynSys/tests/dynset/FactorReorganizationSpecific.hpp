// @addtogroup capd
/// @{

/////////////////////////////////////////////////////////////////////////////
/// @file FactorReorganization.cpp
///
/// @author kapela
/// Created on: Oct 21, 2009
/////////////////////////////////////////////////////////////////////////////

// Copyright (C) 2009 by the CAPD Group.
//
// This file constitutes a part of the CAPD library,
// distributed under the terms of the GNU General Public License.
// Consult  http://capd.wsb-nlu.edu.pl/ for details.

#ifndef CAPD_FACTOR_REORGANIZATION_SPECIFIC_HPP
#define CAPD_FACTOR_REORGANIZATION_SPECIFIC_HPP

TEST_CASE("test_reorganize") {
  typedef SetType::ScalarType Interval;
  SetType::VectorType x(2), r0(2), r(2);
  x[0] = Interval(-1,3.); x[1] = Interval(2,8);
  SetType set = SetType(x);
  SetType::MatrixType C(2,2);
  C(1,1)= 0; C(1,2)= 3;
  C(2,1)= 2; C(2,2)= 0;
  set.set_C(C);
  r[0] = Interval(-1.,1); r[1]= Interval(-90.,100.);
  set.set_r(r);
  CHECK(set.isReorganizationNeeded(set));
  set.reorganize(set);
  r0[0] = Interval(-10,10); r0[1] = Interval(-94.,104.);
  r[0] = Interval(0.,0.); r[1] = Interval(0.);
  C(1,1)= 1; C(1,2)= 0;
  C(2,1)= 0; C(2,2)= 1;

  CHECK_EQ(r0, set.get_r0());
  CHECK_EQ(r, set.get_r());
  CHECK_EQ(C, set.get_C());
   set.setFactor(1);
  CHECK_EQ(1.0, set.getC0Factor());
  CHECK(!set.isReorganizationNeeded(set));

  set.reorganize(set);
  CHECK_EQ(r0, set.get_r0());
  CHECK_EQ(r, set.get_r());
  CHECK_EQ(C, set.get_C());
}

TEST_CASE("test_reorganize2") {
  typedef SetType::ScalarType Interval;
  SetType::VectorType x(2), r0(2), r(2);
  x[0] = Interval(-1,3.); x[1] = Interval(2.,8.); // (1,5) +[-2,2]x[-3,3]
  SetType set = SetType(x);
  SetType::MatrixType C(2,2);
  C(1,1)= 2; C(1,2)= 2;
  C(2,1)= 2; C(2,2)= 0;
  set.set_C(C);
  r[0] = Interval(-1.,4.); r[1]= Interval(-50.,100.);
  set.set_r(r);

  set.reorganize(set);
  r0[0] = Interval(-11,14); r0[1] = Interval(-54.,104.);
  r[0] = Interval(0); r[1] = Interval(0.);
  C(1,1)= 1; C(1,2)= 0;
  C(2,1)= 0; C(2,2)= 1;

  CHECK_EQ(r0, set.get_r0());
  CHECK_EQ(r, set.get_r());
  CHECK_EQ(C, set.get_C());
}

#endif // CAPD_FACTOR_REORGANIZATION_SPECIFIC_HPP
/// @}
