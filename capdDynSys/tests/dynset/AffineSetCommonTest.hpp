//
// SetTypeCommonTest.cpp
//
//  Created on: Oct 16, 2009
//      Author: kapela
//

#ifndef CAPD_AFFINESETCOMMONTEST_CPP_HPP
#define CAPD_AFFINESETCOMMONTEST_CPP_HPP

// each test program of this directory consists of one file, so doctest's main() is defined here
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

TEST_CASE("test_getset_x") {
  SetType set(SetType::VectorType(2));
  SetType::VectorType v(2);
  v[0] = 1; v[1] = 2;
  set.set_x(v);
  CHECK_EQ(v, set.get_x());
  set.setElement_x(0, SetType::ScalarType(3));
  CHECK_NE(v, set.get_x());
  CHECK_EQ(3, set.getElement_x(0).rightBound());
}

TEST_CASE("test_getset_r") {
  SetType set(SetType::VectorType(2));
  SetType::VectorType v(2);
  v[0] = 1; v[1] = 2;
  set.set_r(v);
  CHECK_EQ(v, set.get_r());
  set.setElement_r(0, SetType::ScalarType(3));
  CHECK_NE(v, set.get_r());
  CHECK_EQ(3, set.getElement_r(0).rightBound());
}

TEST_CASE("test_getset_B") {
  SetType set(SetType::VectorType(2));
  SetType::MatrixType A(2,2);
  A[0][0] = 1; A[0][1] = 2;
  A[1][0] = 3; A[1][1] = 4;
  set.set_B(A);
  CHECK_EQ(A, set.get_B());
  set.setElement_B(0, 0, SetType::ScalarType(3));
  CHECK_NE(A, set.get_B());
  CHECK_EQ(3, set.getElement_B(0,0).rightBound());
  
  SetType::VectorType v(2);
  v[0] = 5; v[1] = 6;
  set.setColumn_B(1,v);
  set.setRow_B(0,v);
  SetType::MatrixType E(2,2);
    E[0][0] = 5; E[0][1] = 6;
    E[1][0] = 3; E[1][1] = 6;
  CHECK_EQ(E, set.get_B());
}

TEST_CASE("test_max_width"){
  SetType::VectorType v(SetType::VectorType(2));
  v[0] = SetType::ScalarType(-1,1); v[1] = SetType::ScalarType(1,3);
  SetType S(v);
  CHECK_EQ(2, maxWidth(SetType::VectorType(S)));
  CHECK_EQ(v, SetType::VectorType(S));
}

TEST_CASE("test_constructors"){
  SetType::VectorType v(2), x(2);
  x[0] = 1; x[1] = 0;
  v[0] = SetType::ScalarType(-1,1); v[1] = SetType::ScalarType(-1,3);
  SetType S(x,v);
  SetType::MatrixType C(2,2);
  C[0][0]= 0; C[0][1]= 1;
  C[1][0]= -1; C[1][1]= 0;
  SetType S2(x, C, v);
  v[0] = SetType::ScalarType(0,2);
  CHECK_EQ(v, SetType::VectorType(S));
  v[0] = SetType::ScalarType(0,4); v[1] = SetType::ScalarType(-1,1);
  CHECK_EQ(v, SetType::VectorType(S2));

}




#endif // CAPD_AFFINESETCOMMONTEST_CPP_HPP
