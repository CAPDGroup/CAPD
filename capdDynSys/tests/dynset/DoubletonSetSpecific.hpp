//
// DoubletonSetSpecyfic.hpp
//
//  Created on: Oct 17, 2009
//      Author: kapela
//

#ifndef CAPD_DOUBLETONSETSPECYFIC_HPP
#define CAPD_DOUBLETONSETSPECYFIC_HPP
TEST_CASE("test_constructors1"){
  SetType::VectorType v(2);
  v[0] = SetType::ScalarType(-1,1); v[1] = SetType::ScalarType(-1,3);
  SetType T(v);
  v[0] = 0.; v[1] = 1;
  CHECK_EQ(v, T.get_x());
  v[0]= SetType::ScalarType(-1,1);
  v[1]= SetType::ScalarType(-2,2);
  CHECK_EQ(v, T.get_r0());
}

#endif // CAPD_DOUBLETONSETSPECYFIC_HPP
