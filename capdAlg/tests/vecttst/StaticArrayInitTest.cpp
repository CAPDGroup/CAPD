/////////////////////////////////////////////////////////////////////////////
/// @file StaticArrayInitTest.cpp
///
/// @author Mateusz Juda <mateusz.juda@gmail.com>
///
/// @date 2014-06-12
/////////////////////////////////////////////////////////////////////////////

// Copyright (C) 2000-2014 by the CAPD::RedHom Group.
//
// This file constitutes a part of the CAPD::RedHom library,
// distributed under the terms of the GNU General Public License.
// Consult  http://redhom.ii.edu.pl/ for details.

#include <capd/vectalg/Matrix.hpp>
#include <capd/vectalg/Vector.hpp>


#include "doctest.h"
 
#include <map>
#include <vector>
#include <algorithm>
#include <utility>
#include <sstream>

using namespace capd;
using namespace capd::vectalg;

TEST_SUITE_BEGIN("StaticArrayInitTestSuite");
namespace StaticArrayInitTestSuite {

TEST_CASE("vectorInit")
{
  {
    int data[] = {1, 2, 3};
    Vector<int, 0> v1(data);

    CHECK_EQ(3u, v1.dimension());
    CHECK_EQ(1, v1[0]);
    CHECK_EQ(2, v1[1]);
    CHECK_EQ(3, v1[2]);
  }

  {
    Vector<int, 0> v1((int[]){1, 2, 3});

    CHECK_EQ(3u, v1.dimension());
    CHECK_EQ(1, v1[0]);
    CHECK_EQ(2, v1[1]);
    CHECK_EQ(3, v1[2]);
  }
  {
    Vector<int, 3> v1((int[]){1, 2, 3});

    CHECK_EQ(3u, v1.dimension());
    CHECK_EQ(1, v1[0]);
    CHECK_EQ(2, v1[1]);
    CHECK_EQ(3, v1[2]);
  }

  {
    Vector<int, 2> v1((int[]){1, 2, 3});

    CHECK_EQ(2u, v1.dimension());
    CHECK_EQ(1, v1[0]);
    CHECK_EQ(2, v1[1]);
  }

}


void foo(std::string){}

TEST_CASE("matrixInit")
{
  {
    int data[][2] = { {1, 2}, {4, 5} };
    Matrix<int, 0, 0> v1(data);

    CHECK_EQ(2u, v1.numberOfRows());
    CHECK_EQ(2u, v1.numberOfColumns());
    CHECK_EQ(1, v1[0][0]);
    CHECK_EQ(2, v1[0][1]);
    CHECK_EQ(4, v1[1][0]);
    CHECK_EQ(5, v1[1][1]);
  }

  {
    int data[2][2] = { {1}, {4} };
    Matrix<int, 0, 0> v1(data);

    CHECK_EQ(2u, v1.numberOfRows());
    CHECK_EQ(2u, v1.numberOfColumns());
    CHECK_EQ(1, v1[0][0]);
    CHECK_EQ(0, v1[0][1]);
    CHECK_EQ(4, v1[1][0]);
    CHECK_EQ(0, v1[1][1]);
  }

}


} // namespace StaticArrayInitTestSuite
TEST_SUITE_END();
