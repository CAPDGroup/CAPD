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


//
#include "doctest.h"


using namespace capd;
using namespace capd::vectalg;

TEST_SUITE_BEGIN("C11StaticArrayInitTestSuite");
namespace C11StaticArrayInitTestSuite {

TEST_CASE("placeholder") {}

TEST_CASE("vectorInit")
{
   {
      Vector<int, 0> v1 = {1, 2, 3};

      CHECK_EQ(3u, v1.dimension());
      CHECK_EQ(1, v1[0]);
      CHECK_EQ(2, v1[1]);
      CHECK_EQ(3, v1[2]);
   }

   {
      Vector<int, 0> v1({1, 2, 3});

      CHECK_EQ(3u, v1.dimension());
      CHECK_EQ(1, v1[0]);
      CHECK_EQ(2, v1[1]);
      CHECK_EQ(3, v1[2]);
   }
   {
      Vector<int, 3> v1({1, 2, 3});

      CHECK_EQ(3u, v1.dimension());
      CHECK_EQ(1, v1[0]);
      CHECK_EQ(2, v1[1]);
      CHECK_EQ(3, v1[2]);
   }

   {
      typedef Vector<int, 2> V2;
      CHECK_THROWS_AS(V2 v1({1, 2, 3}), std::range_error);
   }
}

TEST_CASE("matrixInit")
{
   {
      //    int data[][2] = { {1, 2}, {4, 5} };
      Matrix<int, 0, 0> v1({{1, 2}, {4, 5}});

      CHECK_EQ(2u, v1.numberOfRows());
      CHECK_EQ(2u, v1.numberOfColumns());
      CHECK_EQ(1, v1[0][0]);
      CHECK_EQ(2, v1[0][1]);
      CHECK_EQ(4, v1[1][0]);
      CHECK_EQ(5, v1[1][1]);
   }
   {
      //    int data[][2] = { {1, 2}, {4, 5} };
      Matrix<double, 0, 0> v1({{1.0, 2.0}, {4.0, 5.0}});

      CHECK_EQ(2u, v1.numberOfRows());
      CHECK_EQ(2u, v1.numberOfColumns());
      CHECK_EQ(1., v1[0][0]);
      CHECK_EQ(2., v1[0][1]);
      CHECK_EQ(4., v1[1][0]);
      CHECK_EQ(5., v1[1][1]);
   }
   {
      Matrix<int, 0, 0> v1({{1}, {4}});
      CHECK_EQ(2u, v1.numberOfRows());
      CHECK_EQ(1u, v1.numberOfColumns());
      CHECK_EQ(1, v1[0][0]);
      CHECK_EQ(4, v1[1][0]);
   }
}
TEST_CASE("matrixInitThrow")
{
   {
      typedef Matrix<int, 0, 0> MyZMatrix;
      CHECK_THROWS_AS(MyZMatrix A1({{1, 2}, {3}}), std::range_error);
      CHECK_THROWS_AS(MyZMatrix A2({{1}, {3, 4}}), std::runtime_error);
   	  CHECK_THROWS_AS(MyZMatrix A2({{1}, {3, 4}}), std::range_error);
	}
}

// typedef Matrix<int,0,0> MyMatrix;
// int * entry = 0;

// MyMatrix foo(){
//  MyMatrix B({{1,3,4},{3,4,5}});
//  entry = &B[0][0];
//  return B;
//}
//
TEST_CASE("matrixMove")
{
   {
      typedef Matrix<int, 0, 0> MyMatrix;
      MyMatrix A = {{1, 2, 4}, {3, 4, 5}};
      MyMatrix A2(std::move(A));
      CHECK_EQ(2u, A2.numberOfRows());
      CHECK_EQ(3u, A2.numberOfColumns());
      CHECK_EQ(1, A2(1, 1));
      CHECK_EQ(2, A2(1, 2));
      CHECK_EQ(4, A2(1, 3));
      CHECK_EQ(3, A2(2, 1));
      CHECK_EQ(4, A2(2, 2));
      CHECK_EQ(5, A2(2, 3));
      CHECK_EQ(0, (long)&A[0][0]);
      //    CHECK_EQ(0, A.numberOfRows());
      //    CHECK_EQ(0, A.numberOfColumns());
      //    std::cout << A.numberOfColumns() << "\n";
   }
   {
      typedef Matrix<int, 0, 0> MyMatrix;
      MyMatrix A = {{1, 2, 4}, {3, 4, 5}};
      MyMatrix B = {{-1, -2}, {-3, -4}};
      //    std::cout << "B c = " <<  B.numberOfColumns() << " r= " << B.numberOfRows() << "\n";
      //    std::cout << A << "\n" << B << "\n=========\n";
      B = std::move(A);
      CHECK_EQ(2u, B.numberOfRows());
      CHECK_EQ(3u, B.numberOfColumns());
      CHECK_EQ(1, B(1, 1));
      CHECK_EQ(2, B(1, 2));
      CHECK_EQ(4, B(1, 3));
      CHECK_EQ(3, B(2, 1));
      CHECK_EQ(4, B(2, 2));
      CHECK_EQ(5, B(2, 3));

      CHECK_EQ(2u, A.numberOfRows());
      CHECK_EQ(2u, A.numberOfColumns());
      CHECK_EQ(-1, A(1, 1));
      CHECK_EQ(-2, A(1, 2));
      CHECK_EQ(-3, A(2, 1));
      CHECK_EQ(-4, A(2, 2));

      //  std::cout << A << "\n" << B << "\n";
      //    std::cout << "A c = " <<  A.numberOfColumns() << " r= " << A.numberOfRows() << "\n";
      //    std::cout << "B c = " <<  B.numberOfColumns() << " r= " << B.numberOfRows() << "\n";
   }
}

} // namespace C11StaticArrayInitTestSuite
TEST_SUITE_END();
