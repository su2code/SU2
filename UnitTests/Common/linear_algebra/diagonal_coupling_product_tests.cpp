/*!
 * \file diagonal_coupling_product_tests.cpp
 * \brief Tests of the matrix-vector product with diagonal coupling blocks.
 * \author N. Beishuizen
 * \version 8.6.0 "Harrier"
 *
 * SU2 Project Website: https://su2code.github.io
 *
 * The SU2 Project is maintained by the SU2 Foundation
 * (http://su2foundation.org)
 *
 * Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
 *
 * SU2 is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * SU2 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with SU2. If not, see <http://www.gnu.org/licenses/>.
 */


#include "catch.hpp"
#include "../../UnitQuadTestCase.hpp"
#include "../../../Common/include/linear_algebra/CMatrixVectorProduct.hpp"

#include <memory>

TEST_CASE("Product with scalar couplings equals the block product", "[LinearAlgebra]") {
  cout.rdbuf(nullptr);

  UnitQuadTestCase testCase;
  testCase.InitConfig();
  testCase.InitGeometry();

  cout.rdbuf(testCase.orig_buf);

  auto* geometry = testCase.geometry.get();
  const auto* config = testCase.config.get();
  const auto nPoint = geometry->GetnPoint();
  const auto nPointDomain = geometry->GetnPointDomain();
  constexpr unsigned short nVar = 3;

  CSysMatrix<su2mixedfloat> matrix;
  matrix.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config);
  matrix.SetValZero();

  /*--- Dense point blocks, diagonal blocks between points that differ in both directions. ---*/
  su2double block[nVar * nVar];
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
    for (auto i = 0u; i < nVar; ++i)
      for (auto j = 0u; j < nVar; ++j)
        block[i * nVar + j] = (i == j) ? 4.0 + 0.1 * iPoint : 0.1 * (i + 1) - 0.05 * j + 0.01 * iPoint;
    matrix.SetBlock(iPoint, iPoint, block);
  }
  for (auto iEdge = 0ul; iEdge < geometry->GetnEdge(); ++iEdge) {
    const auto iPoint = geometry->edges->GetNode(iEdge, 0);
    const auto jPoint = geometry->edges->GetNode(iEdge, 1);
    for (auto k = 0u; k < nVar * nVar; ++k) block[k] = 0.0;
    for (auto i = 0u; i < nVar; ++i) block[i * nVar + i] = -1.0 - 0.1 * i - 0.01 * iEdge;
    matrix.SetBlock(iPoint, jPoint, block);
    for (auto i = 0u; i < nVar; ++i) block[i * nVar + i] = -0.5 - 0.2 * i + 0.02 * iEdge;
    matrix.SetBlock(jPoint, iPoint, block);
  }

  REQUIRE(matrix.CouplingBlocksAreDiagonal());
  REQUIRE_FALSE(matrix.PointBlocksAreDiagonal());

  std::vector<std::unique_ptr<CSysMatrix<su2mixedfloat>>> components;
  std::vector<const CSysMatrix<su2mixedfloat>*> couplings;
  for (auto iVar = 0u; iVar < nVar; ++iVar) {
    components.push_back(std::make_unique<CSysMatrix<su2mixedfloat>>());
    components.back()->Initialize(nPoint, nPointDomain, 1, 1, true, geometry, config);
    components.back()->SetDiagonalComponent(matrix, iVar);
    couplings.push_back(components.back().get());
  }

  CSysVector<su2mixedfloat> x(nPoint, nPointDomain, nVar, 0.0), y_block(x), y_scalar(x);
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint)
    for (auto iVar = 0u; iVar < nVar; ++iVar) x(iPoint, iVar) = 1.0 + 0.3 * iVar - 0.02 * iPoint;

  matrix.MatrixVectorProduct(x, y_block, geometry, config);
  const CDiagonalCouplingProduct<su2mixedfloat> product(matrix, couplings, geometry, config);
  product(x, y_scalar);

  for (auto iPoint = 0ul; iPoint < nPointDomain; ++iPoint)
    for (auto iVar = 0u; iVar < nVar; ++iVar)
      CHECK(static_cast<double>(y_scalar(iPoint, iVar)) ==
            Approx(static_cast<double>(y_block(iPoint, iVar))).epsilon(1e-6));

  /*--- One off-diagonal entry between two points makes the couplings non-diagonal. ---*/
  const auto iPoint = geometry->edges->GetNode(0, 0);
  const auto jPoint = geometry->edges->GetNode(0, 1);
  matrix.GetBlock(iPoint, jPoint)[1] = 0.5;
  CHECK_FALSE(matrix.CouplingBlocksAreDiagonal());

  /*--- Diagonal point blocks. ---*/
  for (auto i = 0u; i < nVar * nVar; ++i) block[i] = (i % (nVar + 1) == 0) ? 2.0 : 0.0;
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) matrix.SetBlock(iPoint, iPoint, block);
  CHECK(matrix.PointBlocksAreDiagonal());
}
