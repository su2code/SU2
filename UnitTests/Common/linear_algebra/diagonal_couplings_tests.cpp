/*!
 * \file diagonal_couplings_tests.cpp
 * \brief Tests of the block matrix that stores only the diagonal of its coupling blocks.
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
#include "../../../Common/include/linear_algebra/CSysMatrix.hpp"

#include <memory>

namespace {
constexpr unsigned short nVar = 3;

/*--- Product of the points owned by this rank of two matrices, compared entry by entry. ---*/
void CheckSameProduct(const CSysMatrix<su2mixedfloat>& a, const CSysMatrix<su2mixedfloat>& b, CGeometry* geometry,
                      const CConfig* config, unsigned short nv) {
  const auto nPoint = geometry->GetnPoint();
  const auto nPointDomain = geometry->GetnPointDomain();
  const bool single_precision = sizeof(su2mixedfloat) == sizeof(float);
  const double tol = single_precision ? 1e-4 : 1e-10;
  CSysVector<su2mixedfloat> x(nPoint, nPointDomain, nv, 0.0), ya(x), yb(x);
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint)
    for (auto iVar = 0u; iVar < nv; ++iVar) x(iPoint, iVar) = 1.0 + 0.3 * iVar - 0.02 * iPoint;

  a.MatrixVectorProduct(x, ya, geometry, config);
  b.MatrixVectorProduct(x, yb, geometry, config);

  for (auto iPoint = 0ul; iPoint < nPointDomain; ++iPoint)
    for (auto iVar = 0u; iVar < nv; ++iVar)
      CHECK(static_cast<double>(yb(iPoint, iVar)) ==
            Approx(static_cast<double>(ya(iPoint, iVar))).epsilon(tol).margin(tol));
}
}  // namespace

TEST_CASE("Block matrix with diagonal couplings", "[LinearAlgebra]") {
  cout.rdbuf(nullptr);

  UnitQuadTestCase testCase;
  testCase.InitConfig();
  testCase.InitGeometry();

  cout.rdbuf(testCase.orig_buf);

  auto* geometry = testCase.geometry.get();
  const auto* config = testCase.config.get();
  const auto nPoint = geometry->GetnPoint();
  const auto nPointDomain = geometry->GetnPointDomain();

  /*--- The full matrix gets diagonal couplings, the other gets them with off-diagonal entries it must drop. ---*/
  CSysMatrix<su2mixedfloat> full, diag;
  full.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config, true, false, IDENTITY);
  diag.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config, true, false, IDENTITY, true);
  full.SetValZero();
  diag.SetValZero();
  REQUIRE(diag.HasDiagonalCouplings());
  REQUIRE_FALSE(full.HasDiagonalCouplings());

  su2double jac_ii[nVar][nVar], jac_ij[nVar][nVar], jac_ji[nVar][nVar], jac_jj[nVar][nVar];
  su2double ij_diag[nVar][nVar], ji_diag[nVar][nVar];
  for (auto iEdge = 0ul; iEdge < geometry->GetnEdge(); ++iEdge) {
    const auto iPoint = geometry->edges->GetNode(iEdge, 0);
    const auto jPoint = geometry->edges->GetNode(iEdge, 1);
    for (auto i = 0u; i < nVar; ++i) {
      for (auto j = 0u; j < nVar; ++j) {
        const bool d = (i == j);
        jac_ii[i][j] = d ? 2.0 + 0.1 * i : 0.1 * (i + 1) - 0.05 * j + 0.01 * iEdge;
        jac_jj[i][j] = d ? 1.5 - 0.1 * i : 0.02 * (i + j) - 0.01 * iEdge;
        jac_ij[i][j] = d ? -1.0 - 0.1 * i - 0.01 * iEdge : 0.3 + 0.1 * j;
        jac_ji[i][j] = d ? -0.5 - 0.2 * i + 0.02 * iEdge : -0.2 - 0.1 * i;
        ij_diag[i][j] = d ? jac_ij[i][j] : 0.0;
        ji_diag[i][j] = d ? jac_ji[i][j] : 0.0;
      }
    }
    full.SetBlocks(iEdge, iPoint, jPoint, jac_ii, ij_diag, ji_diag, jac_jj);
    diag.SetBlocks(iEdge, iPoint, jPoint, jac_ii, jac_ij, jac_ji, jac_jj);
  }

  CHECK(diag.CouplingBlocksAreDiagonal());
  CHECK_FALSE(diag.PointBlocksAreDiagonal());
  CheckSameProduct(full, diag, geometry, config, nVar);

  /*--- Block views and additions of full blocks keep only the diagonal of a coupling. ---*/
  const auto iPoint = geometry->edges->GetNode(0, 0);
  const auto jPoint = geometry->edges->GetNode(0, 1);
  su2double flat_full[nVar * nVar], flat_diag[nVar * nVar];
  for (auto i = 0u; i < nVar; ++i)
    for (auto j = 0u; j < nVar; ++j) {
      flat_diag[i * nVar + j] = jac_ij[i][j];
      flat_full[i * nVar + j] = ij_diag[i][j];
    }
  full.AddBlock(iPoint, jPoint, flat_full);
  diag.AddBlock(iPoint, jPoint, flat_diag);
  const auto view = diag.GetBlockView(iPoint, jPoint);
  for (auto i = 0u; i < nVar; ++i)
    for (auto j = 0u; j < nVar; ++j)
      CHECK(static_cast<double>(view(i, j)) ==
            Approx(static_cast<double>(full.GetBlock(iPoint, jPoint)[i * nVar + j])));
  CheckSameProduct(full, diag, geometry, config, nVar);

  /*--- Strong boundary condition on one row. ---*/
  full.DeleteValsRowi(jPoint, 1);
  diag.DeleteValsRowi(jPoint, 1);
  CheckSameProduct(full, diag, geometry, config, nVar);

  /*--- One species component of each matrix. ---*/
  for (auto iVar = 0u; iVar < nVar; ++iVar) {
    CSysMatrix<su2mixedfloat> full_var, diag_var;
    full_var.Initialize(nPoint, nPointDomain, 1, 1, true, geometry, config);
    diag_var.Initialize(nPoint, nPointDomain, 1, 1, true, geometry, config);
    full_var.SetDiagonalComponent(full, iVar);
    diag_var.SetDiagonalComponent(diag, iVar);
    CheckSameProduct(full_var, diag_var, geometry, config, 1);
  }

  /*--- Point blocks as minus the sum of the column, as with the reducer strategy. ---*/
  full.SetDiagonalAsColumnSum();
  diag.SetDiagonalAsColumnSum();
  CheckSameProduct(full, diag, geometry, config, nVar);
}
