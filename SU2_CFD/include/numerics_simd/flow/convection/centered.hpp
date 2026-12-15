/*!
 * \file centered.hpp
 * \brief Centered convective schemes.
 * \author P. Gomes, F. Palacios, T. Economon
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

#pragma once

#include "../../CNumericsSIMD.hpp"
#include "../../util.hpp"
#include "../variables.hpp"
#include "common.hpp"
#include "../../../variables/CEulerVariable.hpp"
#include "../../../../../Common/include/geometry/CGeometry.hpp"

/*!
 * \class CCenteredBase
 * \ingroup ConvDiscr
 * \brief Base class for Centered schemes, derived classes implement
 * the dissipation term in a const "finalizeFlux" method.
 * \note See CRoeBase for the role of Base.
 */
template<class Derived, class Base>
class CCenteredBase : public Base {
protected:
  using Base::nDim;
  static constexpr size_t nVar = CCompressibleConservatives<nDim>::nVar;
  static constexpr size_t nPrimVar = Max(Base::nPrimVar, nDim+5);

  const su2double gamma;
  const su2double fixFactor;
  const bool dynamicGrid;
  const su2double stretchParam = 0.3;
  const CVariable* const tkeVars; /*!< \brief SST turbulence variables (k is part of the total energy), else nullptr. */

  /*!
   * \brief Constructor, store some constants and pass the arguments to base.
   * \param[in] turbVars - Variables of the turbulence solver, or nullptr.
   */
  CCenteredBase(const CConfig& config, int iMesh, const CVariable* turbVars = nullptr) :
    Base(config, iMesh, turbVars),
    gamma(config.GetGamma()),
    fixFactor(config.GetCent_Jac_Fix_Factor()),
    dynamicGrid(config.GetDynamic_Grid()),
    tkeVars(config.GetKind_Turb_Model() == TURB_MODEL::SST ? turbVars : nullptr) {
  }

  /*!
   * \brief Special treatment needed to fetch integer data.
   */
  template<class T, size_t N>
  FORCEINLINE static Double numNeighbor(const simd::Array<T,N>& idx, const CGeometry& geometry) {
    Double n;
    for (size_t k=0; k<N; ++k) n[k] = geometry.nodes->GetnNeighbor(idx[k]);
    return n;
  }
  FORCEINLINE static Double numNeighbor(unsigned long idx, const CGeometry& geometry) {
    return geometry.nodes->GetnNeighbor(idx);
  }

  /*!
   * \brief Scalar JST dissipation (2nd and 4th order), shared by the JST and LD2 schemes.
   */
  template<class PrimVarType>
  FORCEINLINE void addJSTDissipation(const su2double& kappa2,
                                     const su2double& kappa4,
                                     VectorDbl<nVar>& flux,
                                     MatrixDbl<nVar>& jac_i,
                                     MatrixDbl<nVar>& jac_j,
                                     const bool implicit,
                                     const Double& area,
                                     const Double& projVel,
                                     const PrimVarType& avgV,
                                     const CPair<PrimVarType>& V,
                                     const VectorDbl<nVar>& diffU,
                                     const Int& iPoint,
                                     const Int& jPoint,
                                     const CGeometry& geometry,
                                     const CEulerVariable& solution) const {

    Double lambda = abs(projVel) + avgV.speedSound()*area;
    lambda = correctedSpectralRadius(iPoint, jPoint, lambda, stretchParam, solution);

    /*--- Compute dissipation coefficients. ---*/

    const auto ni = numNeighbor(iPoint, geometry);
    const auto nj = numNeighbor(jPoint, geometry);
    const Double sc2 = 3 * (ni+nj) / (ni*nj);
    const Double sc4 = 0.25*pow(sc2, 2);

    const auto si = gatherVariables(iPoint, solution.GetSensor());
    const auto sj = gatherVariables(jPoint, solution.GetSensor());
    const Double eps2 = kappa2 * 0.5*(si+sj) * sc2;
    const Double eps4 = fmax(0.0, kappa4-eps2) * sc4;

    /*--- Update flux and Jacobians with dissipation terms. ---*/

    const auto lapl_i = gatherVariables<nVar>(iPoint, solution.GetUndivided_Laplacian());
    const auto lapl_j = gatherVariables<nVar>(jPoint, solution.GetUndivided_Laplacian());

    for (size_t iVar = 0; iVar < nVar; ++iVar) {
      flux(iVar) += (eps2*diffU(iVar) - eps4*(lapl_i(iVar)-lapl_j(iVar))) * lambda;
    }

    if (implicit) {
      const Double dissip_i = fixFactor * (eps2 + eps4*(ni+1)) * lambda;
      const Double dissip_j = -fixFactor * (eps2 + eps4*(nj+1)) * lambda;
      scalarDissipationJacobian(V.i, gamma, dissip_i, jac_i, gatherTke(iPoint, tkeVars));
      scalarDissipationJacobian(V.j, gamma, dissip_j, jac_j, gatherTke(jPoint, tkeVars));
    }
  }

public:
  /*!
   * \brief Default central (non-dissipative) flux: flux of the arithmetically averaged state.
   * \note Derived classes may hide this method to use a different central flux (static polymorphism).
   */
  template<class PrimVarType, class ConsVarType>
  FORCEINLINE VectorDbl<nVar> centralFlux(const Int&,
                                          const Int&,
                                          const CPair<PrimVarType>&,
                                          const PrimVarType& avgV,
                                          const ConsVarType& avgU,
                                          const VectorDbl<nDim>& normal,
                                          const CGeometry&,
                                          const CEulerVariable&) const {
    return inviscidProjFlux(avgV, avgU, normal);
  }

  /*!
   * \brief Implementation of the base centered flux.
   */
  void ComputeFlux(const Int iEdge,
                   const CConfig& config,
                   const CGeometry& geometry,
                   const CVariable& solution_,
                   const UpdateType updateType,
                   const Double updateMask,
                   CSysVector<su2double>& vector,
                   SparseMatrixType& matrix,
                   su2activevector* edgeMassFluxes) const final {

    /*--- Start preaccumulation, inputs are registered
     *    automatically in "gatherVariables". ---*/
    AD::StartPreacc();

    const bool implicit = (config.GetKind_TimeIntScheme() == EULER_IMPLICIT);
    const auto& solution = static_cast<const CEulerVariable&>(solution_);

    const auto iPoint = geometry.edges->GetNode(iEdge,0);
    const auto jPoint = geometry.edges->GetNode(iEdge,1);

    /*--- Geometric properties. ---*/

    const auto normal = gatherVariables<nDim>(iEdge, geometry.edges->GetNormal());
    const auto area = norm(normal);
    VectorDbl<nDim> unitNormal;
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      unitNormal(iDim) = normal(iDim) / area;
    }

    /*--- Primitive variables. ---*/

    CPair<CCompressiblePrimitives<nDim,nPrimVar> > V;
    V.i.all = gatherVariables<nPrimVar>(iPoint, solution.GetPrimitive());
    V.j.all = gatherVariables<nPrimVar>(jPoint, solution.GetPrimitive());

    CCompressiblePrimitives<nDim,nPrimVar> avgV;
    for (size_t iVar = 0; iVar < nPrimVar; ++iVar) {
      avgV.all(iVar) = 0.5 * (V.i.all(iVar) + V.j.all(iVar));
    }

    /*--- Compute conservative variables. ---*/

    CPair<CCompressibleConservatives<nDim> > U;
    U.i = compressibleConservatives(V.i);
    U.j = compressibleConservatives(V.j);

    auto avgU = compressibleConservatives(avgV);

    VectorDbl<nVar> diffU;
    for (size_t iVar = 0; iVar < nVar-1; ++iVar) {
      diffU(iVar) = U.i.all(iVar) - U.j.all(iVar);
    }
    diffU(nVar-1) = V.i.density()*V.i.enthalpy() - V.j.density()*V.j.enthalpy();

    /*--- Pointer on which to call the "compile-time virtual" methods. ---*/

    const auto derived = static_cast<const Derived*>(this);

    /*--- Inviscid fluxes and Jacobians. ---*/

    auto flux = derived->centralFlux(iPoint, jPoint, V, avgV, avgU, normal, geometry, solution);

    MatrixDbl<nVar> jac_i, jac_j;
    if (implicit) {
      /*--- With SST the total energy contains k, held fixed in the Jacobian. ---*/
      const Double tke_i = gatherTke(iPoint, tkeVars);
      const Double tke_j = gatherTke(jPoint, tkeVars);
      jac_i = inviscidProjJac(gamma, V.i.velocity(), U.i.energy(), normal, 0.5, tke_i);
      jac_j = inviscidProjJac(gamma, V.j.velocity(), U.j.energy(), normal, 0.5, tke_j);
    }

    /*--- Grid motion. ---*/

    Double projGridVel = 0.0;
    if (dynamicGrid) {
      const auto& gridVel = geometry.nodes->GetGridVel();
      projGridVel = 0.5*(dot(gatherVariables<nDim>(iPoint,gridVel), normal)+
                         dot(gatherVariables<nDim>(jPoint,gridVel), normal));

      for (size_t iVar = 0; iVar < nVar; ++iVar) {
        flux(iVar) -= projGridVel * avgU.all(iVar);
        if (implicit) {
          jac_i(iVar,iVar) -= 0.5 * projGridVel;
          jac_j(iVar,iVar) -= 0.5 * projGridVel;
        }
      }
    }

    const Double projVel = dot(avgV.velocity(), normal) - projGridVel;

    /*--- Finalize in derived class (static polymorphism). ---*/

    derived->finalizeFlux(flux, jac_i, jac_j, implicit, area, projVel, avgV, V,
                          diffU, iPoint, jPoint, geometry, solution, unitNormal);

    /*--- Add the contributions from the base class (static decorator). ---*/

    Base::viscousTerms(iEdge, iPoint, jPoint, avgV, V, solution_, geometry,
                       config, area, unitNormal, implicit, flux, jac_i, jac_j);

    /*--- Stop preaccumulation. ---*/

    stopPreacc(flux);

    /*--- Update the vector and system matrix. ---*/

    updateLinearSystem(iEdge, iPoint, jPoint, implicit, updateType,
                       updateMask, flux, jac_i, jac_j, vector, matrix);

    /*--- Store the mass flux (density-equation flux) for bounded-scalar transport. ---*/

    updateEdgeMassFlux(iEdge, flux(0), edgeMassFluxes);
  }
};

/*!
 * \class CJSTScheme
 * \ingroup ConvDiscr
 * \brief Classical JST scheme with scalar dissipation.
 */
template<class Decorator>
class CJSTScheme : public CCenteredBase<CJSTScheme<Decorator>,Decorator> {
private:
  using Base = CCenteredBase<CJSTScheme<Decorator>,Decorator>;
  using Base::nDim;
  using Base::nVar;
  using Base::gamma;
  using Base::fixFactor;
  using Base::stretchParam;
  using Base::tkeVars;
  const su2double kappa2;
  const su2double kappa4;

public:
  /*!
   * \brief Constructor, forward everything to base.
   */
  template<class... Ts>
  CJSTScheme(const CConfig& config, Ts&... args) : Base(config, args...),
    kappa2(config.GetKappa_2nd_Flow()),
    kappa4(config.GetKappa_4th_Flow()) {
  }

  /*!
   * \brief Updates flux and Jacobians with JST dissipation.
   * \note "Ts" is here just in case other schemes in the family need extra args.
   */
  template<class PrimVarType, class... Ts>
  FORCEINLINE void finalizeFlux(VectorDbl<nVar>& flux,
                                MatrixDbl<nVar>& jac_i,
                                MatrixDbl<nVar>& jac_j,
                                const bool implicit,
                                const Double& area,
                                const Double& projVel,
                                const PrimVarType& avgV,
                                const CPair<PrimVarType>& V,
                                const VectorDbl<nVar>& diffU,
                                const Int& iPoint,
                                const Int& jPoint,
                                const CGeometry& geometry,
                                const CEulerVariable& solution,
                                Ts&...) const {

    Base::addJSTDissipation(kappa2, kappa4, flux, jac_i, jac_j, implicit, area, projVel,
                            avgV, V, diffU, iPoint, jPoint, geometry, solution);
  }
};

/*!
 * \class CLD2Scheme
 * \ingroup ConvDiscr
 * \brief Low-Dissipation Low-Dispersion (LD2) second order scheme with scalar JST dissipation.
 * \note Löwe, Probst, Knopp, Kessler, AIAA J. 54(10), 2016, doi:10.2514/1.J054956.
 *       The central flux is the kinetic-energy preserving skew-symmetric form of Kok
 *       (JCP 228, 2009), Eqs. 11-13 of the reference, in which the face values of velocity
 *       and pressure are extrapolated with the (Green-Gauss or least-squares) gradients,
 *       Eqs. 14-15, while density and speed of sound are not (alpha_rho = alpha_c = 0).
 *       Ideal gas only (internal energy from c^2 / (gamma (gamma-1))).
 */
template<class Decorator>
class CLD2Scheme : public CCenteredBase<CLD2Scheme<Decorator>,Decorator> {
private:
  using Base = CCenteredBase<CLD2Scheme<Decorator>,Decorator>;
  using Base::nDim;
  using Base::nVar;
  using Base::gamma;
  const su2double kappa2;
  const su2double kappa4;
  const su2double alpha;

  /*!
   * \brief 1 for edges with both nodes on a periodic boundary, where the extrapolation is
   *        switched off (consistently with the incompressible implementation).
   */
  template<class T, size_t N>
  FORCEINLINE static Double periodicEdge(const simd::Array<T,N>& iPoint, const simd::Array<T,N>& jPoint,
                                         const CGeometry& geometry) {
    Double mask;
    for (size_t k=0; k<N; ++k) {
      mask[k] = geometry.nodes->GetPeriodicBoundary(iPoint[k]) && geometry.nodes->GetPeriodicBoundary(jPoint[k]);
    }
    return mask;
  }
  FORCEINLINE static Double periodicEdge(unsigned long iPoint, unsigned long jPoint, const CGeometry& geometry) {
    return geometry.nodes->GetPeriodicBoundary(iPoint) && geometry.nodes->GetPeriodicBoundary(jPoint);
  }

public:
  /*!
   * \brief Constructor, forward everything to base.
   */
  template<class... Ts>
  CLD2Scheme(const CConfig& config, Ts&... args) : Base(config, args...),
    kappa2(config.GetKappa_2nd_Flow()),
    kappa4(config.GetKappa_4th_Flow()),
    alpha(config.GetLD2_Coeff()) {
  }

  /*!
   * \brief Kok's skew-symmetric central flux with LD2 extrapolation of velocity and pressure.
   */
  template<class PrimVarType, class ConsVarType>
  FORCEINLINE VectorDbl<nVar> centralFlux(const Int& iPoint,
                                          const Int& jPoint,
                                          const CPair<PrimVarType>& V,
                                          const PrimVarType&,
                                          const ConsVarType&,
                                          const VectorDbl<nDim>& normal,
                                          const CGeometry& geometry,
                                          const CEulerVariable& solution) const {

    /*--- Distance vector, zeroed on periodic edges to switch off the extrapolation. ---*/

    auto d_ij = distanceVector<nDim>(iPoint, jPoint, geometry.nodes->GetCoord());
    const Double scale = alpha * (1 - periodicEdge(iPoint, jPoint, geometry));
    for (size_t iDim = 0; iDim < nDim; ++iDim) d_ij(iDim) *= scale;

    /*--- Gradients of velocity and pressure (primitive rows 1 to nDim+1). ---*/

    const auto& gradient = solution.GetGradient_Primitive();
    const auto grad_i = gatherVariables<nDim+1,nDim>(iPoint, gradient, 1);
    const auto grad_j = gatherVariables<nDim+1,nDim>(jPoint, gradient, 1);

    /*--- Left/right states, Eqs. 14-15: phi_L = phi_i + a grad_i.d_ij, phi_R = phi_j - a grad_j.d_ij. ---*/

    VectorDbl<nDim+1> qL, qR;  // velocity components, then pressure
    for (size_t iVar = 0; iVar < nDim+1; ++iVar) {
      Double proj_i = 0.0, proj_j = 0.0;
      for (size_t iDim = 0; iDim < nDim; ++iDim) {
        proj_i += grad_i(iVar,iDim) * d_ij(iDim);
        proj_j += grad_j(iVar,iDim) * d_ij(iDim);
      }
      qL(iVar) = V.i.all(iVar+1) + proj_i;
      qR(iVar) = V.j.all(iVar+1) - proj_j;
    }
    const Double& pL = qL(nDim);
    const Double& pR = qR(nDim);

    /*--- Kok's skew-symmetric flux, Eqs. 11-13. ---*/

    Double projVelL = 0.0, projVelR = 0.0, velLdotR = 0.0;
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      projVelL += qL(iDim) * normal(iDim);
      projVelR += qR(iDim) * normal(iDim);
      velLdotR += qL(iDim) * qR(iDim);
    }

    const Double mdot = 0.5 * (V.i.density()*projVelL + V.j.density()*projVelR);
    const Double intEnergy = V.i.speedSound() * V.j.speedSound() / (gamma*(gamma-1));
    /*--- SST: rho*E contains rho*k, convected by the mass flux (not extrapolated). ---*/
    const Double avgTke = 0.5 * (gatherTke(iPoint, this->tkeVars) + gatherTke(jPoint, this->tkeVars));

    VectorDbl<nVar> flux;
    flux(0) = mdot;
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      flux(iDim+1) = mdot * 0.5*(qL(iDim)+qR(iDim)) + 0.5*(pL+pR) * normal(iDim);
    }
    flux(nDim+1) = mdot * (0.5*velLdotR + intEnergy + avgTke) + 0.5*(projVelL*pR + projVelR*pL);

    return flux;
  }

  /*!
   * \brief Updates flux and Jacobians with scalar JST dissipation.
   */
  template<class PrimVarType, class... Ts>
  FORCEINLINE void finalizeFlux(VectorDbl<nVar>& flux,
                                MatrixDbl<nVar>& jac_i,
                                MatrixDbl<nVar>& jac_j,
                                const bool implicit,
                                const Double& area,
                                const Double& projVel,
                                const PrimVarType& avgV,
                                const CPair<PrimVarType>& V,
                                const VectorDbl<nVar>& diffU,
                                const Int& iPoint,
                                const Int& jPoint,
                                const CGeometry& geometry,
                                const CEulerVariable& solution,
                                Ts&...) const {

    Base::addJSTDissipation(kappa2, kappa4, flux, jac_i, jac_j, implicit, area, projVel,
                            avgV, V, diffU, iPoint, jPoint, geometry, solution);
  }
};

/*!
 * \class CKEEPScheme
 * \ingroup ConvDiscr
 * \brief Kinetic Energy and Entropy Preserving (KEEP) central scheme with optional scalar JST dissipation.
 * \note Kuya, Okumura, Sawada, JCP 494 (2023) 112521, doi:10.1016/j.jcp.2023.112521, Eq. 18.
 *       The fluxes of mass (C), momentum (M + G), kinetic energy (K), internal energy (I) and
 *       pressure diffusion (P) are built from arithmetic averages of the nodal primitives, so that
 *       the discrete fluxes reproduce the analytical relations Eqs. 9-11 (KE from mass and momentum,
 *       KE and IE convected by the same mass flux, pressure diffusion split into pressure work and
 *       pressure dilatation). With the vertex-based (median-dual) discretization of SU2 the fluxes
 *       are evaluated at edge midpoints, which is the configuration recommended in the reference.
 *       The scheme is non-dissipative; JST_SENSOR_COEFF = (0, 0) (the default for KEEP) gives the
 *       pure scheme, non-zero values add the scalar JST dissipation (e.g. shock capturing).
 *       With KEEP_DUCROS = YES, first order Roe dissipation, 1/2 |A_roe| (U_j - U_i), is added on
 *       the edges where the Ducros sensor (Ducros et al., JCP 152, 1999)
 *       phi = H(-div u) (div u)^2 / ((div u)^2 + |curl u|^2 + eps), maximum of the two nodes, exceeds
 *       KEEP_DUCROS_THRESHOLD (binary switch), as done with SLAU in Sec. 3.5 of the reference.
 *       The sensor acts in compression only, and eps = (0.01 a / h)^2 (a speed of sound, h edge length)
 *       keeps it off where div u and curl u are both negligible.
 *       Ideal gas only (internal energy p / (rho (gamma-1))).
 */
template<class Decorator>
class CKEEPScheme : public CCenteredBase<CKEEPScheme<Decorator>,Decorator> {
private:
  using Base = CCenteredBase<CKEEPScheme<Decorator>,Decorator>;
  using Base::nDim;
  using Base::nVar;
  using Base::gamma;
  const su2double kappa2;
  const su2double kappa4;
  const bool dissipation;
  const bool ducros;
  const passivedouble ducrosThreshold;
  const su2double entropyFix;

  /*--- Fraction of the acoustic scale a/h below which div u and curl u are treated as noise. ---*/
  static constexpr passivedouble ducrosEpsCoeff = 0.01;

  /*!
   * \brief Ducros sensor at a node from the velocity gradient (primitive rows 1 to nDim),
   *        active in compression only (div u < 0).
   * \param[in] eps - Regularization, (ducrosEpsCoeff a / h)^2 on the edge: phi -> 0 where both
   *            div u and curl u are small, e.g. irrotational nearly incompressible regions, in which
   *            the plain ratio is noise and makes the binary switch oscillate between iterations.
   */
  template<class IdxType>
  FORCEINLINE Double ducrosSensor(const IdxType& iPoint, const Double& eps, const CEulerVariable& solution) const {
    const auto grad = gatherVariables<nDim,nDim>(iPoint, solution.GetGradient_Primitive(), 1);

    Double div = 0.0;
    for (size_t iDim = 0; iDim < nDim; ++iDim) div += grad(iDim,iDim);

    Double omega2 = pow(grad(1,0) - grad(0,1), 2);
    if constexpr (nDim == 3) {
      omega2 += pow(grad(2,1) - grad(1,2), 2) + pow(grad(0,2) - grad(2,0), 2);
    }
    const Double div2 = pow(div, 2);
    const Double compression = div < 0.0;
    return compression * div2 / (div2 + omega2 + eps);
  }

  /*!
   * \brief Adds w * 1/2 |A_roe| (U_i - U_j) to the flux (w = 0/1 Ducros switch).
   */
  template<class PrimVarType>
  FORCEINLINE void addDucrosRoeDissipation(VectorDbl<nVar>& flux,
                                           MatrixDbl<nVar>& jac_i,
                                           MatrixDbl<nVar>& jac_j,
                                           const bool implicit,
                                           const Double& area,
                                           const Double& projVel,
                                           const PrimVarType& avgV,
                                           const CPair<PrimVarType>& V,
                                           const Int& iPoint,
                                           const Int& jPoint,
                                           const CGeometry& geometry,
                                           const CEulerVariable& solution,
                                           const VectorDbl<nDim>& unitNormal) const {

    /*--- Regularization from the acoustic scale of the edge, (c a / h)^2. ---*/
    const auto vector_ij = distanceVector<nDim>(iPoint, jPoint, geometry.nodes->GetCoord());
    const Double eps = pow(ducrosEpsCoeff * avgV.speedSound(), 2) / squaredNorm(vector_ij);

    const Double phi = fmax(ducrosSensor(iPoint, eps, solution), ducrosSensor(jPoint, eps, solution));
    const Double active = phi > ducrosThreshold;

    /*--- Skip the (expensive) Roe matrix when the switch is off in all SIMD lanes. ---*/
    bool any = false;
    for (size_t k = 0; k < Double::Size; ++k) any |= (active[k] > 0.0);
    if (!any) return;

    /*--- SST: H contains k, exclude it from the speed of sound. ---*/
    const Double tke_i = gatherTke(iPoint, this->tkeVars);
    const Double tke_j = gatherTke(jPoint, this->tkeVars);
    const auto roeAvg = roeAveragedVariables(gamma, V, unitNormal, tke_i, tke_j);

    /*--- Grid velocity (normal component), recovered from the projected velocity. ---*/
    const Double projGridVel = dot(avgV.velocity(), unitNormal) - projVel / area;
    const Double roeProjVel = roeAvg.projVel - projGridVel;

    VectorDbl<nVar> lambda;
    for (size_t iDim = 0; iDim < nDim; ++iDim) lambda(iDim) = roeProjVel;
    lambda(nDim) = roeProjVel + roeAvg.speedSound;
    lambda(nDim+1) = roeProjVel - roeAvg.speedSound;

    const Double lambdaMin = entropyFix * (abs(roeProjVel) + roeAvg.speedSound);
    for (size_t iVar = 0; iVar < nVar; ++iVar) lambda(iVar) = fmax(abs(lambda(iVar)), lambdaMin);

    const auto pMat = pMatrix(gamma, roeAvg.density, roeAvg.velocity,
                              roeAvg.projVel, roeAvg.speedSound, unitNormal, roeAvg.tke);
    const auto pMatInv = pMatrixInv(gamma, roeAvg.density, roeAvg.velocity,
                                    roeAvg.projVel, roeAvg.speedSound, unitNormal, roeAvg.tke);

    /*--- Conservative differences (the diffU of the base uses rho*H for energy). ---*/
    const auto U_i = compressibleConservatives(V.i);
    const auto U_j = compressibleConservatives(V.j);
    VectorDbl<nVar> deltaU;
    for (size_t iVar = 0; iVar < nVar; ++iVar) deltaU(iVar) = U_j.all(iVar) - U_i.all(iVar);

    /*--- SST: the jump of k in rho*E is not acoustic, advect it with the contact wave (as in Roe). ---*/
    const Double rhoDeltaTke = roeAvg.density * (tke_j - tke_i);
    deltaU(nVar-1) -= rhoDeltaTke;

    const Double scale = 0.5 * area * active;

    for (size_t iVar = 0; iVar < nVar; ++iVar) {
      for (size_t jVar = 0; jVar < nVar; ++jVar) {
        Double absA = 0.0;
        for (size_t kVar = 0; kVar < nVar; ++kVar) {
          absA += pMat(iVar,kVar) * lambda(kVar) * pMatInv(kVar,jVar);
        }
        const Double dDdU = scale * absA;
        flux(iVar) -= dDdU * deltaU(jVar);
        if (implicit) {
          jac_i(iVar,jVar) += dDdU;
          jac_j(iVar,jVar) -= dDdU;
        }
      }
    }
    flux(nVar-1) -= scale * lambda(0) * rhoDeltaTke;
  }

public:
  /*!
   * \brief Constructor, forward everything to base.
   */
  template<class... Ts>
  CKEEPScheme(const CConfig& config, Ts&... args) : Base(config, args...),
    kappa2(config.GetKappa_2nd_Flow()),
    kappa4(config.GetKappa_4th_Flow()),
    dissipation((config.GetKappa_2nd_Flow() > 0.0) || (config.GetKappa_4th_Flow() > 0.0)),
    ducros(config.GetKEEP_Ducros()),
    ducrosThreshold(SU2_TYPE::GetValue(config.GetKEEP_Ducros_Threshold())),
    entropyFix(config.GetEntropyFix_Coeff()) {
  }

  /*!
   * \brief KEEP central flux, Eq. 18 of the reference.
   */
  template<class PrimVarType, class ConsVarType>
  FORCEINLINE VectorDbl<nVar> centralFlux(const Int& iPoint,
                                          const Int& jPoint,
                                          const CPair<PrimVarType>& V,
                                          const PrimVarType&,
                                          const ConsVarType&,
                                          const VectorDbl<nDim>& normal,
                                          const CGeometry&,
                                          const CEulerVariable&) const {

    const Double projVel_i = dot(V.i.velocity(), normal);
    const Double projVel_j = dot(V.j.velocity(), normal);

    /*--- Mass flux C = <rho> <u.S>. ---*/
    const Double mdot = 0.25 * (V.i.density() + V.j.density()) * (projVel_i + projVel_j);

    /*--- Momentum M + G = C <u> + <p> S. ---*/
    VectorDbl<nVar> flux;
    flux(0) = mdot;
    const Double avgP = 0.5 * (V.i.pressure() + V.j.pressure());
    Double velIdotJ = 0.0;
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      flux(iDim+1) = mdot * 0.5*(V.i.velocity(iDim) + V.j.velocity(iDim)) + avgP * normal(iDim);
      velIdotJ += V.i.velocity(iDim) * V.j.velocity(iDim);
    }

    /*--- Energy: K = C (u_i.u_j)/2, I = C <p/rho>/(gamma-1), P = (u_i.S p_j + u_j.S p_i)/2. ---*/
    const Double kinEnergy = 0.5 * velIdotJ;
    const Double intEnergy = 0.5 * (V.i.pressure()/V.i.density() + V.j.pressure()/V.j.density()) / (gamma-1);
    const Double pressDiff = 0.5 * (projVel_i*V.j.pressure() + projVel_j*V.i.pressure());

    /*--- SST: rho*E contains rho*k, convected as C <k>. ---*/
    const Double avgTke = 0.5 * (gatherTke(iPoint, this->tkeVars) + gatherTke(jPoint, this->tkeVars));

    flux(nDim+1) = mdot * (kinEnergy + intEnergy + avgTke) + pressDiff;

    return flux;
  }

  /*!
   * \brief Optionally adds the scalar JST dissipation (inactive when both coefficients are zero)
   *        and the Ducros-switched Roe dissipation.
   */
  template<class PrimVarType, class... Ts>
  FORCEINLINE void finalizeFlux(VectorDbl<nVar>& flux,
                                MatrixDbl<nVar>& jac_i,
                                MatrixDbl<nVar>& jac_j,
                                const bool implicit,
                                const Double& area,
                                const Double& projVel,
                                const PrimVarType& avgV,
                                const CPair<PrimVarType>& V,
                                const VectorDbl<nVar>& diffU,
                                const Int& iPoint,
                                const Int& jPoint,
                                const CGeometry& geometry,
                                const CEulerVariable& solution,
                                const VectorDbl<nDim>& unitNormal,
                                Ts&...) const {
    if (dissipation) {
      Base::addJSTDissipation(kappa2, kappa4, flux, jac_i, jac_j, implicit, area, projVel,
                              avgV, V, diffU, iPoint, jPoint, geometry, solution);
    }
    if (ducros) {
      addDucrosRoeDissipation(flux, jac_i, jac_j, implicit, area, projVel, avgV, V,
                              iPoint, jPoint, geometry, solution, unitNormal);
    }
  }
};

/*!
 * \class CJSTmatScheme
 * \ingroup ConvDiscr
 * \brief JST scheme with matrix dissipation.
 */
template<class Decorator>
class CJSTmatScheme : public CCenteredBase<CJSTmatScheme<Decorator>,Decorator> {
private:
  using Base = CCenteredBase<CJSTmatScheme<Decorator>,Decorator>;
  using Base::nDim;
  using Base::nVar;
  using Base::gamma;
  using Base::fixFactor;
  using Base::tkeVars;
  const su2double kappa2;
  const su2double kappa4;
  const su2double entropyFix;

public:
  /*!
   * \brief Constructor, forward everything to base.
   */
  template<class... Ts>
  CJSTmatScheme(const CConfig& config, Ts&... args) : Base(config, args...),
    kappa2(config.GetKappa_2nd_Flow()),
    kappa4(config.GetKappa_4th_Flow()),
    entropyFix(config.GetEntropyFix_Coeff()) {
  }

  /*!
   * \brief Updates flux and Jacobians.
   * \note "Ts" is here just in case other schemes in the family need extra args.
   */
  template<class PrimVarType, class... Ts>
  FORCEINLINE void finalizeFlux(VectorDbl<nVar>& flux,
                                MatrixDbl<nVar>& jac_i,
                                MatrixDbl<nVar>& jac_j,
                                const bool implicit,
                                const Double& area,
                                const Double& projVel,
                                const PrimVarType& avgV,
                                const CPair<PrimVarType>& V,
                                const VectorDbl<nVar>& diffU,
                                const Int& iPoint,
                                const Int& jPoint,
                                const CGeometry& geometry,
                                const CEulerVariable& solution,
                                const VectorDbl<nDim>& unitNormal,
                                Ts&...) const {

    /*--- Compute scalar dissipation. ---*/

    const auto ni = Base::numNeighbor(iPoint, geometry);
    const auto nj = Base::numNeighbor(jPoint, geometry);
    const Double sc2 = 3 * (ni+nj) / (ni*nj);
    const Double sc4 = 0.25*pow(sc2, 2);

    const auto si = gatherVariables(iPoint, solution.GetSensor());
    const auto sj = gatherVariables(jPoint, solution.GetSensor());
    const Double eps2 = kappa2 * 0.5*(si+sj) * sc2;
    const Double eps4 = fmax(0.0, kappa4-eps2) * sc4;

    const auto lapl_i = gatherVariables<nVar>(iPoint, solution.GetUndivided_Laplacian());
    const auto lapl_j = gatherVariables<nVar>(jPoint, solution.GetUndivided_Laplacian());

    VectorDbl<nVar> scalarDissip;
    for (size_t iVar = 0; iVar < nVar; ++iVar) {
      scalarDissip(iVar) = eps2*diffU(iVar) - eps4*(lapl_i(iVar)-lapl_j(iVar));
    }

    const Double tke_i = gatherTke(iPoint, tkeVars);
    const Double tke_j = gatherTke(jPoint, tkeVars);
    const Double avgTke = 0.5 * (tke_i + tke_j);

    MatrixDbl<nVar> scalarJac;
    if (implicit) {
      scalarJac = Double(0.0);
      Double factor = fixFactor * (eps2 + 0.5*eps4*(ni+nj+2));
      scalarDissipationJacobian(avgV, gamma, factor, scalarJac, avgTke);
    }

    /*--- Compute matrix dissipation terms. ---*/

    const auto unitProjVel = dot(avgV.velocity(), unitNormal);

    /*--- With SST, the part of the rho*E dissipation due to the jump of k (2nd and 4th order) is not an
     * acoustic jump: remove it before the projection and add it back with the velocity eigenvalue. ---*/
    Double rhoDeltaTke = eps2 * avgV.density() * (tke_i - tke_j);
    if (tkeVars) {
      const auto lapK_i = gatherVariables(iPoint, solution.GetUndivided_Laplacian(), nVar);
      const auto lapK_j = gatherVariables(jPoint, solution.GetUndivided_Laplacian(), nVar);
      rhoDeltaTke -= eps4 * (lapK_i - lapK_j - avgTke * (lapl_i(0) - lapl_j(0)));
    }
    scalarDissip(nVar-1) -= rhoDeltaTke;

    auto pMat = pMatrix(gamma, avgV.density(), avgV.velocity(),
                        unitProjVel, avgV.speedSound(), unitNormal, avgTke);

    auto pMatInv = pMatrixInv(gamma, avgV.density(), avgV.velocity(),
                              unitProjVel, avgV.speedSound(), unitNormal, avgTke);

    /*--- Compute limited absolute eigenvalues (times area). ---*/

    VectorDbl<nVar> lambda;
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      lambda(iDim) = projVel;
    }
    lambda(nDim) = projVel + avgV.speedSound()*area;
    lambda(nDim+1) = projVel - avgV.speedSound()*area;

    const Double maxLambda = fmax(lambda(nDim), -lambda(nDim+1));

    for (size_t iVar = 0; iVar < nVar; ++iVar) {
      lambda(iVar) = fmax(abs(lambda(iVar)), entropyFix*maxLambda);
    }

    /*--- Update flux and Jacobians with scaled dissipation terms. ---*/

    for (size_t iVar = 0; iVar < nVar; ++iVar) {
      for (size_t jVar = 0; jVar < nVar; ++jVar) {
        /*--- Matrix scaling, P x |S * Lambda| x P^-1. ---*/

        Double scale = 0.0;
        for (size_t kVar = 0; kVar < nVar; ++kVar) {
          scale += pMat(iVar,kVar) * lambda(kVar) * pMatInv(kVar,jVar);
        }

        /*--- Update flux and Jacobians. ---*/

        flux(iVar) += scale * scalarDissip(jVar);

        if (implicit) {
          for (size_t kVar = 0; kVar < nVar; ++kVar) {
            jac_i(iVar,kVar) += scale * scalarJac(jVar,kVar);
            jac_j(iVar,kVar) -= scale * scalarJac(jVar,kVar);
          }
        }
      }
    }
    flux(nVar-1) += lambda(0) * rhoDeltaTke;
  }
};

/*!
 * \class CJSTkeScheme
 * \ingroup ConvDiscr
 * \brief JST scheme without 4th order dissipation.
 */
template<class Decorator>
class CJSTkeScheme : public CCenteredBase<CJSTkeScheme<Decorator>,Decorator> {
private:
  using Base = CCenteredBase<CJSTkeScheme<Decorator>,Decorator>;
  using Base::nDim;
  using Base::nVar;
  using Base::gamma;
  using Base::fixFactor;
  using Base::stretchParam;
  using Base::tkeVars;
  const su2double kappa2;

public:
  /*!
   * \brief Constructor, forward everything to base.
   */
  template<class... Ts>
  CJSTkeScheme(const CConfig& config, Ts&... args) : Base(config, args...),
    kappa2(config.GetKappa_2nd_Flow()) {
  }

  /*!
   * \brief Updates flux and Jacobians with 2nd order dissipation.
   * \note "Ts" is here just in case other schemes in the family need extra args.
   */
  template<class PrimVarType, class... Ts>
  FORCEINLINE void finalizeFlux(VectorDbl<nVar>& flux,
                                MatrixDbl<nVar>& jac_i,
                                MatrixDbl<nVar>& jac_j,
                                const bool implicit,
                                const Double& area,
                                const Double& projVel,
                                const PrimVarType& avgV,
                                const CPair<PrimVarType>& V,
                                const VectorDbl<nVar>& diffU,
                                const Int& iPoint,
                                const Int& jPoint,
                                const CGeometry& geometry,
                                const CEulerVariable& solution,
                                Ts&...) const {

    Double lambda = abs(projVel) + avgV.speedSound()*area;
    lambda = correctedSpectralRadius(iPoint, jPoint, lambda, stretchParam, solution);

    /*--- Compute dissipation coefficient. ---*/

    const auto ni = Base::numNeighbor(iPoint, geometry);
    const auto nj = Base::numNeighbor(jPoint, geometry);
    const Double sc2 = 3 * (ni+nj) / (ni*nj);

    const auto si = gatherVariables(iPoint, solution.GetSensor());
    const auto sj = gatherVariables(jPoint, solution.GetSensor());
    const Double dissip = kappa2 * 0.5*(si+sj) * sc2 * lambda;

    /*--- Update flux and Jacobians with dissipation term. ---*/

    for (size_t iVar = 0; iVar < nVar; ++iVar) {
      flux(iVar) += dissip * diffU(iVar);
    }

    if (implicit) {
      scalarDissipationJacobian(V.i, gamma, fixFactor*dissip, jac_i, gatherTke(iPoint, tkeVars));
      scalarDissipationJacobian(V.j, gamma, -fixFactor*dissip, jac_j, gatherTke(jPoint, tkeVars));
    }
  }
};

/*!
 * \class CLaxScheme
 * \ingroup ConvDiscr
 * \brief Lax–Friedrichs 1st order scheme.
 */
template<class Decorator>
class CLaxScheme : public CCenteredBase<CLaxScheme<Decorator>,Decorator> {
private:
  using Base = CCenteredBase<CLaxScheme<Decorator>,Decorator>;
  using Base::nDim;
  using Base::nVar;
  using Base::gamma;
  using Base::fixFactor;
  using Base::stretchParam;
  using Base::tkeVars;
  const su2double kappa0;

public:
  /*!
   * \brief Constructor, forward everything to base.
   */
  template<class... Ts>
  CLaxScheme(const CConfig& config, Ts&... args) : Base(config, args...),
    kappa0(config.GetKappa_1st_Flow()) {
  }

  /*!
   * \brief Updates flux and Jacobians with 1st order scalar dissipation.
   * \note "Ts" is here just in case other schemes in the family need extra args.
   */
  template<class PrimVarType, class... Ts>
  FORCEINLINE void finalizeFlux(VectorDbl<nVar>& flux,
                                MatrixDbl<nVar>& jac_i,
                                MatrixDbl<nVar>& jac_j,
                                const bool implicit,
                                const Double& area,
                                const Double& projVel,
                                const PrimVarType& avgV,
                                const CPair<PrimVarType>& V,
                                const VectorDbl<nVar>& diffU,
                                const Int& iPoint,
                                const Int& jPoint,
                                const CGeometry& geometry,
                                const CEulerVariable& solution,
                                Ts&...) const {

    Double lambda = abs(projVel) + avgV.speedSound()*area;
    lambda = correctedSpectralRadius(iPoint, jPoint, lambda, stretchParam, solution);

    /*--- Compute dissipation coefficient. ---*/

    const auto ni = Base::numNeighbor(iPoint, geometry);
    const auto nj = Base::numNeighbor(jPoint, geometry);
    const Double dissip = kappa0 * nDim * (ni+nj) / (ni*nj) * lambda;

    /*--- Update flux and Jacobians with dissipation term. ---*/

    for (size_t iVar = 0; iVar < nVar; ++iVar) {
      flux(iVar) += dissip * diffU(iVar);
    }

    if (implicit) {
      scalarDissipationJacobian(V.i, gamma, fixFactor*dissip, jac_i, gatherTke(iPoint, tkeVars));
      scalarDissipationJacobian(V.j, gamma, -fixFactor*dissip, jac_j, gatherTke(jPoint, tkeVars));
    }
  }
};
