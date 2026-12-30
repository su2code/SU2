/*!
 * \file species_edge_flux.hpp
 * \brief Species transport as a third-layer scalar flux, see numerics/scalar/scalar_edge_flux.hpp.
 * \author P. Gomes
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

#include "../scalar/scalar_edge_flux.hpp"

/*!
 * \class CScalarFluxSpeciesBase
 * \ingroup ViscDiscr
 * \brief Convection and diffusion of a mass fraction, conservative with a diagonal,
 *        i/j-symmetric diffusion matrix. Unlike SA/SST/LM, the equation count is only known at
 *        runtime (one per transported species), so this is the framework's first Dynamic-nVar
 *        model: nEqn is passed to the base explicitly, and coefficients() loops to it rather than
 *        to a compile-time nVar.
 * \note This carries no finalizeFlux of its own: the inherited CUpwScalarFlux one is exactly
 *       flux(iVar) = a0*rho_i*Y_i(iVar) + a1*rho_j*Y_j(iVar), Conservative weighting by density,
 *       which is the model's whole convective term.
 * \note It takes the most derived class as a parameter so that the flamelet model, which adds a
 *       preferential diffusion term to the same coefficients, is a sibling rather than a copy.
 */
template <class Double, class Derived, class FlowIndices, int nDim, size_t nVar>
class CScalarFluxSpeciesBase : public CUpwScalarBase<Double, Derived, FlowIndices, nDim, nVar> {
 public:
  static constexpr bool Conservative = true;
  static constexpr bool DiagonalDiffusion = true;

  using Base = CUpwScalarBase<Double, Derived, FlowIndices, nDim, nVar>;
  using Int = typename Base::Int;

  explicit CScalarFluxSpeciesBase(const CConfig& config)
      : Base(config, config.GetnSpecies()),
        turbulence(config.GetKind_Turb_Model() != TURB_MODEL::NONE),
        correctionVelocity(config.GetKind_FluidModel() == FLUID_CANTERA && config.GetCantera_Correction_Velocity()),
        Sc_t(config.GetSchmidt_Number_Turbulent()) {}

  /*!
   * \brief Correction velocity of the diffusion fluxes of the transported species.
   * \note With u_c = sum_l rho*D_l grad(Y_l) / rho over all species and Y_N = 1 - sum Y_k, the species
   *       k gets the convective flux Y_k*rho*u_c, so that the diffusive fluxes sum to zero. The turbulent
   *       part is the same for all species and cancels. The mass fraction of the face is frozen in the Jacobian.
   */
  template <class VariableType>
  FORCEINLINE void diffusionCorrection(const ScalarFluxOptions& opt, Int iPoint, const EdgeSide<VariableType>& side_i,
                                       Int jPoint, const EdgeSide<VariableType>& side_j, const CPair<Double>& rho,
                                       const Vector<Double, Base::Size>& projGrad, const Double& proj_on_w_i,
                                       const Double& proj_on_w_j, EdgeResidual<Double, nVar>& res) const {
    if (!correctionVelocity) return;

    const size_t nEqn = this->nEqn;
    /*--- The return type must be explicit, with AD types the expression would refer to the local variables. ---*/
    auto faceDiffusivity = [&](size_t iVar) -> Double {
      const Double D_i = gatherVariables(iPoint, side_i.scalarNodes.GetDiffusivity(), iVar);
      const Double D_j = gatherVariables(jPoint, side_j.scalarNodes.GetDiffusivity(), iVar);
      return 0.5 * (rho.i * D_i + rho.j * D_j);
    };

    /*--- Difference of each species to the remainder, and the face mass flux of the correction. ---*/
    const Double D_last = faceDiffusivity(nEqn);
    Vector<Double, Base::Size> c;
    Double massFlux = 0.0;
    for (size_t iVar = 0; iVar < nEqn; ++iVar) {
      c(iVar) = faceDiffusivity(iVar) - D_last;
      massFlux += c(iVar) * projGrad(iVar);
    }

    for (size_t iVar = 0; iVar < nEqn; ++iVar) {
      const Double Y_i = gatherVariables(iPoint, side_i.scalarNodes.GetSolution(), iVar);
      const Double Y_j = gatherVariables(jPoint, side_j.scalarNodes.GetSolution(), iVar);
      const Double Y_face = 0.5 * (Y_i + Y_j);

      const Double flux = Y_face * massFlux;
      res.flux_i(iVar) += flux;
      if (!opt.oneSided) res.flux_j(iVar) -= flux;

      if (opt.implicit) {
        for (size_t jVar = 0; jVar < nEqn; ++jVar) {
          const Double coeff = Y_face * c(jVar);
          res.jac_ii(iVar, jVar) -= coeff * proj_on_w_i;
          if (!opt.oneSided) {
            res.jac_ij(iVar, jVar) += coeff * proj_on_w_j;
            res.jac_ji(iVar, jVar) += coeff * proj_on_w_i;
            res.jac_jj(iVar, jVar) -= coeff * proj_on_w_j;
          }
        }
      }
    }
  }

  /*!
   * \brief Diffusion coefficients, an i/j average of (rho * mass diffusivity) per species, plus a
   *        turbulent (mu_t/Sc_t) contribution shared by every species, when a turbulence model is
   *        active; identical for both edge sides.
   */
  template <class VariableType>
  FORCEINLINE CPair<Vector<Double, Base::Size>> coefficients(const FlowIndices& idx, Int iPoint,
                                                             const EdgeSide<VariableType>& side_i, Int jPoint,
                                                             const EdgeSide<VariableType>& side_j,
                                                             const CPair<Double>& rho) const {
    const Double diffTurb = turbulentDiffusivity(idx, iPoint, side_i, jPoint, side_j);

    Vector<Double, Base::Size> D;
    for (size_t iVar = 0; iVar < this->nEqn; ++iVar) {
      const Double D_lam_i = gatherVariables(iPoint, side_i.scalarNodes.GetDiffusivity(), iVar);
      const Double D_lam_j = gatherVariables(jPoint, side_j.scalarNodes.GetDiffusivity(), iVar);
      D(iVar) = 0.5 * (rho.i * D_lam_i + rho.j * D_lam_j) + diffTurb;
    }
    return {D, D};
  }

 protected:
  /*!
   * \brief Turbulent contribution to the diffusivity, shared by every species and, in the
   *        flamelet model, by the preferential diffusion terms.
   */
  template <class VariableType>
  FORCEINLINE Double turbulentDiffusivity(const FlowIndices& idx, Int iPoint, const EdgeSide<VariableType>& side_i,
                                          Int jPoint, const EdgeSide<VariableType>& side_j) const {
    if (!turbulence) return Double(0.0);

    const Double muT_i = gatherVariables(iPoint, side_i.flowNodes->GetPrimitive(), idx.EddyViscosity());
    const Double muT_j = gatherVariables(jPoint, side_j.flowNodes->GetPrimitive(), idx.EddyViscosity());
    return 0.5 * (muT_i / Sc_t + muT_j / Sc_t);
  }

 private:
  const bool turbulence;
  const bool correctionVelocity;
  const su2double Sc_t;
};

/*!
 * \class CScalarFlux_Species
 * \ingroup ViscDiscr
 * \brief Convection and diffusion of the species transport model.
 */
template <class Double, class FlowIndices, int nDim, size_t nVar = Dynamic>
class CScalarFlux_Species final
    : public CScalarFluxSpeciesBase<Double, CScalarFlux_Species<Double, FlowIndices, nDim, nVar>, FlowIndices, nDim,
                                    nVar> {
 public:
  using Base = CScalarFluxSpeciesBase<Double, CScalarFlux_Species, FlowIndices, nDim, nVar>;
  using Base::Base;
};
