// Two-component (H2O/CO2) compositional two-phase flow kernel.
//
// Co-authored-by: Claude Opus 5 <noreply@anthropic.com> and abarua_ce
#ifndef MPHASE_CO2_H
#define MPHASE_CO2_H
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <valarray>
#include "CompKernel.h"
#include "ModelFactory.h"
#include "ArgumentsDict.h"
#include "pyarray.h"
#include "../pskRelations.h"
// Compositional CO2-brine EOS + analytic (p,z) flash (P3).  Standalone headers
// in global namespace ::m_comp_co2 (distinct from proteus::m_comp_co2 below);
// call sites use the fully-qualified ::m_comp_co2::flash:: form.
#include "co2_brine_flash.h"
#define nnz nSpace

namespace py = pybind11;
#define POWER_SMOOTHNESS_INDICATOR 2
#define IS_BETAij_ONE              0
#define GLOBAL_FCT                 0
namespace proteus
{
enum class STABILIZATION : int {
  Galerkin         = 0,
  EV_Stab          = 1,
  EntropyViscosity = 2,
  Implicit_FCT     = 3
};

namespace m_comp_co2
{
//cek todo: revisit entry for mass transport form
// Power entropy //
inline double ENTROPY(const double &phi, const double &phiL, const double &phiR)
{
  return 1. / 2. * std::pow(fabs(phi), 2.);
}
inline double DENTROPY(const double &phi, const double &phiL, const double &phiR)
{
  return fabs(phi) * (phi >= 0 ? 1 : -1);
}
// Log entropy // for level set from 0 to 1
inline double ENTROPY_LOG(const double &phi, const double &phiL, const double &phiR)
{
  return std::log(fabs((phi - phiL) * (phiR - phi)) + 1E-14);
}
inline double DENTROPY_LOG(const double &phi, const double &phiL, const double &phiR)
{
  return (phiL + phiR - 2 * phi) * ((phi - phiL) * (phiR - phi) >= 0 ? 1 : -1) / (fabs((phi - phiL) * (phiR - phi)) + 1E-14);
}
} // namespace m_comp_co2
} // namespace proteus
namespace proteus
{
namespace m_comp_co2
{
class M_comp_co2_base {
  //The base class defining the interface
public:
  virtual ~M_comp_co2_base() { double anb_seepage_flux = 1e-16; }
  virtual void calculateResidual(arguments_dict &args)                   = 0;
  virtual void calculateJacobian(arguments_dict &args)                   = 0;
  virtual void invert(arguments_dict &args)                              = 0;
  virtual void FCTStep(arguments_dict &args)                             = 0;
  virtual void kth_FCT_step(arguments_dict &args)                        = 0;
  virtual void calculateResidual_entropy_viscosity(arguments_dict &args) = 0;
  virtual void calculateMassMatrix(arguments_dict &args)                 = 0;
  virtual void dissolutionFlash(arguments_dict &args)                    = 0;
  virtual void calculateFlashFields(arguments_dict &args)                = 0;
};

template <class CompKernelType, int nSpace, int nQuadraturePoints_element, int nDOF_mesh_trial_element, int nDOF_trial_element, int nDOF_test_element, int nQuadraturePoints_elementBoundary>
class M_comp_co2 : public M_comp_co2_base {
public:
  const int      nDOF_test_X_trial_element;
  CompKernelType ck;
  std::vector<double> rho_dof_member;
  std::vector<double> rho_n_phi_dof_member;
  int PSK_TYPE_member = 0;
  // Compositional (p,z) state for the flash.  Isothermal / fixed-salinity per
  // solve.  T_C_member is now wired through argsDict["T_C"] and set (like
  // PSK_TYPE_member) at every top-level entry point from Coefficients.T_C, so
  // temperature can be changed from the input deck without recompiling.  The
  // 20.0 default is only the pre-first-entry fallback.  m_NaCl is still fixed
  // (SP2005 salting-out is TODO); wire it the same way if salinity is needed.
  double T_C_member    = 20.0;   // temperature [degC] (default; overwritten from argsDict["T_C"])
  double m_NaCl_member = 0.0;    // salinity [mol/kg] (SP2005 salting-out is TODO)
  bool immiscible_member = false;
  // Per-rock closure output: min / max over the rocks at each node of S_r,
  // from the last residual evaluation (Newton's last one is at the converged
  // state); NaN at one-rock nodes.  Copied out by calculateFlashFields.
  std::vector<double> Sg_rock_min_member, Sg_rock_max_member;
  M_comp_co2() : nDOF_test_X_trial_element(nDOF_test_element * nDOF_trial_element), ck() { }
  //
  // Closure functions vgm_/bc_*_from_Se expect wetting effective saturation
  //   S_e = (S_w - S_wr)/(1 - S_wr) = (1 - u_n - S_wr)/(1 - S_wr).
  // dS_e/du_n = -1/(1 - S_wr) (negative); the sign flip propagates through
  // every chain rule (k_rw, theta_w, p_c) when caller uses dSe_du_n.
  inline void evaluateCoefficients_from_Se(const proteus_csr_index_t rowptr[nSpace], const proteus_csr_index_t colind[nnz],
                                           const double rho0, const double rho_transport, const double beta,
                                           const double gravity[nSpace],
                                           const double alpha, const double n_vg,
                                           const double thetaR, const double thetaSR,
                                           const double KWs[nnz],
                                           const double &u_w, const double &u_n,
                                           double &m, double &dm_du_w, double &dm_du_n,
                                           double f[nSpace], double df_du_w[nSpace], double df_du_n[nSpace],
                                           double a[nnz], double da_du_w[nnz], double da_du_n[nnz],
                                           double as[nnz],
                                           double &kr, double &dkr_du_w, double &dkr_du_n,
                                           double &thetaW_out)
  {
    const double phi      = thetaR + thetaSR;                    // == thetaS
    const double S_wr     = thetaR / phi;                        // residual S_w
    const double one_m_Sr = 1.0 - S_wr;                          // = thetaSR/phi
    // Se in wetting form, expressed in terms of u_n = S_n.
    const double Se_raw   = (1.0 - u_n - S_wr) / one_m_Sr;
    // at the clips Se is held constant, so dSe/du_n=0.
    // Without this, the closure's DthetaW_DSe (returned regardless of
    // clipping) gets multiplied by +-1/(1-S_wr) and produces a non-zero (0,1)
    // mass Jacobian entry in the infeasible-u_n region, which tricks Newton
    // into overshooting further past saturation/residual.
    double Se, dSe_du_n;
    if (Se_raw <= 0.0)      { Se = 0.0;     dSe_du_n = 0.0; }
    else if (Se_raw >= 1.0) { Se = 1.0;     dSe_du_n = 0.0; }
    else                    { Se = Se_raw;  dSe_du_n = -1.0 / one_m_Sr; }

    double thetaW, DthetaW_DSe, KWr, DKWr_DSe;
    if (PSK_TYPE_member == 1) {
      proteus::m_comp_co2::psk::bc_wetting_from_Se(
          Se, alpha, n_vg, thetaR, thetaSR,
          thetaW, DthetaW_DSe, KWr, DKWr_DSe);
    } else {
      proteus::m_comp_co2::psk::vgm_wetting_from_Se(
          Se, alpha, n_vg, thetaR, thetaSR,
          thetaW, DthetaW_DSe, KWr, DKWr_DSe);
    }
    thetaW_out = thetaW;
    // Density: rho_w(p_w) = rho_transport * exp(beta * p_w); beta in 1/Pa.
    const double rhom  = rho_transport * exp(beta * u_w);
    const double drhom = beta * rhom;
    // component-0 (H2O) accumulation, compositional (p,z) form:
    //   m_0 = phi * N * (1 - z),   N = rho_g*S_g + rho_a*(1-S_g)
    // u_w = p [Pa], u_n = z [-].  Flash gives S_g, rho_a, rho_g + (p,z) derivs.
    // NOTE (P3c complete): the phase-based flux coeffs (f, kr) computed below are
    // NO LONGER used for the H2O residual -- calculateResidual assembles the
    // compositional flux F_0 directly.  `a` (and rhom/thetaW) is retained only
    // for the water-phase Darcy velocity projection (q_velocity) + diagnostics.
    {
      const double p_cl = fmax(u_w, 1.0e2);
      ::m_comp_co2::flash::FlashState fs =
          ::m_comp_co2::flash::flashPZ(p_cl, u_n, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
      const double Sa    = 1.0 - fs.S_g;
      const double N     = fs.rho_g*fs.S_g + fs.rho_a*Sa;
      const double dN_dp = fs.drho_g_dp*fs.S_g + fs.rho_g*fs.dS_g_dp
                         + fs.drho_a_dp*Sa     - fs.rho_a*fs.dS_g_dp;
      const double dN_dz = fs.drho_g_dz*fs.S_g + fs.rho_g*fs.dS_g_dz
                         + fs.drho_a_dz*Sa     - fs.rho_a*fs.dS_g_dz;
      m       = phi * N * (1.0 - u_n);
      dm_du_w = phi * (1.0 - u_n) * dN_dp;
      dm_du_n = phi * ((1.0 - u_n) * dN_dz - N);
    }
    // Chain-rule factor for k_rw and downstream Se-derivatives.
    const double DKWr_Du_n = DKWr_DSe * dSe_du_n;
    for (int I = 0; I < nSpace; I++) {
      f[I]       = 0.0;
      df_du_w[I] = 0.0;
      df_du_n[I] = 0.0;
      for(proteus_csr_index_t ii=rowptr[I]; ii < rowptr[I + 1]; ii++) {
        // Diffusion tensor a_w = rho_w * k_rw * (K/mu_w).
        a[ii]       = rhom * KWr * KWs[ii];
        da_du_w[ii] = drhom * KWr * KWs[ii];
        da_du_n[ii] = rhom * DKWr_Du_n * KWs[ii];
        // Gravity flux f_w = rho_w^2 * k_rw * (K/mu_w) * g  (pressure form;
        // no /rho0 factor).
        f[I] += rhom * rhom * KWr * KWs[ii] * gravity[colind[ii]];
        df_du_w[I] += 2.0 * drhom * rhom * KWr * KWs[ii] * gravity[colind[ii]];
        df_du_n[I] += rhom * rhom * DKWr_Du_n * KWs[ii] * gravity[colind[ii]];
        as[ii] = rhom * KWs[ii];
        kr        = KWr;
        dkr_du_w  = 0.0;            // k_rw depends on S_w (= 1-u_n) only
        dkr_du_n  = DKWr_Du_n;
      }
    }
  }

  // ---------------------------------------------------------------------------
  // Two-component closure at one vertex for ONE rock -- the compositional
  // analog of evaluateCoefficients_from_Se, used by the STAB=2 edge loop for
  // the current iterate and for the old time level (whose p-derivatives are
  // not used).  Flash + PSK + the molar mobilities of BOTH components, all
  // with analytic d/d{p,z}:
  //   S   = this rock's gas saturation: the flash S_g, or the per-rock closure's
  //         S_r at a multi-rock node (rock_S = true).
  //   Se  = (1 - S - S_wr)/(1 - S_wr), clipped to [0,1] with zero derivative.
  //   k_rn (S_gr trapping via Se_trap), k_rw, p_c from PSK_TYPE_member; with
  //   ve = true the slab-averaged k_rn, k_rw, p_c of the closure cache replace them.
  //   CO2: lam_g = cg*rho_g*Y*k_rn,      lam_a = rho_a*X*k_rw
  //   H2O: lwg   = cg*rho_g*(1-Y)*k_rn,  lwa   = rho_a*(1-X)*k_rw
  //   cg = krn_end/mu_n;  rgm, ram = gas / aqueous mass densities (gravity).
  // Positivity as z -> 0 needs no gate: the flash is exact in undersaturated
  // brine (X = z, S_g = 0, so k_rn = 0) and returns X = 0 for z <= 0, so
  // lam_g = lam_a = 0 and no CO2 leaves a node with z <= 0.
  struct NodeClosure {
    double S_g, dS_g_dp, dS_g_dz;
    double pc, dpc_dp, dpc_dz;
    double rgm, drgm_dp, drgm_dz;
    double ram, dram_dp, dram_dz;
    double lam_g, dlam_g_dp, dlam_g_dz;   // CO2 in the gas phase
    double lam_a, dlam_a_dp, dlam_a_dz;   // CO2 in the aqueous phase
    double lwg, dlwg_dp, dlwg_dz;         // H2O in the gas phase
    double lwa, dlwa_dp, dlwa_dz;         // H2O in the aqueous phase
    // Aqueous diffusion (Dm): nodal X and this rock's phi S_a rho_a.
    double X, dX_dp, dX_dz;
    double phiSa_rho_a, dphiSa_rho_a_dp, dphiSa_rho_a_dz;
    // Gas diffusion (Dm_g): this rock's phi S_g rho_g (Y is below).
    double phiSg_rho_g, dphiSg_rho_g_dp, dphiSg_rho_g_dz;
    // Factors of the mobilities, for the general MCL raw flux (fct_mcl = 2):
    //   lam_g = mg kn Y, lwg = mg kn (1-Y), lam_a = ma kw X, lwa = ma kw (1-X),
    //   mg = cg rho_g, ma = rho_a (rho/mu; mu_w is in K), kn, kw relative
    //   permeabilities (the VE slab values with ve), Y gas CO2 fraction.
    double mg, dmg_dp, dmg_dz, ma, dma_dp, dma_dz;
    double kn, dkn_dp, dkn_dz, kw, dkw_dp, dkw_dz;
    double Y, dY_dp, dY_dz;
  };

  inline NodeClosure evaluateNodeClosure(const double alpha, const double n_vg,
                                         const double thetaR, const double thetaSR,
                                         const double bc_Se_min, const double Se_trap,
                                         const double cg,
                                         const double p, const double z,
                                         const bool rock_S, const double S_r,
                                         const double dS_r_dp, const double dS_r_dz,
                                         const bool ve,
                                         const double kn_ve, const double kn_ve_dp, const double kn_ve_dz,
                                         const double kw_ve, const double kw_ve_dp, const double kw_ve_dz,
                                         const double pc_ve, const double pc_ve_dp, const double pc_ve_dz)
  {
    NodeClosure c;
    const double phi      = thetaR + thetaSR;
    const double S_wr     = thetaR / phi;
    const double one_m_Sr = 1.0 - S_wr;
    const double dMm      = ::m_comp_co2::eos::M_CO2_KG - ::m_comp_co2::eos::M_H2O_KG;
    ::m_comp_co2::flash::FlashState f =
        ::m_comp_co2::flash::flashPZ(fmax(p, 1.0e2), z, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
    c.S_g     = rock_S ? S_r     : f.S_g;
    c.dS_g_dp = rock_S ? dS_r_dp : f.dS_g_dp;
    c.dS_g_dz = rock_S ? dS_r_dz : f.dS_g_dz;
    const double Se_raw = (1.0 - c.S_g - S_wr) / one_m_Sr;
    double Se, dSe_dp, dSe_dz;
    if (Se_raw <= 0.0)      { Se = 0.0; dSe_dp = 0.0; dSe_dz = 0.0; }
    else if (Se_raw >= 1.0) { Se = 1.0; dSe_dp = 0.0; dSe_dz = 0.0; }
    else { Se = Se_raw; dSe_dp = -c.dS_g_dp/one_m_Sr; dSe_dz = -c.dS_g_dz/one_m_Sr; }
    double krn=0,dkrn=0,krw=0,dkrw=0,thW=0,DthW=0,pc=0,dpc_dSe=0,d2pc=0;
    if (PSK_TYPE_member == 1) {
      proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se, alpha, n_vg, krn, dkrn, Se_trap);
      proteus::m_comp_co2::psk::bc_wetting_from_Se(Se, alpha, n_vg, thetaR, thetaSR, thW, DthW, krw, dkrw);
      proteus::m_comp_co2::psk::bc_pc_from_Se(Se, alpha, n_vg, bc_Se_min, pc, dpc_dSe, d2pc);
    } else {
      proteus::m_comp_co2::psk::vgm_kr_nonwetting_from_Se(Se, alpha, n_vg, krn, dkrn, Se_trap);
      proteus::m_comp_co2::psk::vgm_wetting_from_Se(Se, alpha, n_vg, thetaR, thetaSR, thW, DthW, krw, dkrw);
      proteus::m_comp_co2::psk::vgm_pc_from_Se(Se, alpha, n_vg, pc, dpc_dSe, d2pc);
    }
    double kn = krn, kn_p = dkrn*dSe_dp, kn_z = dkrn*dSe_dz;
    double kw = krw, kw_p = dkrw*dSe_dp, kw_z = dkrw*dSe_dz;
    c.pc = pc;  c.dpc_dp = dpc_dSe*dSe_dp;  c.dpc_dz = dpc_dSe*dSe_dz;
    if (ve) {
      kn = kn_ve;  kn_p = kn_ve_dp;  kn_z = kn_ve_dz;
      kw = kw_ve;  kw_p = kw_ve_dp;  kw_z = kw_ve_dz;
      c.pc = pc_ve;  c.dpc_dp = pc_ve_dp;  c.dpc_dz = pc_ve_dz;
    }
    const double Mg = f.Y*::m_comp_co2::eos::M_CO2_KG + (1.0-f.Y)*::m_comp_co2::eos::M_H2O_KG;
    const double Ma = f.X*::m_comp_co2::eos::M_CO2_KG + (1.0-f.X)*::m_comp_co2::eos::M_H2O_KG;
    c.rgm = f.rho_g*Mg;  c.drgm_dp = f.drho_g_dp*Mg + f.rho_g*f.dY_dp*dMm;  c.drgm_dz = f.rho_g*f.dY_dz*dMm;
    c.ram = f.rho_a*Ma;  c.dram_dp = f.drho_a_dp*Ma + f.rho_a*f.dX_dp*dMm;  c.dram_dz = f.drho_a_dz*Ma + f.rho_a*f.dX_dz*dMm;
    // CO2 (weights Y, X)
    c.lam_g     = cg*f.rho_g*f.Y*kn;
    c.dlam_g_dp = cg*(f.drho_g_dp*f.Y*kn + f.rho_g*f.dY_dp*kn + f.rho_g*f.Y*kn_p);
    c.dlam_g_dz = cg*(                     f.rho_g*f.dY_dz*kn + f.rho_g*f.Y*kn_z);
    c.lam_a     = f.rho_a*f.X*kw;
    c.dlam_a_dp = f.drho_a_dp*f.X*kw + f.rho_a*f.dX_dp*kw + f.rho_a*f.X*kw_p;
    c.dlam_a_dz = f.drho_a_dz*f.X*kw + f.rho_a*f.dX_dz*kw + f.rho_a*f.X*kw_z;
    // H2O (weights 1-Y, 1-X)
    const double yw = 1.0-f.Y, dyw_dp = -f.dY_dp, dyw_dz = -f.dY_dz;
    const double xw = 1.0-f.X, dxw_dp = -f.dX_dp, dxw_dz = -f.dX_dz;
    c.lwg     = cg*f.rho_g*yw*kn;
    c.dlwg_dp = cg*(f.drho_g_dp*yw*kn + f.rho_g*dyw_dp*kn + f.rho_g*yw*kn_p);
    c.dlwg_dz = cg*(                    f.rho_g*dyw_dz*kn + f.rho_g*yw*kn_z);
    c.lwa     = f.rho_a*xw*kw;
    c.dlwa_dp = f.drho_a_dp*xw*kw + f.rho_a*dxw_dp*kw + f.rho_a*xw*kw_p;
    c.dlwa_dz = f.drho_a_dz*xw*kw + f.rho_a*dxw_dz*kw + f.rho_a*xw*kw_z;
    // Aqueous diffusion: X from the nodal flash, S_a = 1 - S (this rock's S),
    // floored at 0 (a guard: the capped branch of the per-rock closure keeps
    // S <= 1 since 12-04, but a negative phi S_a rho_a would be a negative
    // diffusion weight).
    c.X = f.X;  c.dX_dp = f.dX_dp;  c.dX_dz = f.dX_dz;
    c.mg = cg*f.rho_g;  c.dmg_dp = cg*f.drho_g_dp;  c.dmg_dz = 0.0;   // as in dlam_g_dz
    c.ma = f.rho_a;     c.dma_dp = f.drho_a_dp;     c.dma_dz = f.drho_a_dz;
    c.kn = kn;  c.dkn_dp = kn_p;  c.dkn_dz = kn_z;
    c.kw = kw;  c.dkw_dp = kw_p;  c.dkw_dz = kw_z;
    c.Y  = f.Y; c.dY_dp  = f.dY_dp; c.dY_dz = f.dY_dz;
    const double Sa = 1.0 - c.S_g;
    if (Sa > 0.0) {
      c.phiSa_rho_a     = phi * Sa * f.rho_a;
      c.dphiSa_rho_a_dp = phi * (Sa * f.drho_a_dp - c.dS_g_dp * f.rho_a);
      c.dphiSa_rho_a_dz = phi * (Sa * f.drho_a_dz - c.dS_g_dz * f.rho_a);
    } else {
      c.phiSa_rho_a = 0.0;  c.dphiSa_rho_a_dp = 0.0;  c.dphiSa_rho_a_dz = 0.0;
    }
    // Gas diffusion: the same with S_g and rho_g(p) (no z-derivative).
    if (c.S_g > 0.0) {
      c.phiSg_rho_g     = phi * c.S_g * f.rho_g;
      c.dphiSg_rho_g_dp = phi * (c.S_g * f.drho_g_dp + c.dS_g_dp * f.rho_g);
      c.dphiSg_rho_g_dz = phi * c.dS_g_dz * f.rho_g;
    } else {
      c.phiSg_rho_g = 0.0;  c.dphiSg_rho_g_dp = 0.0;  c.dphiSg_rho_g_dz = 0.0;
    }
    return c;
  }

  // Inversion routines (vgm_invert_analytic / vgm_invert_newton) are not used by
  // this module; the maintained copies live in proteus/pskRelations.h.

  inline void calculateCFL(const double &elementDiameter, const double df[nSpace], double &cfl)
  {
    double h, nrm_v;
    h     = elementDiameter;
    nrm_v = 0.0;
    for (int I = 0; I < nSpace; I++) nrm_v += df[I] * df[I];
    nrm_v = sqrt(nrm_v);
    cfl   = nrm_v / h;
  }

  inline void calculateSubgridError_tau(const double &elementDiameter, const double &dmt, const double dH[nSpace], double &cfl, double &tau)
  {
    double h, nrm_v, oneByAbsdt;
    h     = elementDiameter;
    nrm_v = 0.0;
    for (int I = 0; I < nSpace; I++) nrm_v += dH[I] * dH[I];
    nrm_v      = sqrt(nrm_v);
    cfl        = nrm_v / h;
    oneByAbsdt = fabs(dmt);
    tau        = 1.0 / (2.0 * nrm_v / h + oneByAbsdt + 1.0e-8);
  }

  inline void calculateSubgridError_tau(const double &Ct_sge, const double G[nSpace * nSpace], const double &A0, const double Ai[nSpace], double &tau_v, double &cfl)
  {
    double v_d_Gv = 0.0;
    for (int I = 0; I < nSpace; I++)
      for (int J = 0; J < nSpace; J++) v_d_Gv += Ai[I] * G[I * nSpace + J] * Ai[J];
    tau_v = 1.0 / sqrt(Ct_sge * A0 * A0 + v_d_Gv);
  }

  inline void calculateNumericalDiffusion(const double &shockCapturingDiffusion, const double &elementDiameter, const double &strong_residual, const double grad_u[nSpace], double &numDiff)
  {
    double h, num, den, n_grad_u;
    h        = elementDiameter;
    n_grad_u = 0.0;
    for (int I = 0; I < nSpace; I++) n_grad_u += grad_u[I] * grad_u[I];
    num     = shockCapturingDiffusion * 0.5 * h * fabs(strong_residual);
    den     = sqrt(n_grad_u) + 1.0e-8;
    numDiff = num / den;
  }

  inline void exteriorNumericalFlux(const double &bc_flux, proteus_csr_index_t rowptr[nSpace], proteus_csr_index_t colind[nnz], int isSeepageFace, int &isDOFBoundary, double n[nSpace], double bc_u, double K[nnz], double grad_psi[nSpace], double u, double K_rho_g[nSpace], double penalty, double &flux)
  {
    double v_I, bc_u_seepage = 0.0;
    if (isSeepageFace || isDOFBoundary) {
      flux = 0.0;
      for (int I = 0; I < nSpace; I++) {
        //gravity
        v_I = K_rho_g[I];
        //pressure head
        for(proteus_csr_index_t m=rowptr[I]; m < rowptr[I + 1]; m++) { v_I -= K[m] * grad_psi[colind[m]]; }
        flux += v_I * n[I];
      }
      if (isSeepageFace) bc_u = bc_u_seepage;
      flux += penalty * (u - bc_u);
      //flux -= penalty * bc_u;
      if (isSeepageFace) {
        if (flux > 0.0) {
          isDOFBoundary = 1;
          bc_u          = bc_u_seepage;
        } else {
          isDOFBoundary = 0;
          flux          = 0.0;
        }
      }
    } else flux = bc_flux;
  }

  void exteriorNumericalFluxJacobian(const proteus_csr_index_t rowptr[nSpace], const proteus_csr_index_t colind[nnz], const int isDOFBoundary, const double n[nSpace], const double K[nnz], const double dK[nnz], const double grad_psi[nSpace], const double grad_v[nSpace], const double dK_rho_g[nSpace], const double v, const double penalty, double &fluxJacobian)
  {
    if (isDOFBoundary) {
      fluxJacobian = 0.0;
      for (int I = 0; I < nSpace; I++) {
        //gravity
        fluxJacobian += dK_rho_g[I] * v * n[I];
        //pressure head
        for(proteus_csr_index_t m=rowptr[I]; m < rowptr[I + 1]; m++) { fluxJacobian -= (K[m] * grad_v[colind[m]] + dK[m] * v * grad_psi[colind[m]]) * n[I]; }
      }
      //Dirichlet penalty
      fluxJacobian += penalty * v;
    } else fluxJacobian = 0.0;
  }

inline void exteriorNumericalFlux2(const double &bc_flux, proteus_csr_index_t rowptr[nSpace], proteus_csr_index_t colind[nnz], int isSeepageFace, int &isDOFBoundary, double n[nSpace], double bc_u, double K[nnz], double grad_psi[nSpace], double u, double K_rho_g[nSpace], double penalty, double &flux, double &bflux)
  {
    double v_I, bc_u_seepage = 0.0;
    if (isSeepageFace || isDOFBoundary) {
      flux = 0.0;
      bflux = 0.0;
      for (int I = 0; I < nSpace; I++) {
        //gravity
        v_I = K_rho_g[I];
        //pressure head
        for(proteus_csr_index_t m=rowptr[I]; m < rowptr[I + 1]; m++) { v_I -= K[m] * grad_psi[colind[m]]; }
        flux += v_I * n[I];
      }
      if (isSeepageFace) bc_u = bc_u_seepage;
      flux += penalty * (u - bc_u);
      bflux += penalty * (u - bc_u);
      if (isSeepageFace) {
        if (flux > 0.0) {
          isDOFBoundary = 1;
        } else {
          isDOFBoundary = 0;
          flux          = 0.0;
          bflux         = 0.0;
        }
      }
    } else {
      flux = bc_flux;
      bflux = bc_flux;
    }
  }

  void exteriorNumericalFluxJacobian2(const proteus_csr_index_t rowptr[nSpace], const proteus_csr_index_t colind[nnz], const int isDOFBoundary, const double n[nSpace],  const double Ks[nnz], const double K[nnz], const double dK[nnz], const double grad_psi[nSpace], const double grad_v[nSpace], const double dK_rho_g[nSpace], const double v, const double penalty, double &fluxJacobian, double &bfluxJacobian)
  {
    if (isDOFBoundary) {
      fluxJacobian = 0.0;
      bfluxJacobian = 0.0;
      for (int I = 0; I < nSpace; I++) {
        for(proteus_csr_index_t m=rowptr[I]; m < rowptr[I + 1]; m++) { 
          fluxJacobian -= Ks[m] * grad_v[colind[m]] * n[I]; 
        }
      }
      //Dirichlet penalty
      bfluxJacobian = penalty * v;
    } else {
      fluxJacobian = 0.0;
      bfluxJacobian = 0.0;
    }
  }

  double seepagefluxcalculator(double anb_seepage_flux, int isSeepageFace, double dS, double flux_ext)
  {
    if (isSeepageFace) { anb_seepage_flux += flux_ext * dS; }
    return anb_seepage_flux;
  }

  void calculateResidual(arguments_dict &args)
  {
    proteus::pyarray<double> &mesh_trial_ref                             = args.array<double>("mesh_trial_ref");
    proteus::pyarray<double> &mesh_grad_trial_ref                        = args.array<double>("mesh_grad_trial_ref");
    proteus::pyarray<double> &mesh_dof                                   = args.array<double>("mesh_dof");
    proteus::pyarray<double> &mesh_velocity_dof                          = args.array<double>("mesh_velocity_dof");
    double               MOVING_DOMAIN                              = args.scalar<double>("MOVING_DOMAIN");
    proteus::pyarray<proteus_index_t>    &mesh_l2g                                   = args.array<proteus_index_t>("mesh_l2g");
    proteus::pyarray<double> &dV_ref                                     = args.array<double>("dV_ref");
    proteus::pyarray<double> &u_trial_ref                                = args.array<double>("u_trial_ref");
    proteus::pyarray<double> &u_grad_trial_ref                           = args.array<double>("u_grad_trial_ref");
    proteus::pyarray<double> &u_test_ref                                 = args.array<double>("u_test_ref");
    proteus::pyarray<double> &u_grad_test_ref                            = args.array<double>("u_grad_test_ref");
    proteus::pyarray<double> &mesh_trial_trace_ref                       = args.array<double>("mesh_trial_trace_ref");
    proteus::pyarray<double> &mesh_grad_trial_trace_ref                  = args.array<double>("mesh_grad_trial_trace_ref");
    proteus::pyarray<double> &dS_ref                                     = args.array<double>("dS_ref");
    proteus::pyarray<double> &u_trial_trace_ref                          = args.array<double>("u_trial_trace_ref");
    proteus::pyarray<double> &u_grad_trial_trace_ref                     = args.array<double>("u_grad_trial_trace_ref");
    proteus::pyarray<double> &u_test_trace_ref                           = args.array<double>("u_test_trace_ref");
    proteus::pyarray<double> &u_grad_test_trace_ref                      = args.array<double>("u_grad_test_trace_ref");
    proteus::pyarray<double> &normal_ref                                 = args.array<double>("normal_ref");
    proteus::pyarray<double> &boundaryJac_ref                            = args.array<double>("boundaryJac_ref");
    proteus_index_t                  nElements_global                           = args.scalar<proteus_index_t>("nElements_global");
    proteus::pyarray<double> &ebqe_penalty_ext                           = args.array<double>("ebqe_penalty_ext");
    proteus::pyarray<int>    &elementMaterialTypes                       = args.array<int>("elementMaterialTypes");
    proteus::pyarray<int>    &isSeepageFace                              = args.array<int>("isSeepageFace");
    proteus::pyarray<proteus_csr_index_t>    &a_rowptr                                   = args.array<proteus_csr_index_t>("a_rowptr");
    proteus::pyarray<proteus_csr_index_t>    &a_colind                                   = args.array<proteus_csr_index_t>("a_colind");
    double               rho                                        = args.scalar<double>("rho");
    double               beta                                       = args.scalar<double>("beta");

    /////////////////////////////DENSITY COUPLING  >>>> USE rho from mprans model/////////////////////////
    proteus::pyarray<double> &q_rho                                     = args.array<double>("q_rho");
    proteus::pyarray<double> &ebqe_rho                                  = args.array<double>("ebqe_rho");

    proteus::pyarray<double> &gravity                                    = args.array<double>("gravity");
    proteus::pyarray<double> &alpha                                      = args.array<double>("alpha");
    proteus::pyarray<double> &n                                          = args.array<double>("n");
    proteus::pyarray<double> &thetaR                                     = args.array<double>("thetaR");
    proteus::pyarray<double> &thetaSR                                    = args.array<double>("thetaSR");
    proteus::pyarray<double> &KWs                                        = args.array<double>("KWs");
    proteus::pyarray<double> &krn_end                                    = args.array<double>("krn_end");
    proteus::pyarray<double> &S_gr                                       = args.array<double>("S_gr");
    proteus::pyarray<double> &bc_Se_min                                  = args.array<double>("bc_Se_min");
    double               mu_n                                       = args.scalar<double>("mu_n");
    // Molecular diffusion coefficients [m^2/s], aqueous (Coefficients.Dm) and gas
    // (Coefficients.Dm_g); 0 = off.
    const double         Dm                                         = args.scalar<double>("Dm");
    const double         Dm_g                                       = args.scalar<double>("Dm_g");
    double               useMetrics                                 = args.scalar<double>("useMetrics");
    double               alphaBDF                                   = args.scalar<double>("alphaBDF");
    int                  lag_shockCapturing                         = args.scalar<int>("lag_shockCapturing");
    double               shockCapturingDiffusion                    = args.scalar<double>("shockCapturingDiffusion");
    double               sc_uref                                    = args.scalar<double>("sc_uref");
    double               sc_alpha                                   = args.scalar<double>("sc_alpha");
    proteus::pyarray<proteus_index_t>    &u_l2g                                      = args.array<proteus_index_t>("u_l2g");
    proteus::pyarray<double> &elementDiameter                            = args.array<double>("elementDiameter");
    proteus::pyarray<double> &u_dof                                      = args.array<double>("u_dof");
    proteus::pyarray<double> &u_dof_old                                  = args.array<double>("u_dof_old");
    proteus::pyarray<double> &velocity                                   = args.array<double>("velocity");
    proteus::pyarray<double> &q_m                                        = args.array<double>("q_m");
    proteus::pyarray<double> &q_theta                                    = args.array<double>("q_theta");
    proteus::pyarray<double> &q_u                                        = args.array<double>("q_u");
    proteus::pyarray<double> &q_dV                                       = args.array<double>("q_dV");
    proteus::pyarray<double> &q_m_betaBDF                                = args.array<double>("q_m_betaBDF");
    proteus::pyarray<double> &cfl                                        = args.array<double>("cfl");
    proteus::pyarray<double> &q_numDiff_u                                = args.array<double>("q_numDiff_u");
    proteus::pyarray<double> &q_numDiff_u_last                           = args.array<double>("q_numDiff_u_last");
    proteus_index_t                  offset_u                                   = args.scalar<proteus_index_t>("offset_u");
    proteus_index_t                  stride_u                                   = args.scalar<proteus_index_t>("stride_u");
    // component-1 (S_n) mass equation args.
    // Used in the dedicated component-1 element loop appended at the end
    // of this function. Not consumed by the existing component-0 logic.
    const double         dt                                         = args.scalar<double>("dt");
    proteus::pyarray<double> &u_dof_n                                    = args.array<double>("u_dof_n");
    proteus::pyarray<double> &u_dof_n_old                                = args.array<double>("u_dof_n_old");
    // gas-phase density (linear EOS). rho_n is the reference density and
    // p_ref_n the reference pressure: rho_n_local(p_n) = rho_n*p_n/p_ref_n
    // when p_ref_n > 0; constant rho_n otherwise.
    const double         rho_n                                      = args.scalar<double>("rho_n");
    const double         p_ref_n                                    = args.scalar<double>("p_ref_n");
    const bool           rho_n_compressible                         = (p_ref_n > 0.0);
    const double         c_n                                        = rho_n_compressible ? (rho_n / p_ref_n) : 0.0;
    const proteus_index_t            offset_n                                   = args.scalar<proteus_index_t>("offset_n");
    const proteus_index_t            stride_n                                   = args.scalar<proteus_index_t>("stride_n");
    // Stage 3b: gas-side kinetic dissolution sink.  R_diss = k_d * S_n *
    // (1 - S_n) * theta_w * rho_w(c) * (c_sat - c) is subtracted from the
    // gas-equation residual at each quadrature point.  c is read from TADR's
    // u[0].dof aliased Python-side and passed in as c_dof.  k_d=0 disables
    // the sink (legacy behavior).
    proteus::pyarray<double> &c_dof                                      = args.array<double>("c_dof");
    const double         k_d                                        = args.scalar<double>("k_d");
    const double         c_sat                                      = args.scalar<double>("c_sat");
    // CO2 injection: per-node source field (built Python-side, schedule-gated).
    // Applied like R_diss but with opposite sign -- a source, not a sink.
    // All-zero array when no injection is configured.
    proteus::pyarray<double> &injection_dof                              = args.array<double>("injection_dof");
    proteus::pyarray<double> &globalResidual                             = args.array<double>("globalResidual");
    proteus_index_t                  nExteriorElementBoundaries_global          = args.scalar<proteus_index_t>("nExteriorElementBoundaries_global");
    proteus::pyarray<proteus_index_t>    &exteriorElementBoundariesArray             = args.array<proteus_index_t>("exteriorElementBoundariesArray");
    proteus::pyarray<proteus_index_t>    &elementBoundaryElementsArray               = args.array<proteus_index_t>("elementBoundaryElementsArray");
    proteus::pyarray<int>    &elementBoundaryLocalElementBoundariesArray = args.array<int>("elementBoundaryLocalElementBoundariesArray");
    proteus::pyarray<double> &ebqe_velocity_ext                          = args.array<double>("ebqe_velocity_ext");
    proteus::pyarray<int>    &isDOFBoundary_u                            = args.array<int>("isDOFBoundary_u");
    proteus::pyarray<double> &ebqe_bc_u_ext                              = args.array<double>("ebqe_bc_u_ext");
    // component-1 (S_n) boundary arrays.
    proteus::pyarray<int>    &isDOFBoundary_n                            = args.array<int>("isDOFBoundary_n");
    proteus::pyarray<double> &ebqe_bc_u_n_ext                            = args.array<double>("ebqe_bc_u_n_ext");
    proteus::pyarray<int>    &isFluxBoundary_u                           = args.array<int>("isFluxBoundary_u");
    proteus::pyarray<double> &ebqe_bc_flux_ext                           = args.array<double>("ebqe_bc_flux_ext");
    proteus::pyarray<double> &ebqe_phi                                   = args.array<double>("ebqe_phi");
    double               epsFact                                    = args.scalar<double>("epsFact");
    proteus::pyarray<double> &ebqe_u                                     = args.array<double>("ebqe_u");
    proteus::pyarray<double> &ebqe_theta                                 = args.array<double>("ebqe_theta");
    proteus::pyarray<double> &ebqe_flux                                  = args.array<double>("ebqe_flux");
    // Open p-Dirichlet boundary (numericalFluxType = m_comp_co2.NumericalFlux):
    // the per-phase two-point flux of both components, as in the STAB=2 path.
    const int twoPointBoundaryFlux = args.scalar<int>("twoPointBoundaryFlux");
    const double twoPointLength    = args.scalar<double>("twoPointLength");   // T_b scaling
    proteus::pyarray<int>    &isAdvectiveFluxBoundary_n                  = args.array<int>("isAdvectiveFluxBoundary_n");
    proteus::pyarray<double> &ebqe_bc_advectiveFlux_n_ext                = args.array<double>("ebqe_bc_advectiveFlux_n_ext");
    proteus::pyarray<double> &boundary_flux_node                         = args.array<double>("boundary_flux_node");
    // VMS
    double VMS = args.scalar<double>("VMS");
    // PARAMETERS FOR EDGE BASED STABILIZATION
    double cE = args.scalar<double>("cE");
    double cK = args.scalar<double>("cK");
    // PARAMETERS FOR LOG BASED ENTROPY FUNCTION
    double uL = args.scalar<double>("uL");
    double uR = args.scalar<double>("uR");
    // PARAMETERS FOR EDGE VISCOSITY
    proteus_index_t               numDOFs                       = args.scalar<proteus_index_t>("numDOFs");
    // numDOFs is the compact component-0 free-DOF count used by the stabilized
    // DOF loops. Full-matrix slots are recovered from offset/stride-aware CSR
    // indexing against the interleaved global matrix.
    int               numDOFs_u                     = args.scalar<int>("numDOFs_u");
    proteus_csr_index_t               NNZ                           = args.scalar<proteus_csr_index_t>("NNZ");
    proteus::pyarray<proteus_csr_index_t> &csrRowIndeces_DofLoops        = args.array<proteus_csr_index_t>("csrRowIndeces_DofLoops");
    proteus::pyarray<proteus_csr_index_t> &csrColumnOffsets_DofLoops     = args.array<proteus_csr_index_t>("csrColumnOffsets_DofLoops");
    proteus::pyarray<proteus_csr_index_t> &csrRowIndeces_Full            = args.array<proteus_csr_index_t>("csrRowIndeces_Full");
    proteus::pyarray<proteus_csr_index_t> &csrColumnOffsets_Full         = args.array<proteus_csr_index_t>("csrColumnOffsets_Full");
    proteus::pyarray<proteus_csr_index_t> &csrRowIndeces_CellLoops       = args.array<proteus_csr_index_t>("csrRowIndeces_CellLoops");
    proteus::pyarray<proteus_csr_index_t> &csrColumnOffsets_CellLoops    = args.array<proteus_csr_index_t>("csrColumnOffsets_CellLoops");
    proteus::pyarray<proteus_csr_index_t> &csrColumnOffsets_eb_CellLoops = args.array<proteus_csr_index_t>("csrColumnOffsets_eb_CellLoops");
    // C matrices
    proteus::pyarray<double> &Cx         = args.array<double>("Cx");
    proteus::pyarray<double> &Cy         = args.array<double>("Cy");
    proteus::pyarray<double> &Cz         = args.array<double>("Cz");
    proteus::pyarray<double> &CTx        = args.array<double>("CTx");
    proteus::pyarray<double> &CTy        = args.array<double>("CTy");
    proteus::pyarray<double> &CTz        = args.array<double>("CTz");
    proteus::pyarray<double> &ML         = args.array<double>("ML");
    proteus::pyarray<double> &delta_x_ij = args.array<double>("delta_x_ij");
    // PARAMETERS FOR 1st or 2nd ORDER MPP METHOD
    int LUMPED_MASS_MATRIX = args.scalar<int>("LUMPED_MASS_MATRIX");
    STABILIZATION STABILIZATION_TYPE{static_cast<STABILIZATION>(args.scalar<int>("STABILIZATION_TYPE"))};
    int ENTROPY_TYPE = args.scalar<int>("ENTROPY_TYPE");
    // PSK closure selector for evaluateCoefficients (read from argsDict).
    PSK_TYPE_member = args.scalar<int>("PSK_TYPE");
    immiscible_member = (args.scalar<int>("immiscible") != 0);
    T_C_member        = args.scalar<double>("T_C");      // temperature [degC] from input
    // FOR FCT
    proteus::pyarray<double> &dLow                 = args.array<double>("dLow");
    proteus::pyarray<double> &fluxMatrix           = args.array<double>("fluxMatrix");
    // AUX QUANTITIES OF INTEREST
    proteus::pyarray<double> &quantDOFs = args.array<double>("quantDOFs");

    assert(a_rowptr.data()[nSpace] == nnz);
    assert(a_rowptr.data()[nSpace] == nSpace);
    //cek should this be read in?
    double Ct_sge = 4.0;

    proteus::pyarray<double> &anb_seepage_flux_n = args.array<double>("anb_seepage_flux_n");

    proteus::pyarray<double> &velocity_couple                            = args.array<double>("velocity_couple");
    proteus::pyarray<double> &ebqe_velocity_ext_couple                          = args.array<double>("ebqe_velocity_ext_couple");
    
    // proteus::pyarray<double> &q_x    = args.array<double>("q_x");
    // proteus::pyarray<double> &ebqe_x = args.array<double>("ebqe_x");

    //double anb_seepage_flux=0.0;
    double &anb_seepage_flux(args.scalar<double>("anb_seepage_flux"));
    proteus::pyarray<double> &q_velocity = args.array<double>("q_velocity");
    anb_seepage_flux = 0.0;

    //loop over elements to compute volume integrals and load them into element and global residual
    //
    //eN is the element index
    //eN_k is the quadrature point index for a scalar
    //eN_k_nSpace is the quadrature point index for a vector
    //eN_i is the element test function index
    //eN_j is the element trial function index
    //eN_k_j is the quadrature point index for a trial function
    //eN_k_i is the quadrature point index for a trial function
    for (proteus_index_t eN = 0; eN < nElements_global; eN++) {
      //declare local storage for element residual and initialize
      double elementResidual_u[nDOF_test_element];
      for (int i = 0; i < nDOF_test_element; i++) { elementResidual_u[i] = 0.0; } //i
      //loop over quadrature points and compute integrands
      for (int k = 0; k < nQuadraturePoints_element; k++) {
        //compute indeces and declare local storage
        proteus_index_t eN_k = eN * nQuadraturePoints_element + k, eN_k_nSpace = eN_k * nSpace, eN_nDOF_trial_element = eN * nDOF_trial_element;
        double u = 0.0, grad_u[nSpace], grad_u_old[nSpace], m = 0.0, dm = 0.0, f[nSpace], df[nSpace], a[nnz], da[nnz], as[nnz], m_t = 0.0, dm_t = 0.0, pdeResidual_u = 0.0, tau = 0.0, tau0 = 0.0, tau1 = 0.0, numDiff0 = 0.0, numDiff1 = 0.0, jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], u_grad_trial[nDOF_trial_element * nSpace], u_test_dV[nDOF_trial_element], u_grad_test_dV[nDOF_test_element * nSpace], dV, x, y, z, xt, yt, zt, G[nSpace * nSpace], G_dd_G, tr_G, norm_Rv;
        //
        //compute solution and gradients at quadrature points
        //
        ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(), mesh_trial_ref.data(), mesh_grad_trial_ref.data(), jac, jacDet, jacInv, x, y, z);
        ck.calculateMappingVelocity_element(eN, k, mesh_velocity_dof.data(), mesh_l2g.data(), mesh_trial_ref.data(), xt, yt, zt);
        //get the physical integration weight
        dV                = fabs(jacDet) * dV_ref.data()[k];
        q_dV.data()[eN_k] = dV;
        ck.calculateG(jacInv, G, G_dd_G, tr_G);
        //get the trial function gradients
        ck.gradTrialFromRef(&u_grad_trial_ref.data()[k * nDOF_trial_element * nSpace], jacInv, u_grad_trial);
        //get the solution
        ck.valFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], &u_trial_ref.data()[k * nDOF_trial_element], u);
        //get the solution gradients
        ck.gradFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], u_grad_trial, grad_u);
        // P3c: gradient of z (comp-1 DOF) at this QP -- the comp-0 component flux
        // needs grad S_a = -(dSg/dp grad p + dSg/dz grad z).
        double grad_u_n[nSpace];
        ck.gradFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element], u_grad_trial, grad_u_n);

        // //populate q_x
        // const int eN_k_3d = eN_k * 3;
        // q_x.data()[eN_k_3d + 0] = x;
        // q_x.data()[eN_k_3d + 1] = y;
        // q_x.data()[eN_k_3d + 2] = z;      
        
        //precalculate test function products with integration weights
        for (int j = 0; j < nDOF_trial_element; j++) {
          u_test_dV[j] = u_test_ref.data()[k * nDOF_trial_element + j] * dV;
          for (int I = 0; I < nSpace; I++) {
            u_grad_test_dV[j * nSpace + I] = u_grad_trial[j * nSpace + I] * dV; //cek warning won't work for Petrov-Galerkin
          }
        }
        //
        //calculate pde coefficients at quadrature points
        //
        double Kr, dKr, thetaW;
        const double rho_local = q_rho.data()[eN_k];
        const double rho_velocity = std::fabs(rho_local) > 1.0e-12 ? rho_local : rho;
        // Cross-derivatives (dm_du_n, df_du_n, da_du_n, dkr_du_n) are unused in
        // the residual; the (0,1) Jacobian cross-block consumes them elsewhere.
        double dm_du_n_qp = 0.0, dkr_du_n_qp = 0.0;
        double df_du_n_qp[nSpace];
        double da_du_n_qp[nnz];
        for (int I = 0; I < nSpace; I++) df_du_n_qp[I] = 0.0;
        for (int ii = 0; ii < nnz; ii++) da_du_n_qp[ii] = 0.0;
        double u_n_qp = 0.0;
        ck.valFromDOF(u_dof_n.data(),
                      &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_ref.data()[k * nDOF_trial_element], u_n_qp);
        evaluateCoefficients_from_Se(a_rowptr.data(), a_colind.data(), rho, rho_local, beta, gravity.data(),
                                     alpha.data()[elementMaterialTypes.data()[eN]], n.data()[elementMaterialTypes.data()[eN]],
                                     thetaR.data()[elementMaterialTypes.data()[eN]], thetaSR.data()[elementMaterialTypes.data()[eN]],
                                     &KWs.data()[elementMaterialTypes.data()[eN] * nnz], u, u_n_qp,
                                     m, dm, dm_du_n_qp, f, df, df_du_n_qp, a, da, da_du_n_qp,
                                     as, Kr, dKr, dkr_du_n_qp, thetaW);
        q_theta.data()[eN_k] = thetaW;
        

        for (int I = 0; I < nSpace; ++I) {
          q_velocity.data()[eN_k_nSpace + I] = grad_u[I];
        }
        // Darcy Velocity
        double pressure_gradient[nSpace];
        for (int J=0; J<nSpace; ++J)
          pressure_gradient[J] = grad_u[J] - rho_velocity * gravity.data()[J];
        // q_w = -(a/rho_w) * (grad p_w - rho_w g) = -(k_rw K/mu_w) * (grad p_w - rho_w g).
        for (int I=0; I<nSpace; ++I) {
          double acc = 0.0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I+1]; ++ii) {
            const proteus_csr_index_t J = a_colind.data()[ii];
            acc += (a[ii] / rho_velocity) * pressure_gradient[J];
          }
          velocity.data()[eN_k_nSpace + I] = -acc;
          velocity_couple.data()[eN_k_nSpace + I] = -acc ;
          }
        //
        // Compositional H2O accumulation m_0 = phi*N*(1-z), N = rho_g*S_g +
        // rho_a*S_a (overrides the phase-based m from evaluateCoefficients_from_Se;
        // (p,z) formulation -- consistent with the (0,0)/(0,1) mass Jacobian).
        {
          const int    mat0   = elementMaterialTypes.data()[eN];
          const double phi0_m = thetaR.data()[mat0] + thetaSR.data()[mat0];
          const double p0_m   = fmax(u, 1.0e2);
          ::m_comp_co2::flash::FlashState fsm =
              ::m_comp_co2::flash::flashPZ(p0_m, u_n_qp, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
          const double Nm     = fsm.rho_g*fsm.S_g + fsm.rho_a*(1.0 - fsm.S_g);
          const double dNm_dp = fsm.drho_g_dp*fsm.S_g + fsm.rho_g*fsm.dS_g_dp
                              + fsm.drho_a_dp*(1.0-fsm.S_g) - fsm.rho_a*fsm.dS_g_dp;
          m  = phi0_m * Nm * (1.0 - u_n_qp);
          dm = phi0_m * dNm_dp * (1.0 - u_n_qp);   // d m_0/dp (used by bdf/subgrid only)
        }
        //
        //calculate time derivative at quadrature points
        //
        ck.bdf(alphaBDF, q_m_betaBDF.data()[eN_k], m, dm, m_t, dm_t);
        //
        //calculate subgrid error (strong residual and adjoint)
        //
        //calculate strong residual
        // pdeResidual_u = ck.Mass_strong(m_t) + ck.Advection_strong(df, grad_u);
        // //calculate adjoint
        // for (int i = 0; i < nDOF_test_element; i++) {
        //   int i_nSpace = i * nSpace;
        //   Lstar_u[i]   = ck.Advection_adjoint(df, &u_grad_test_dV[i_nSpace]);
        // }
        // //calculate tau and tau*Res
        // calculateSubgridError_tau(elementDiameter[eN], dm_t, df, cfl[eN_k], tau0);
        // calculateSubgridError_tau(Ct_sge, G, dm_t, df, tau1, cfl[eN_k]);

        // tau = useMetrics * tau1 + (1.0 - useMetrics) * tau0;

        // subgridError_u = -tau * pdeResidual_u;
        // //
        // //calculate shock capturing diffusion
        // //
        // ck.calculateNumericalDiffusion(shockCapturingDiffusion, elementDiameter[eN], pdeResidual_u, grad_u, numDiff0);
        // ck.calculateNumericalDiffusion(shockCapturingDiffusion, sc_uref, sc_alpha, G, G_dd_G, pdeResidual_u, grad_u, numDiff1);
        // q_numDiff_u[eN_k] = useMetrics * numDiff1 + (1.0 - useMetrics) * numDiff0;
        // ===== P3c: component H2O molar flux  F_0 = rho_g*(1-Y)*u_g + rho_a*(1-X)*u_a =====
        // Same two phase Darcy velocities as the comp-1 flux, weighted by the H2O
        // mole fractions (1-Y) in gas, (1-X) in aqueous.  Props from the flash
        // saturation S_g (S_a = 1 - S_g); psk closures take wetting Se_a0.
        const int    mat_eN0   = elementMaterialTypes.data()[eN];
        const double alpha_eN0 = alpha.data()[mat_eN0];
        const double n_vg_eN0  = n.data()[mat_eN0];
        const double krn_end0  = krn_end.data()[mat_eN0];
        const double *KWs_eN0  = &KWs.data()[mat_eN0 * nnz];
        const double phi0      = thetaR.data()[mat_eN0] + thetaSR.data()[mat_eN0];
        const double S_wr0     = thetaR.data()[mat_eN0] / phi0;
        const double one_m_Sr0 = 1.0 - S_wr0;
        const double Se_trap_L771 = 1.0 - S_gr.data()[mat_eN0] / one_m_Sr0;  // gas-only residual trapping
        const double p_cl0     = fmax(u, 1.0e2);
        ::m_comp_co2::flash::FlashState fs0 =
            ::m_comp_co2::flash::flashPZ(p_cl0, u_n_qp, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        const double Se_a0 = fmin(fmax((1.0 - fs0.S_g - S_wr0) / one_m_Sr0, 0.0), 1.0);
        double KWr0 = 0.0, DKWr0 = 0.0, thW0 = 0.0, DthW0 = 0.0;
        double KNr0 = 0.0, DKNr0 = 0.0, pc0 = 0.0, dpc_dSe0 = 0.0, d2pc0 = 0.0;
        if (PSK_TYPE_member == 1) {
          proteus::m_comp_co2::psk::bc_wetting_from_Se(Se_a0, alpha_eN0, n_vg_eN0,
              thetaR.data()[mat_eN0], thetaSR.data()[mat_eN0], thW0, DthW0, KWr0, DKWr0);
          proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se_a0, alpha_eN0, n_vg_eN0, KNr0, DKNr0, Se_trap_L771);
          proteus::m_comp_co2::psk::bc_pc_from_Se(Se_a0, alpha_eN0, n_vg_eN0, bc_Se_min.data()[mat_eN0], pc0, dpc_dSe0, d2pc0);
        } else {
          proteus::m_comp_co2::psk::vgm_wetting_from_Se(Se_a0, alpha_eN0, n_vg_eN0,
              thetaR.data()[mat_eN0], thetaSR.data()[mat_eN0], thW0, DthW0, KWr0, DKWr0);
          proteus::m_comp_co2::psk::vgm_kr_nonwetting_from_Se(Se_a0, alpha_eN0, n_vg_eN0, KNr0, DKNr0, Se_trap_L771);
          proteus::m_comp_co2::psk::vgm_pc_from_Se(Se_a0, alpha_eN0, n_vg_eN0, pc0, dpc_dSe0, d2pc0);
        }
        KNr0 *= krn_end0;
        const double pcp0 = dpc_dSe0 / one_m_Sr0;
        const double Mbar_g0 = fs0.Y*::m_comp_co2::eos::M_CO2_KG + (1.0 - fs0.Y)*::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_a0 = fs0.X*::m_comp_co2::eos::M_CO2_KG + (1.0 - fs0.X)*::m_comp_co2::eos::M_H2O_KG;
        const double rho_g_mass0 = fs0.rho_g*Mbar_g0;
        const double rho_a_mass0 = fs0.rho_a*Mbar_a0;
        double F0[nSpace];
        for (int I = 0; I < nSpace; I++) {
          double ua = 0.0, ug = 0.0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
            const proteus_csr_index_t J = a_colind.data()[ii];
            const double gradSa_J = -(fs0.dS_g_dp*grad_u[J] + fs0.dS_g_dz*grad_u_n[J]);
            const double gp_a = grad_u[J]                  - rho_a_mass0*gravity.data()[J];
            const double gp_g = grad_u[J] + pcp0*gradSa_J  - rho_g_mass0*gravity.data()[J];
            ua -= (KWr0*KWs_eN0[ii])      * gp_a;
            ug -= (KNr0*KWs_eN0[ii]/mu_n) * gp_g;
          }
          F0[I] = fs0.rho_g*(1.0 - fs0.Y)*ug + fs0.rho_a*(1.0 - fs0.X)*ua;
        }
        // Aqueous molecular diffusion (Dm > 0): the H2O counter-flux of the CO2
        // flux J = -phi S_a rho_a Dm grad X, i.e. F_0 += phi S_a rho_a Dm grad X,
        // grad X = dX/dp grad p + dX/dz grad z.  No boundary term: no diffusive
        // flux through any face, as on the STAB=2 path.
        if (Dm > 0.0) {
          const double D0 = phi0 * (1.0 - fs0.S_g) * fs0.rho_a * Dm;
          for (int I = 0; I < nSpace; I++)
            F0[I] += D0 * (fs0.dX_dp * grad_u[I] + fs0.dX_dz * grad_u_n[I]);
        }
        // Gas molecular diffusion (Dm_g > 0): the same with phi S_g rho_g Dm_g grad Y.
        if (Dm_g > 0.0) {
          const double Dg0 = phi0 * fs0.S_g * fs0.rho_g * Dm_g;
          for (int I = 0; I < nSpace; I++)
            F0[I] += Dg0 * (fs0.dY_dp * grad_u[I] + fs0.dY_dz * grad_u_n[I]);
        }
        //
        //update element residual
        //
        for (int i = 0; i < nDOF_test_element; i++) {
          proteus_index_t eN_k_i = eN_k * nDOF_test_element + i, eN_k_i_nSpace = eN_k_i * nSpace;
          int i_nSpace = i * nSpace;
          // P3c: mass + component flux (divergence form, -= F_0 . grad N_i).
          elementResidual_u[i] += ck.Mass_weak(m_t, u_test_dV[i]) + VMS * ck.NumericalDiffusion(q_numDiff_u_last[eN_k], grad_u, &u_grad_test_dV[i_nSpace]);
          for (int I = 0; I < nSpace; I++)
            elementResidual_u[i] -= F0[I] * u_grad_test_dV[i_nSpace + I];
        } //i
        //
        q_m.data()[eN_k] = m;
        q_u.data()[eN_k] = u;
      }
      //
      //load element into global residual and save element residual
      //
      for (int i = 0; i < nDOF_test_element; i++) {
        proteus_index_t eN_i = eN * nDOF_test_element + i;

        globalResidual.data()[offset_u + stride_u * u_l2g.data()[eN_i]] += elementResidual_u[i];
      } //i
    } //elements
    //
    //loop over exterior element boundaries to calculate surface integrals and load into element and global residuals
    //
    //ebNE is the Exterior element boundary INdex
    //ebN is the element boundary INdex
    //eN is the element index
    for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
      proteus_index_t    ebN = exteriorElementBoundariesArray.data()[ebNE], eN = elementBoundaryElementsArray.data()[ebN * 2 + 0], eN_nDOF_trial_element = eN * nDOF_trial_element;
        int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
      double elementResidual_u[nDOF_test_element];
      for (int i = 0; i < nDOF_test_element; i++) { elementResidual_u[i] = 0.0; }
      for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
        proteus_index_t ebNE_kb = ebNE * nQuadraturePoints_elementBoundary + kb, ebNE_kb_nSpace = ebNE_kb * nSpace;
        int ebN_local_kb = ebN_local * nQuadraturePoints_elementBoundary + kb, ebN_local_kb_nSpace = ebN_local_kb * nSpace;
        double u_ext = 0.0, grad_u_ext[nSpace], m_ext = 0.0, dm_ext = 0.0, f_ext[nSpace], df_ext[nSpace], a_ext[nnz], da_ext[nnz], as_ext[nnz], flux_ext = 0.0,
               //anb_seepage_flux=0.0, // for flux calculation
          bc_u_ext = 0.0, bc_grad_u_ext[nSpace], bc_m_ext = 0.0, bc_dm_ext = 0.0, bc_f_ext[nSpace], bc_df_ext[nSpace], bc_a_ext[nnz], bc_da_ext[nnz], bc_as_ext[nnz], jac_ext[nSpace * nSpace], jacDet_ext, jacInv_ext[nSpace * nSpace], boundaryJac[nSpace * (nSpace - 1)], metricTensor[(nSpace - 1) * (nSpace - 1)], metricTensorDetSqrt, dS, u_test_dS[nDOF_test_element], u_grad_trial_trace[nDOF_trial_element * nSpace], normal[3], x_ext, y_ext, z_ext, xt_ext, yt_ext, zt_ext, integralScaling, G[nSpace * nSpace], G_dd_G, tr_G;
        //
        //calculate the solution and gradients at quadrature points
        //
        //compute information about mapping from reference element to physical element
        ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb, mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(), mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(), jac_ext, jacDet_ext, jacInv_ext, boundaryJac, metricTensor, metricTensorDetSqrt,
                                            normal_ref.data(), normal, x_ext, y_ext, z_ext);
        ck.calculateMappingVelocity_elementBoundary(eN, ebN_local, kb, ebN_local_kb, mesh_velocity_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(), xt_ext, yt_ext, zt_ext, normal, boundaryJac, metricTensor, integralScaling);
        dS = ((1.0 - MOVING_DOMAIN) * metricTensorDetSqrt + MOVING_DOMAIN * integralScaling) * dS_ref.data()[kb];
        //get the metric tensor
        //cek todo use symmetry
        ck.calculateG(jacInv_ext, G, G_dd_G, tr_G);
        //compute shape and solution information
        //shape
        ck.gradTrialFromRef(&u_grad_trial_trace_ref.data()[ebN_local_kb_nSpace * nDOF_trial_element], jacInv_ext, u_grad_trial_trace);
        //solution and gradient
        ck.valFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element], u_ext);
        ck.gradFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], u_grad_trial_trace, grad_u_ext);
        
        //populate ebqe_x
        // const int ebNE_kb_3d = ebNE_kb * 3;
        // ebqe_x.data()[ebNE_kb_3d + 0] = x_ext;
        // ebqe_x.data()[ebNE_kb_3d + 1] = y_ext;
        // ebqe_x.data()[ebNE_kb_3d + 2] = z_ext;
        
        //precalculate test function products with integration weights
        for (int j = 0; j < nDOF_trial_element; j++) { u_test_dS[j] = u_test_trace_ref.data()[ebN_local_kb * nDOF_test_element + j] * dS; }
        //
        //load the boundary values
        //
        bc_u_ext = isDOFBoundary_u.data()[ebNE_kb] * ebqe_bc_u_ext.data()[ebNE_kb] + (1 - isDOFBoundary_u.data()[ebNE_kb]) * u_ext;
        //
        //calculate the pde coefficients using the solution and the boundary values for the solution
        //
        const double rho_ext = ebqe_rho.data()[ebNE_kb];
        const double rho_velocity_ext = std::fabs(rho_ext) > 1.0e-12 ? rho_ext : rho;
        double Kr, dKr, thetaW_ext, thetaW_bc;
        // Boundary closure cross-derivatives wrt u_n; (0,1) boundary Jacobian
        // is not assembled here.
        double dm_du_n_ext = 0.0, dkr_du_n_ext = 0.0;
        double df_du_n_ext[nSpace];
        double da_du_n_ext[nnz];
        double bc_dm_du_n = 0.0, bc_dkr_du_n = 0.0;
        double bc_df_du_n[nSpace];
        double bc_da_du_n[nnz];
        for (int I = 0; I < nSpace; I++) { df_du_n_ext[I] = 0.0; bc_df_du_n[I] = 0.0; }
        for (int ii = 0; ii < nnz; ii++)  { da_du_n_ext[ii] = 0.0; bc_da_du_n[ii] = 0.0; }
        double u_n_ext_qp = 0.0;
        ck.valFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element], u_n_ext_qp);
        // Component-1 boundary Dirichlet via the standard
        // mask = isDOFBoundary_n * bc + (1 - isDOFBoundary_n) * interior.
        const double bc_u_n_ext_qp = isDOFBoundary_n.data()[ebNE_kb] * ebqe_bc_u_n_ext.data()[ebNE_kb]
                                   + (1 - isDOFBoundary_n.data()[ebNE_kb]) * u_n_ext_qp;
        evaluateCoefficients_from_Se(a_rowptr.data(), a_colind.data(), rho, rho_ext, beta, gravity.data(),
                                     alpha.data()[elementMaterialTypes.data()[eN]], n.data()[elementMaterialTypes.data()[eN]],
                                     thetaR.data()[elementMaterialTypes.data()[eN]], thetaSR.data()[elementMaterialTypes.data()[eN]],
                                     &KWs.data()[elementMaterialTypes.data()[eN] * nnz], u_ext, u_n_ext_qp,
                                     m_ext, dm_ext, dm_du_n_ext, f_ext, df_ext, df_du_n_ext, a_ext, da_ext, da_du_n_ext,
                                     as_ext, Kr, dKr, dkr_du_n_ext, thetaW_ext);
        evaluateCoefficients_from_Se(a_rowptr.data(), a_colind.data(), rho, rho_ext, beta, gravity.data(),
                                     alpha.data()[elementMaterialTypes.data()[eN]], n.data()[elementMaterialTypes.data()[eN]],
                                     thetaR.data()[elementMaterialTypes.data()[eN]], thetaSR.data()[elementMaterialTypes.data()[eN]],
                                     &KWs.data()[elementMaterialTypes.data()[eN] * nnz], bc_u_ext, bc_u_n_ext_qp,
                                     bc_m_ext, bc_dm_ext, bc_dm_du_n, bc_f_ext, bc_df_ext, bc_df_du_n, bc_a_ext, bc_da_ext, bc_da_du_n,
                                     bc_as_ext, Kr, dKr, bc_dkr_du_n, thetaW_bc);
        ebqe_theta.data()[ebNE_kb] = thetaW_ext;
        
        //
        //Calculate Darcy velocity on exterior face : v_ext = -(a_ext/rho) * (grad_u_ext + gravity) ---
        //
        double ext_pressure_gradient[nSpace];
        for (int J=0; J<nSpace; ++J)
          ext_pressure_gradient[J] = grad_u_ext[J] - rho_velocity_ext * gravity.data()[J];

        for (int I=0; I<nSpace; ++I) {
          double acc = 0.0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I+1]; ++ii) {
            const proteus_csr_index_t J = a_colind.data()[ii];
            acc += (a_ext[ii] / rho_velocity_ext) * ext_pressure_gradient[J];
          }
          ebqe_velocity_ext.data()[ebNE_kb_nSpace + I] = -acc;
          ebqe_velocity_ext_couple.data()[ebNE_kb_nSpace + I] = -acc ;  // store vector at this boundary qp
        }


        //
        // ===== P3c boundary: compositional comp-0 (H2O) flux  F_0 . n =====
        // Richards-style Nitsche trace flux on a pressure-Dirichlet (or seepage)
        // face: flux = F_0.n + penalty*(p - p_BC); no-flow faces keep bc_flux.
        // F_0 mirrors the interior H2O flux; FD-verified in boundary0_test.cpp.
        {
          double grad_u_n_ext[nSpace];
          ck.gradFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                         u_grad_trial_trace, grad_u_n_ext);
          const int    mat_b   = elementMaterialTypes.data()[eN];
          const double alpha_b = alpha.data()[mat_b];
          const double n_vg_b  = n.data()[mat_b];
          const double krn_end_b = krn_end.data()[mat_b];
          const double *KWs_b  = &KWs.data()[mat_b * nnz];
          const double phi_b   = thetaR.data()[mat_b] + thetaSR.data()[mat_b];
          const double S_wr_b  = thetaR.data()[mat_b] / phi_b;
          const double one_m_Sr_b = 1.0 - S_wr_b;
          const double Se_trap_L956 = 1.0 - S_gr.data()[mat_b] / one_m_Sr_b;  // gas-only residual trapping
          const double p_clb   = fmax(u_ext, 1.0e2);
          ::m_comp_co2::flash::FlashState fsb =
              ::m_comp_co2::flash::flashPZ(p_clb, u_n_ext_qp, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
          const double Se_ab = fmin(fmax((1.0 - fsb.S_g - S_wr_b)/one_m_Sr_b, 0.0), 1.0);
          double KWrb=0,DKWrb=0,thWb=0,DthWb=0,KNrb=0,DKNrb=0,pcb=0,dpc_dSeb=0,d2pcb=0;
          if (PSK_TYPE_member == 1) {
            proteus::m_comp_co2::psk::bc_wetting_from_Se(Se_ab, alpha_b, n_vg_b, thetaR.data()[mat_b], thetaSR.data()[mat_b], thWb, DthWb, KWrb, DKWrb);
            proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se_ab, alpha_b, n_vg_b, KNrb, DKNrb, Se_trap_L956);
            proteus::m_comp_co2::psk::bc_pc_from_Se(Se_ab, alpha_b, n_vg_b, bc_Se_min.data()[mat_b], pcb, dpc_dSeb, d2pcb);
          } else {
            proteus::m_comp_co2::psk::vgm_wetting_from_Se(Se_ab, alpha_b, n_vg_b, thetaR.data()[mat_b], thetaSR.data()[mat_b], thWb, DthWb, KWrb, DKWrb);
            proteus::m_comp_co2::psk::vgm_kr_nonwetting_from_Se(Se_ab, alpha_b, n_vg_b, KNrb, DKNrb, Se_trap_L956);
            proteus::m_comp_co2::psk::vgm_pc_from_Se(Se_ab, alpha_b, n_vg_b, pcb, dpc_dSeb, d2pcb);
          }
          KNrb *= krn_end_b;
          const double pcpb = dpc_dSeb / one_m_Sr_b;
          const double Mbar_gb = fsb.Y*::m_comp_co2::eos::M_CO2_KG + (1.0 - fsb.Y)*::m_comp_co2::eos::M_H2O_KG;
          const double Mbar_ab = fsb.X*::m_comp_co2::eos::M_CO2_KG + (1.0 - fsb.X)*::m_comp_co2::eos::M_H2O_KG;
          const double rho_g_mass_b = fsb.rho_g*Mbar_gb;
          const double rho_a_mass_b = fsb.rho_a*Mbar_ab;
          double F0n = 0.0;
          for (int I = 0; I < nSpace; I++) {
            double ua = 0.0, ug = 0.0;
            for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I+1]; ii++) {
              const proteus_csr_index_t J = a_colind.data()[ii];
              const double gradSa_J = -(fsb.dS_g_dp*grad_u_ext[J] + fsb.dS_g_dz*grad_u_n_ext[J]);
              const double gp_a = grad_u_ext[J]                  - rho_a_mass_b*gravity.data()[J];
              const double gp_g = grad_u_ext[J] + pcpb*gradSa_J  - rho_g_mass_b*gravity.data()[J];
              ua -= (KWrb*KWs_b[ii])      * gp_a;
              ug -= (KNrb*KWs_b[ii]/mu_n) * gp_g;
            }
            F0n += (fsb.rho_g*(1.0 - fsb.Y)*ug + fsb.rho_a*(1.0 - fsb.X)*ua) * normal[I];
          }
          const int isSeep = isSeepageFace.data()[ebNE];
          if (isSeep || isDOFBoundary_u.data()[ebNE_kb]) {
            const double bc_u_pen = isSeep ? 0.0 : bc_u_ext;
            flux_ext = F0n + ebqe_penalty_ext.data()[ebNE_kb] * (u_ext - bc_u_pen);
            if (isSeep && flux_ext <= 0.0) flux_ext = 0.0;   // closed unless outflow
          } else {
            flux_ext = ebqe_bc_flux_ext[ebNE_kb];            // no-flow / prescribed flux
          }
        }
        ebqe_flux.data()[ebNE_kb] = flux_ext;
        // With the two-point flux no p-Dirichlet point gets this flux: on an open
        // face the two-point pass below carries it, and a point of a face that is
        // not open (e.g. the corner of a side wall) is a wall.
        const bool tp_skip0 = twoPointBoundaryFlux && !isSeepageFace.data()[ebNE] && isDOFBoundary_u.data()[ebNE_kb];

        anb_seepage_flux             = seepagefluxcalculator(anb_seepage_flux, isSeepageFace.data()[ebNE], dS, flux_ext);
        anb_seepage_flux_n.data()[0] = anb_seepage_flux;
        ebqe_u.data()[ebNE_kb]       = u_ext;
        //
        //update residuals
        //
        for (int i = 0; i < nDOF_test_element; i++) {
          elementResidual_u[i] += ck.ExteriorElementBoundaryFlux(tp_skip0 ? 0.0 : flux_ext, u_test_dS[i]);
        } //i
      } //kb

      //
      //update the element and global residual storage
      //
      for (int i = 0; i < nDOF_test_element; i++) {
        proteus_index_t eN_i = eN * nDOF_test_element + i;
        globalResidual.data()[offset_u + stride_u * u_l2g.data()[eN_i]] += elementResidual_u[i];
      } //i
    } //ebNE

    // ============================================================================
    // component-1 (S_n) gas-mass equation.
    //
    //   d(phi*rho_n*S_n)/dt + div F_n = 0
    //     m_n     = phi * rho_n * u_n
    //     m_n_old = phi * rho_n * u_n_old
    //
    // Gas Darcy flux F_n = -(K/mu_n) k_rn (grad p_n - rho_n g)
    //                    = -(K/mu_n) k_rn (grad p_w + dp_c/dS_n grad S_n - rho_n g)
    // Splitting into Proteus form for u_w = p_w, u_n = S_n:
    //   f_n     = rho_n^2 * k_rn * (K/mu_n) * g          (gravity advection)
    //   a_n     = rho_n   * k_rn * (K/mu_n)               (diffusion against grad u_w)
    //   a_n_pc  = rho_n   * k_rn * (K/mu_n) * dp_c/dS_n   (capillary diffusion against grad u_n)
    // At u_n = 0 (fully wet) the closure returns k_rn = 0 -> all flux contributions
    // vanish, so this loop should reproduce the single-phase result for the
    // Bioswale.
    for (proteus_index_t eN = 0; eN < nElements_global; eN++) {
      const int   mat_eN  = elementMaterialTypes.data()[eN];
      const double phi_eN = thetaR.data()[mat_eN] + thetaSR.data()[mat_eN];
      const double alpha_eN = alpha.data()[mat_eN];
      const double krn_end_eN = krn_end.data()[mat_eN];
      const double n_vg_eN  = n.data()[mat_eN];
      const double *KWs_eN  = &KWs.data()[mat_eN * nnz];
      double elementResidual_n[nDOF_test_element];
      // Row-sum lumped weight per node: M_lump[i] = int N_i dV over the element.
      // Used to apply the CO2 injection source as a pure diagonal contribution
      // at the port nodes (no smearing onto neighbor basis functions), which
      // matches the localised disk source and avoids exciting the BC closure
      // on rim nodes where k_rn is still zero.
      double lumped_w_n[nDOF_test_element];
      for (int i = 0; i < nDOF_test_element; i++) {
        elementResidual_n[i] = 0.0;
        lumped_w_n[i]        = 0.0;
      }
      for (int k = 0; k < nQuadraturePoints_element; k++) {
        const proteus_index_t eN_k = eN * nQuadraturePoints_element + k;
        const proteus_index_t eN_nDOF_trial_element = eN * nDOF_trial_element;
        double jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], x_q, y_q, z_q;
        ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(),
                                    mesh_trial_ref.data(), mesh_grad_trial_ref.data(),
                                    jac, jacDet, jacInv, x_q, y_q, z_q);
        const double dV = std::fabs(jacDet) * dV_ref.data()[k];
        // Trial gradients in physical coords (used for grad u_w and grad N_i).
        double u_grad_trial_qp[nDOF_trial_element * nSpace];
        ck.gradTrialFromRef(&u_grad_trial_ref.data()[k * nDOF_trial_element * nSpace],
                            jacInv, u_grad_trial_qp);
        // Saturation u_n and old at QP.
        double u_n = 0.0, u_n_old = 0.0;
        ck.valFromDOF(u_dof_n.data(),
                      &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_ref.data()[k * nDOF_trial_element], u_n);
        ck.valFromDOF(u_dof_n_old.data(),
                      &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_ref.data()[k * nDOF_trial_element], u_n_old);
        // Wetting-pressure value and gradient at QP. u_w (and u_w_old) feed
        // the linear EOS rho_n(p_n) = c_n*(u_w + p_c(u_n)).
        double u_w_qp = 0.0, u_w_qp_old = 0.0;
        ck.valFromDOF(u_dof.data(),
                      &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_ref.data()[k * nDOF_trial_element], u_w_qp);
        ck.valFromDOF(u_dof_old.data(),
                      &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_ref.data()[k * nDOF_trial_element], u_w_qp_old);
        double grad_u_w[nSpace];
        ck.gradFromDOF(u_dof.data(),
                       &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial_qp, grad_u_w);
        // Saturation gradient at QP (Step 3d: needed for p_c(S_n) flux contribution).
        double grad_u_n[nSpace];
        ck.gradFromDOF(u_dof_n.data(),
                       &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial_qp, grad_u_n);
        // Rock pore fraction and residual wetting saturation; consumed by the
        // compositional flux F_1 below (Se_a = (S_a - S_wr)/(1 - S_wr)).
        // P3c (complete): the gas relperm / capillary / linear-gas-EOS closures
        // that used to be evaluated here -- phase-based, keyed on u_n as S_n --
        // are removed.  The F_1 block recomputes every saturation-dependent
        // property from the FLASH saturation S_g, so nothing downstream reads a
        // phase-based k_rn(u_n), p_c(u_n) or rho_n(p_n) any more.
        const double phi_loc      = thetaR.data()[mat_eN] + thetaSR.data()[mat_eN];
        const double S_wr_loc     = thetaR.data()[mat_eN] / phi_loc;
        const double one_m_Sr_loc = 1.0 - S_wr_loc;
        const double Se_trap_L1103 = 1.0 - S_gr.data()[mat_eN] / one_m_Sr_loc;  // gas-only residual trapping
        // component-1 (CO2) accumulation, compositional (p,z) form:
        //   m_1 = phi * N * z,   N = rho_g*S_g + rho_a*(1-S_g),  z = u_n.
        const double p_cl     = fmax(u_w_qp,     1.0e2);
        const double p_cl_old = fmax(u_w_qp_old, 1.0e2);
        ::m_comp_co2::flash::FlashState fs_n =
            ::m_comp_co2::flash::flashPZ(p_cl, u_n, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        ::m_comp_co2::flash::FlashState fs_n_old =
            ::m_comp_co2::flash::flashPZ(p_cl_old, u_n_old, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        const double N_cur = fs_n.rho_g*fs_n.S_g + fs_n.rho_a*(1.0 - fs_n.S_g);
        const double N_old = fs_n_old.rho_g*fs_n_old.S_g
                           + fs_n_old.rho_a*(1.0 - fs_n_old.S_g);
        const double m_n     = phi_eN * N_cur * u_n;
        const double m_n_old = phi_eN * N_old * u_n_old;
        const double m_n_t   = (m_n - m_n_old) / dt;
        // ===== P3c: component CO2 molar flux  F_1 = rho_g*Y*u_g + rho_a*X*u_a =====
        // Saturation-dependent props are recomputed from the FLASH saturation S_g
        // (NOT u_n, which is now z).  S_a = 1 - S_g; psk closures take wetting Se_a.
        const double S_a_qp = 1.0 - fs_n.S_g;
        const double Se_a   = fmin(fmax((S_a_qp - S_wr_loc) / one_m_Sr_loc, 0.0), 1.0);
        double KWr_a = 0.0, DKWr_a = 0.0, thW_a = 0.0, DthW_a = 0.0;
        double KNr_a = 0.0, DKNr_a = 0.0;
        double pc_a = 0.0, dpc_dSe_a = 0.0, d2pc_a = 0.0;
        if (PSK_TYPE_member == 1) {
          proteus::m_comp_co2::psk::bc_wetting_from_Se(Se_a, alpha_eN, n_vg_eN,
              thetaR.data()[mat_eN], thetaSR.data()[mat_eN], thW_a, DthW_a, KWr_a, DKWr_a);
          proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se_a, alpha_eN, n_vg_eN, KNr_a, DKNr_a, Se_trap_L1103);
          proteus::m_comp_co2::psk::bc_pc_from_Se(Se_a, alpha_eN, n_vg_eN, bc_Se_min.data()[mat_eN], pc_a, dpc_dSe_a, d2pc_a);
        } else {
          proteus::m_comp_co2::psk::vgm_wetting_from_Se(Se_a, alpha_eN, n_vg_eN,
              thetaR.data()[mat_eN], thetaSR.data()[mat_eN], thW_a, DthW_a, KWr_a, DKWr_a);
          proteus::m_comp_co2::psk::vgm_kr_nonwetting_from_Se(Se_a, alpha_eN, n_vg_eN, KNr_a, DKNr_a, Se_trap_L1103);
          proteus::m_comp_co2::psk::vgm_pc_from_Se(Se_a, alpha_eN, n_vg_eN, pc_a, dpc_dSe_a, d2pc_a);
        }
        KNr_a *= krn_end_eN;
        // p_c'(S_a) = dp_c/dSe * dSe/dS_a = dpc_dSe_a / (1 - S_wr).
        const double pcp_a = dpc_dSe_a / one_m_Sr_loc;
        // phase mass densities for gravity (molar density * mean molar mass):
        const double Mbar_g = fs_n.Y*::m_comp_co2::eos::M_CO2_KG
                            + (1.0 - fs_n.Y)*::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_a = fs_n.X*::m_comp_co2::eos::M_CO2_KG
                            + (1.0 - fs_n.X)*::m_comp_co2::eos::M_H2O_KG;
        const double rho_g_mass = fs_n.rho_g*Mbar_g;
        const double rho_a_mass = fs_n.rho_a*Mbar_a;
        // u_a = -(K krw/mu_w)(grad p_a - rho_a_mass g),  p_a = u_w
        // u_g = -(K krg/mu_g)(grad p_g - rho_g_mass g),  p_g = u_w + p_c(S_a)
        //   grad p_g = grad u_w + p_c'(S_a) grad S_a,  grad S_a = -(dSg/dp grad u_w + dSg/dz grad u_n)
        // KWs = K/mu_w (aqueous base); mu_n = mu_g/mu_w so KWs/mu_n = K/mu_g.
        double F1[nSpace];
        for (int I = 0; I < nSpace; I++) {
          double ua = 0.0, ug = 0.0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
            const proteus_csr_index_t J = a_colind.data()[ii];
            const double gradSa_J = -(fs_n.dS_g_dp*grad_u_w[J] + fs_n.dS_g_dz*grad_u_n[J]);
            const double gp_a = grad_u_w[J]                  - rho_a_mass*gravity.data()[J];
            const double gp_g = grad_u_w[J] + pcp_a*gradSa_J - rho_g_mass*gravity.data()[J];
            ua -= (KWr_a*KWs_eN[ii])      * gp_a;
            ug -= (KNr_a*KWs_eN[ii]/mu_n) * gp_g;
          }
          F1[I] = fs_n.rho_g*fs_n.Y*ug + fs_n.rho_a*fs_n.X*ua;
        }
        // Aqueous molecular diffusion (Dm > 0): F_1 += J = -phi S_a rho_a Dm grad X,
        // grad X = dX/dp grad p + dX/dz grad z (the H2O row carries -J).
        if (Dm > 0.0) {
          const double D1 = phi_loc * S_a_qp * fs_n.rho_a * Dm;
          for (int I = 0; I < nSpace; I++)
            F1[I] -= D1 * (fs_n.dX_dp * grad_u_w[I] + fs_n.dX_dz * grad_u_n[I]);
        }
        // Gas molecular diffusion (Dm_g > 0): F_1 += -phi S_g rho_g Dm_g grad Y.
        if (Dm_g > 0.0) {
          const double Dg1 = phi_loc * fs_n.S_g * fs_n.rho_g * Dm_g;
          for (int I = 0; I < nSpace; I++)
            F1[I] -= Dg1 * (fs_n.dY_dp * grad_u_w[I] + fs_n.dY_dz * grad_u_n[I]);
        }
        // Dissolution is handled thermodynamically by the inline flash (aqueous
        // CO2 = rho_a*X advected in F_1); the old kinetic R_diss sink is removed.
        // Residual integration: mass + component CO2 flux (- injection, lumped).
        for (int i = 0; i < nDOF_test_element; i++) {
          const double test_i = u_test_ref.data()[k * nDOF_test_element + i];
          // Mass contribution.
          elementResidual_n[i] += m_n_t * test_i * dV;
          lumped_w_n[i] += test_i * dV;
          for (int I = 0; I < nSpace; I++) {
            elementResidual_n[i] -= F1[I] * u_grad_trial_qp[i * nSpace + I] * dV;
          }
        }
      }
      // Row-sum lumped CO2 injection: subtract Q_inj at port nodes only.
      for (int i = 0; i < nDOF_test_element; i++) {
        const proteus_index_t gi = u_l2g.data()[eN * nDOF_test_element + i];
        elementResidual_n[i] -= injection_dof.data()[gi] * lumped_w_n[i];
      }
      for (int i = 0; i < nDOF_test_element; i++) {
        const proteus_index_t eN_i = eN * nDOF_test_element + i;
        globalResidual.data()[offset_n + stride_n * u_l2g.data()[eN_i]] += elementResidual_n[i];
      }
    }

    // ============================================================================
    // Comp-1 (CO2 / z) exterior boundary loop -- STAB=0 path. COMPOSITIONAL.
    //
    // P3c STATUS: BOUNDARY PORTED (2026-06-06). Slot 1 is the overall CO2
    // composition z, NOT a saturation. Computes the compositional molar CO2
    // trace flux F_1.n = rho_g*Y*u_g + rho_a*X*u_a, mirroring the FD-verified
    // interior element flux (~line 1152) and the STAB=2 boundary loop; every
    // saturation-dependent property is recomputed from the FLASH saturation
    // S_g(p,z). The surface term from div(F_1) by parts is +(F_1.n) N_i dS.
    //   p-Dirichlet point : F_1.n = consistent compositional flux
    //                         (+ penalty*(z - z_BC) where z is Dirichlet) [Nitsche]
    //   other points      : F_1.n = the CO2 advective flux set there, or 0
    // the same split as the H2O row (F_0.n + p penalty / prescribed flux), so
    // both components cross a boundary together.
    // McWhorter-Sunada drives this via getDBC_z at the inlet (z_BC = z(S_n_BC)).
    // Jacobian is the matching (1,1)/(1,0) blocks in calculateJacobian.
    // ============================================================================
    for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
      const proteus_index_t ebN = exteriorElementBoundariesArray.data()[ebNE];
      const proteus_index_t eN  = elementBoundaryElementsArray.data()[ebN * 2 + 0];
      const int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
      const proteus_index_t eN_nDOF_trial_element = eN * nDOF_trial_element;
      const int    mat_eN    = elementMaterialTypes.data()[eN];
      const double phi_eN    = thetaR.data()[mat_eN] + thetaSR.data()[mat_eN];
      const double alpha_eN  = alpha.data()[mat_eN];
      const double krn_end_eN = krn_end.data()[mat_eN];
      const double n_vg_eN   = n.data()[mat_eN];
      const double *KWs_eN   = &KWs.data()[mat_eN * nnz];
      const double S_wr_loc      = thetaR.data()[mat_eN] / phi_eN;
      const double one_m_Sr_loc  = 1.0 - S_wr_loc;
      const double Se_trap_L1235 = 1.0 - S_gr.data()[mat_eN] / one_m_Sr_loc;  // gas-only residual trapping

      double elementResidual_n_eb[nDOF_test_element];
      for (int i = 0; i < nDOF_test_element; i++) elementResidual_n_eb[i] = 0.0;

      // Open p-Dirichlet face with the two-point flux: its CO2 flux is assembled
      // with the H2O flux in the two-point pass below.
      if (twoPointBoundaryFlux && !isSeepageFace.data()[ebNE]) {
        bool face_open1 = true;
        for (int k2 = 0; k2 < nQuadraturePoints_elementBoundary; k2++)
          face_open1 = face_open1 && isDOFBoundary_u.data()[ebNE * nQuadraturePoints_elementBoundary + k2];
        if (face_open1) continue;
      }

      for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
        const proteus_index_t ebNE_kb            = ebNE * nQuadraturePoints_elementBoundary + kb;
        const int ebN_local_kb       = ebN_local * nQuadraturePoints_elementBoundary + kb;
        const int ebN_local_kb_nSpace = ebN_local_kb * nSpace;

        double jac_ext[nSpace * nSpace], jacDet_ext, jacInv_ext[nSpace * nSpace];
        double boundaryJac_b[nSpace * (nSpace - 1)];
        double metricTensor_b[(nSpace - 1) * (nSpace - 1)];
        double metricTensorDetSqrt_b, dS_eb, normal_b[3];
        double xt_b, yt_b, zt_b, integralScaling_b;
        double x_eb, y_eb, z_eb;
        ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
            mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
            mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(),
            jac_ext, jacDet_ext, jacInv_ext, boundaryJac_b, metricTensor_b,
            metricTensorDetSqrt_b, normal_ref.data(), normal_b,
            x_eb, y_eb, z_eb);
        ck.calculateMappingVelocity_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
            mesh_velocity_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
            xt_b, yt_b, zt_b, normal_b, boundaryJac_b, metricTensor_b,
            integralScaling_b);
        dS_eb = ((1.0 - MOVING_DOMAIN) * metricTensorDetSqrt_b
                + MOVING_DOMAIN * integralScaling_b) * dS_ref.data()[kb];

        double u_grad_trial_trace_b[nDOF_trial_element * nSpace];
        ck.gradTrialFromRef(
            &u_grad_trial_trace_ref.data()[ebN_local_kb_nSpace * nDOF_trial_element],
            jacInv_ext, u_grad_trial_trace_b);
        double u_w_ext_b = 0.0, u_n_ext_b = 0.0;
        double grad_u_w_ext_b[nSpace], grad_u_n_ext_b[nSpace];
        ck.valFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element],
                      u_w_ext_b);
        ck.valFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element],
                      u_n_ext_b);
        ck.gradFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial_trace_b, grad_u_w_ext_b);
        ck.gradFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial_trace_b, grad_u_n_ext_b);

        // CO2 boundary term at this point, matching the H2O row (F_0.n plus the p
        // penalty on p-Dirichlet points, the prescribed flux elsewhere):
        //   p-Dirichlet point (weak path): the consistent flux F_1.n, so CO2 leaves
        //     or enters with the phases, plus a Nitsche penalty toward z_BC where z
        //     is Dirichlet too;
        //   any other point: the CO2 advective flux set on it (0 if none).  A z_BC
        //     there has no flow to carry it and is not applied: it used to add
        //     F_1.n + penalty while the H2O flux was 0, a CO2 leak through a wall.
        // With the two-point flux, open p-Dirichlet faces were skipped above; a
        // p-Dirichlet point that reaches here is a wall point of a face that is
        // not open, so it takes the prescribed flux (usually none).
        const int    pDir_b       = !twoPointBoundaryFlux && isDOFBoundary_u.data()[ebNE_kb];
        const int    isDir_n      = pDir_b && isDOFBoundary_n.data()[ebNE_kb];
        const double bc_u_n_ext_b = isDir_n ? ebqe_bc_u_n_ext.data()[ebNE_kb] : u_n_ext_b;

        // ====================================================================
        // P3c boundary (STAB=0): compositional comp-1 (CO2) trace flux F_1.n.
        // Slot 1 is the overall CO2 composition z, NOT a saturation. Mirrors
        // the FD-verified interior element flux F_1 = rho_g*Y*u_g + rho_a*X*u_a
        // (~line 1152) and the STAB=2 boundary loop; every saturation-dependent
        // property is recomputed from the FLASH saturation S_g(p,z) (psk
        // closures on the wetting Se_a = (1-S_g-S_wr)/(1-S_wr)). Consistent flux
        // on Dirichlet-z faces + a Nitsche penalty driving z at the trace toward
        // bc_u_n_ext_b (= z_BC; McWhorter-Sunada inlet); no-flow faces contribute
        // nothing (closed-box conservation). Jacobian is in calculateJacobian.
        // ====================================================================
        const double p_clb = fmax(u_w_ext_b, 1.0e2);
        ::m_comp_co2::flash::FlashState fsb =
            ::m_comp_co2::flash::flashPZ(p_clb, u_n_ext_b, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        const double Se_ab = fmin(fmax((1.0 - fsb.S_g - S_wr_loc)/one_m_Sr_loc, 0.0), 1.0);
        double KWr_b=0,DKWr_b=0,thW_b=0,DthW_b=0,KNr_b=0,DKNr_b=0,pc_b=0,dpc_dSe_b=0,d2pc_b=0;
        if (PSK_TYPE_member == 1) {
          proteus::m_comp_co2::psk::bc_wetting_from_Se(Se_ab, alpha_eN, n_vg_eN, thetaR.data()[mat_eN], thetaSR.data()[mat_eN], thW_b, DthW_b, KWr_b, DKWr_b);
          proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se_ab, alpha_eN, n_vg_eN, KNr_b, DKNr_b, Se_trap_L1235);
          proteus::m_comp_co2::psk::bc_pc_from_Se(Se_ab, alpha_eN, n_vg_eN, bc_Se_min.data()[mat_eN], pc_b, dpc_dSe_b, d2pc_b);
        } else {
          proteus::m_comp_co2::psk::vgm_wetting_from_Se(Se_ab, alpha_eN, n_vg_eN, thetaR.data()[mat_eN], thetaSR.data()[mat_eN], thW_b, DthW_b, KWr_b, DKWr_b);
          proteus::m_comp_co2::psk::vgm_kr_nonwetting_from_Se(Se_ab, alpha_eN, n_vg_eN, KNr_b, DKNr_b, Se_trap_L1235);
          proteus::m_comp_co2::psk::vgm_pc_from_Se(Se_ab, alpha_eN, n_vg_eN, pc_b, dpc_dSe_b, d2pc_b);
        }
        KNr_b *= krn_end_eN;
        const double pcpb = dpc_dSe_b / one_m_Sr_loc;
        const double Mbar_gb = fsb.Y*::m_comp_co2::eos::M_CO2_KG + (1.0 - fsb.Y)*::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_ab = fsb.X*::m_comp_co2::eos::M_CO2_KG + (1.0 - fsb.X)*::m_comp_co2::eos::M_H2O_KG;
        const double rho_g_mass_b = fsb.rho_g*Mbar_gb;
        const double rho_a_mass_b = fsb.rho_a*Mbar_ab;
        double F_n_dot_n = 0.0;
        for (int I = 0; I < nSpace; I++) {
          double ua = 0.0, ug = 0.0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
            const proteus_csr_index_t J = a_colind.data()[ii];
            const double gradSa_J = -(fsb.dS_g_dp*grad_u_w_ext_b[J] + fsb.dS_g_dz*grad_u_n_ext_b[J]);
            const double gp_a = grad_u_w_ext_b[J]                 - rho_a_mass_b*gravity.data()[J];
            const double gp_g = grad_u_w_ext_b[J] + pcpb*gradSa_J - rho_g_mass_b*gravity.data()[J];
            ua -= (KWr_b*KWs_eN[ii])      * gp_a;
            ug -= (KNr_b*KWs_eN[ii]/mu_n) * gp_g;
          }
          F_n_dot_n += (fsb.rho_g*fsb.Y*ug + fsb.rho_a*fsb.X*ua) * normal_b[I];
        }
        if (!pDir_b) {
          // prescribed CO2 flux (outward), or no flow
          F_n_dot_n = isAdvectiveFluxBoundary_n.data()[ebNE_kb]
                    ? ebqe_bc_advectiveFlux_n_ext.data()[ebNE_kb] : 0.0;
        } else if (isDir_n) {
          // IIPG penalty scaled by the local comp-1 diffusion magnitude a_n
          // (= rho_g*Y*krn/mu_n + rho_a*X*krw, times a representative K/mu_w).
          // The framework penalty is const/h, UNSCALED by the coefficient; for
          // comp-1 the ~1e4 molar density makes the bare penalty ~1e4x too weak
          // to enforce z=z_BC, so the inlet floats (the McWhorter-Sunada
          // convergence killer). Coefficient treated frozen in the Jacobian.
          // a_n is the TOTAL molar mobility (no Y, X weights): the CO2 flux moves
          // with z at the rate rho_alpha lambda_alpha, whatever the CO2 content.
          // Weighted by X it was ~X ~ 1e-5 in brine (0 in CO2-free brine, and 0
          // below S_gr when immiscible), so a z_BC inlet was never imposed.  For
          // gas (Y ~ 1) it is unchanged.  k_rw and k_rn are never both 0.
          double Kw_rep = 0.0;
          for (int ii = 0; ii < nnz; ii++) Kw_rep = fmax(Kw_rep, fabs(KWs_eN[ii]));
          const double a_n_scale = (fsb.rho_g*KNr_b/mu_n + fsb.rho_a*KWr_b) * Kw_rep;
          const double pen_eff = ebqe_penalty_ext.data()[ebNE_kb] * a_n_scale;
          F_n_dot_n += pen_eff * (u_n_ext_b - bc_u_n_ext_b);   // Nitsche, drives z->z_BC
        }
        // else: p-Dirichlet, z free -- the consistent flux F_1.n alone

        for (int i = 0; i < nDOF_test_element; i++) {
          const double test_i_dS = u_test_trace_ref.data()[
              ebN_local_kb * nDOF_test_element + i] * dS_eb;
          elementResidual_n_eb[i] += F_n_dot_n * test_i_dS;
        }
      } // kb

      for (int i = 0; i < nDOF_test_element; i++) {
        const proteus_index_t gi = u_l2g.data()[eN * nDOF_test_element + i];
        globalResidual.data()[offset_n + stride_n * gi] += elementResidual_n_eb[i];
      }
    } // ebNE

    // ============================================================================
    // Open p-Dirichlet boundary, STAB=0 (numericalFluxType = m_comp_co2.NumericalFlux).
    // The per-phase two-point flux of the STAB=2 boundary pass (see
    // calculateResidual_entropy_viscosity and OPEN_TOP_BOUNDARY.md), for face f
    // (rock r of its element) and vertex i:
    //   T_b = w_i 2 K_n / h_perp (x L/h_perp if two_point_length L > 0),  w_i = int_f N_i dS,  h_perp = nSpace |e| / |f|
    //   dPhi_a = p_BC - p_i,  dPhi_g = (p_BC + p_c^E) - (p_i + p_c,i)
    //   B_w = T_b (lwg_up dPhi_g + lwa_up dPhi_a),  B_c = T_b (lam_g,up dPhi_g + lam_a,up dPhi_a)
    // outflow: node i with the uniform closure of rock r (STAB=0 has no per-rock
    // closure; with Lobatto quadrature its interior flash is nodal, as here);
    // inflow: the exterior state E = flash of (p_BC, z_BC) with the closure of rock
    // r, p_c^E = p_c,r(S_g^E) if S_g^E > 0 else 0.  A CO2 advective flux set on the
    // face replaces B_c.  Diagonal Jacobian in calculateJacobian (same pass).
    // boundary_flux_node: B_c then B_w per node, positive into the domain.
    // ============================================================================
    const proteus_index_t nNodes_tp = u_dof_n.size();
    const bool have_bf = (boundary_flux_node.size() >= (size_t)(2 * nNodes_tp));
    if (have_bf)
      for (proteus_index_t s = 0; s < 2 * nNodes_tp; ++s) boundary_flux_node.data()[s] = 0.0;
    if (twoPointBoundaryFlux) {
      std::vector<char>   face_open(nExteriorElementBoundaries_global, 0);
      std::vector<double> pbc_num(nNodes_tp, 0.0), pbc_den(nNodes_tp, 0.0);
      std::vector<double> zbc_num(nNodes_tp, 0.0), zbc_den(nNodes_tp, 0.0);
      for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
        bool open = !isSeepageFace.data()[ebNE];
        for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++)
          open = open && isDOFBoundary_u.data()[ebNE * nQuadraturePoints_elementBoundary + kb];
        if (!open) continue;
        face_open[ebNE] = 1;
        const proteus_index_t ebN = exteriorElementBoundariesArray.data()[ebNE];
        const proteus_index_t eN  = elementBoundaryElementsArray.data()[ebN * 2 + 0];
        const int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
        for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
          const proteus_index_t ebNE_kb = ebNE * nQuadraturePoints_elementBoundary + kb;
          const int ebN_local_kb = ebN_local * nQuadraturePoints_elementBoundary + kb;
          double jac_b[nSpace * nSpace], jacDet_b, jacInv_b[nSpace * nSpace];
          double boundaryJac_bb[nSpace * (nSpace - 1)], metricTensor_bb[(nSpace - 1) * (nSpace - 1)];
          double metricTensorDetSqrt_bb, normal_bb[3], x_bb, y_bb, z_bb;
          ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
              mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
              mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(),
              jac_b, jacDet_b, jacInv_b, boundaryJac_bb, metricTensor_bb,
              metricTensorDetSqrt_bb, normal_ref.data(), normal_bb, x_bb, y_bb, z_bb);
          const double dS_bb = metricTensorDetSqrt_bb * dS_ref.data()[kb];
          for (int a = 0; a < nDOF_trial_element; a++) {
            const double w = u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + a] * dS_bb;
            const proteus_index_t gv = u_l2g.data()[eN * nDOF_trial_element + a];
            pbc_num[gv] += ebqe_bc_u_ext.data()[ebNE_kb] * w;
            pbc_den[gv] += w;
            if (isDOFBoundary_n.data()[ebNE_kb]) {
              zbc_num[gv] += ebqe_bc_u_n_ext.data()[ebNE_kb] * w;
              zbc_den[gv] += w;
            }
          }
        }
      }
      for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
        if (!face_open[ebNE]) continue;
        const proteus_index_t ebN = exteriorElementBoundariesArray.data()[ebNE];
        const proteus_index_t eN  = elementBoundaryElementsArray.data()[ebN * 2 + 0];
        const int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
        const int mat_f = elementMaterialTypes.data()[eN];
        double vol_e = 0.0;
        for (int k = 0; k < nQuadraturePoints_element; k++) {
          double jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], x_e, y_e, z_e;
          ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(),
                                      mesh_trial_ref.data(), mesh_grad_trial_ref.data(),
                                      jac, jacDet, jacInv, x_e, y_e, z_e);
          vol_e += std::fabs(jacDet) * dV_ref.data()[k];
        }
        double area_f = 0.0, normal_f[3] = {0.0, 0.0, 0.0};
        double w_a[nDOF_trial_element], gset_a[nDOF_trial_element];
        for (int a = 0; a < nDOF_trial_element; a++) { w_a[a] = 0.0; gset_a[a] = 0.0; }
        bool co2_set = true;
        for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
          const proteus_index_t ebNE_kb = ebNE * nQuadraturePoints_elementBoundary + kb;
          const int ebN_local_kb = ebN_local * nQuadraturePoints_elementBoundary + kb;
          double jac_b[nSpace * nSpace], jacDet_b, jacInv_b[nSpace * nSpace];
          double boundaryJac_bb[nSpace * (nSpace - 1)], metricTensor_bb[(nSpace - 1) * (nSpace - 1)];
          double metricTensorDetSqrt_bb, normal_bb[3], x_bb, y_bb, z_bb;
          ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
              mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
              mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(),
              jac_b, jacDet_b, jacInv_b, boundaryJac_bb, metricTensor_bb,
              metricTensorDetSqrt_bb, normal_ref.data(), normal_bb, x_bb, y_bb, z_bb);
          const double dS_bb = metricTensorDetSqrt_bb * dS_ref.data()[kb];
          area_f += dS_bb;
          for (int I = 0; I < nSpace; I++) normal_f[I] = normal_bb[I];   // affine face: constant
          const bool set_kb = !isDOFBoundary_n.data()[ebNE_kb] && isAdvectiveFluxBoundary_n.data()[ebNE_kb];
          co2_set = co2_set && set_kb;
          for (int a = 0; a < nDOF_trial_element; a++) {
            const double N_dS = u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + a] * dS_bb;
            w_a[a] += N_dS;
            if (set_kb) gset_a[a] += ebqe_bc_advectiveFlux_n_ext.data()[ebNE_kb] * N_dS;
          }
        }
        const double h_perp = nSpace * vol_e / area_f;
        double K_n = 0.0;
        for (int I = 0; I < nSpace; I++)
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++)
            K_n += normal_f[I] * KWs.data()[mat_f * nnz + ii] * normal_f[a_colind.data()[ii]];
        const double phi_f     = thetaR.data()[mat_f] + thetaSR.data()[mat_f];
        const double Se_trap_f = 1.0 - S_gr.data()[mat_f] / (1.0 - thetaR.data()[mat_f] / phi_f);
        const double cg_f      = krn_end.data()[mat_f] / mu_n;
        for (int a = 0; a < nDOF_trial_element; a++) {
          if (w_a[a] <= 0.0) continue;                    // the vertex not on this face
          const proteus_index_t i = u_l2g.data()[eN * nDOF_trial_element + a];
          // two_point_length L > 0: T_b = w 2 K_n L / h_perp^2 (O(h^2) gap to the outside state)
          const double T_b  = w_a[a] * 2.0 * K_n / h_perp * (twoPointLength > 0.0 ? twoPointLength / h_perp : 1.0);
          const double p_i  = u_dof.data()[i];
          const double p_bc = pbc_num[i] / pbc_den[i];
          const double z_in = (zbc_den[i] > 0.0) ? zbc_num[i] / zbc_den[i] : 0.0;
          // node i (outflow state) and the exterior state E (inflow state, data)
          const NodeClosure Ci = evaluateNodeClosure(
              alpha.data()[mat_f], n.data()[mat_f], thetaR.data()[mat_f], thetaSR.data()[mat_f],
              bc_Se_min.data()[mat_f], Se_trap_f, cg_f, p_i, u_dof_n.data()[i],
              false, 0.0, 0.0, 0.0, false, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
          const NodeClosure E = evaluateNodeClosure(
              alpha.data()[mat_f], n.data()[mat_f], thetaR.data()[mat_f], thetaSR.data()[mat_f],
              bc_Se_min.data()[mat_f], Se_trap_f, cg_f, p_bc, z_in,
              false, 0.0, 0.0, 0.0, false, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
          const double pc_E   = (E.S_g > 0.0) ? E.pc : 0.0;
          const double dPhi_a = p_bc - p_i;
          const double dPhi_g = (p_bc + pc_E) - (p_i + Ci.pc);
          const bool   out_a  = (dPhi_a < 0.0), out_g = (dPhi_g < 0.0);
          const double lam_a_up = out_a ? Ci.lam_a : E.lam_a;
          const double lwa_up   = out_a ? Ci.lwa   : E.lwa;
          const double lam_g_up = out_g ? Ci.lam_g : E.lam_g;
          const double lwg_up   = out_g ? Ci.lwg   : E.lwg;
          const double B_c = T_b * (lam_g_up * dPhi_g + lam_a_up * dPhi_a);
          const double B_w = T_b * (lwg_up   * dPhi_g + lwa_up   * dPhi_a);
          globalResidual.data()[offset_u + stride_u * i] -= B_w;
          double B_c_applied;
          if (co2_set) {
            B_c_applied = -gset_a[a];
            globalResidual.data()[offset_n + stride_n * i] += gset_a[a];
          } else {
            B_c_applied = B_c;
            globalResidual.data()[offset_n + stride_n * i] -= B_c;
          }
          if (have_bf) {
            boundary_flux_node.data()[i]             += B_c_applied;
            boundary_flux_node.data()[nNodes_tp + i] += B_w;
          }
        }
      }
    }
  }

  void calculateJacobian(arguments_dict &args)
  {
    proteus::pyarray<double> &mesh_trial_ref            = args.array<double>("mesh_trial_ref");
    proteus::pyarray<double> &mesh_grad_trial_ref       = args.array<double>("mesh_grad_trial_ref");
    proteus::pyarray<double> &mesh_dof                  = args.array<double>("mesh_dof");
    proteus::pyarray<double> &mesh_velocity_dof         = args.array<double>("mesh_velocity_dof");
    double               MOVING_DOMAIN             = args.scalar<double>("MOVING_DOMAIN");
    proteus::pyarray<proteus_index_t>    &mesh_l2g                  = args.array<proteus_index_t>("mesh_l2g");
    proteus::pyarray<double> &dV_ref                    = args.array<double>("dV_ref");
    proteus::pyarray<double> &u_trial_ref               = args.array<double>("u_trial_ref");
    proteus::pyarray<double> &u_grad_trial_ref          = args.array<double>("u_grad_trial_ref");
    proteus::pyarray<double> &u_test_ref                = args.array<double>("u_test_ref");
    proteus::pyarray<double> &u_grad_test_ref           = args.array<double>("u_grad_test_ref");
    proteus::pyarray<double> &mesh_trial_trace_ref      = args.array<double>("mesh_trial_trace_ref");
    proteus::pyarray<double> &mesh_grad_trial_trace_ref = args.array<double>("mesh_grad_trial_trace_ref");
    proteus::pyarray<double> &dS_ref                    = args.array<double>("dS_ref");
    proteus::pyarray<double> &u_trial_trace_ref         = args.array<double>("u_trial_trace_ref");
    proteus::pyarray<double> &u_grad_trial_trace_ref    = args.array<double>("u_grad_trial_trace_ref");
    proteus::pyarray<double> &u_test_trace_ref          = args.array<double>("u_test_trace_ref");
    proteus::pyarray<double> &u_grad_test_trace_ref     = args.array<double>("u_grad_test_trace_ref");
    proteus::pyarray<double> &normal_ref                = args.array<double>("normal_ref");
    proteus::pyarray<double> &boundaryJac_ref           = args.array<double>("boundaryJac_ref");
    proteus_index_t                  nElements_global          = args.scalar<proteus_index_t>("nElements_global");
    proteus::pyarray<double> &ebqe_penalty_ext          = args.array<double>("ebqe_penalty_ext");
    proteus::pyarray<int>    &elementMaterialTypes      = args.array<int>("elementMaterialTypes");
    proteus::pyarray<int>    &isSeepageFace             = args.array<int>("isSeepageFace");
    proteus::pyarray<proteus_csr_index_t>    &a_rowptr                  = args.array<proteus_csr_index_t>("a_rowptr");
    proteus::pyarray<proteus_csr_index_t>    &a_colind                  = args.array<proteus_csr_index_t>("a_colind");
    double               rho                       = args.scalar<double>("rho");
    double               beta                      = args.scalar<double>("beta");

    /////////////////////////////DENSITY COUPLING  >>>> USE rho from mprans model/////////////////////////
    proteus::pyarray<double> &q_rho                    = args.array<double>("q_rho");
    proteus::pyarray<double> &ebqe_rho                 = args.array<double>("ebqe_rho");
    //////////////////////////////////////////////////////////////////////////////////////////////////////
    // Stage 3b: gas-side kinetic dissolution sink reads (residual-only at
    // this stage; the Jacobian contribution -d(R_diss)/du_n is small
    // (proportional to k_d * dt) and we approximate it as zero in the
    // initial port -- Newton recovers it through outer iteration since the
    // sink is also bounded.  Promote to a proper Jacobian contribution if
    // Newton stalls in the FluidFlower setup.
    proteus::pyarray<double> &c_dof_jac                = args.array<double>("c_dof");
    const double         k_d_jac                  = args.scalar<double>("k_d");
    const double         c_sat_jac                = args.scalar<double>("c_sat");

    proteus::pyarray<double> &gravity                   = args.array<double>("gravity");
    proteus::pyarray<double> &alpha                     = args.array<double>("alpha");
    proteus::pyarray<double> &n                         = args.array<double>("n");
    proteus::pyarray<double> &thetaR                    = args.array<double>("thetaR");
    proteus::pyarray<double> &thetaSR                   = args.array<double>("thetaSR");
    proteus::pyarray<double> &KWs                       = args.array<double>("KWs");
    proteus::pyarray<double> &krn_end                   = args.array<double>("krn_end");
    proteus::pyarray<double> &S_gr                      = args.array<double>("S_gr");
    proteus::pyarray<double> &bc_Se_min                 = args.array<double>("bc_Se_min");
    double               mu_n                      = args.scalar<double>("mu_n");
    const double         Dm                        = args.scalar<double>("Dm");   // aqueous diffusion [m^2/s]
    const double         Dm_g                      = args.scalar<double>("Dm_g"); // gas diffusion [m^2/s]
    double               useMetrics                = args.scalar<double>("useMetrics");
    double               alphaBDF                  = args.scalar<double>("alphaBDF");
    int                  lag_shockCapturing        = args.scalar<int>("lag_shockCapturing");
    double               shockCapturingDiffusion   = args.scalar<double>("shockCapturingDiffusion");
    // VMS
    double               VMS                                        = args.scalar<double>("VMS");
    proteus::pyarray<proteus_index_t>    &u_l2g                                      = args.array<proteus_index_t>("u_l2g");
    proteus::pyarray<double> &elementDiameter                            = args.array<double>("elementDiameter");
    proteus::pyarray<double> &u_dof                                      = args.array<double>("u_dof");
    // component-1 saturation DOFs (needed by the gas-eq
    // Jacobian element loop appended at the end of this function).
    proteus::pyarray<double> &u_dof_n                                    = args.array<double>("u_dof_n");
    proteus::pyarray<double> &velocity                                   = args.array<double>("velocity");
    proteus::pyarray<double> &q_m_betaBDF                                = args.array<double>("q_m_betaBDF");
    proteus::pyarray<double> &cfl                                        = args.array<double>("cfl");
    proteus::pyarray<double> &q_numDiff_u                                = args.array<double>("q_numDiff_u");
    proteus::pyarray<double> &q_numDiff_u_last                           = args.array<double>("q_numDiff_u_last");
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_u_u                          = args.array<proteus_csr_index_t>("csrRowIndeces_u_u");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_u_u                       = args.array<proteus_csr_index_t>("csrColumnOffsets_u_u");
    proteus::pyarray<double> &globalJacobian                             = args.array<double>("globalJacobian");
    // component-1 (S_n) Jacobian args. Used by
    // the dedicated component-1 element loop appended at the end of this
    // function. (1,1) block is the consistent mass matrix / dt; (0,1) and
    // (1,0) cross-blocks are zero in Step 1.
    const double         dt_n                                       = args.scalar<double>("dt");
    // gas-phase density (linear EOS rho_n*p_n/p_ref_n when p_ref_n>0,
    // constant rho_n otherwise). c_n = drho_n/dp_n is constant for the
    // linear EOS and drives the new (1,1)/(1,0) compressibility terms.
    const double         rho_n                                      = args.scalar<double>("rho_n");
    const double         p_ref_n                                    = args.scalar<double>("p_ref_n");
    const bool           rho_n_compressible                         = (p_ref_n > 0.0);
    const double         c_n                                        = rho_n_compressible ? (rho_n / p_ref_n) : 0.0;
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_n_n                          = args.array<proteus_csr_index_t>("csrRowIndeces_n_n");
    // (1,0) cross-block CSR maps for the gas-eq diffusion
    // against grad u_w. Currently allocated by the framework but unused by
    // the C++ assembly - 3c.2/3c.3 will write into them.
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_n_w                          = args.array<proteus_csr_index_t>("csrRowIndeces_n_w");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_n_n                       = args.array<proteus_csr_index_t>("csrColumnOffsets_n_n");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_n_w                       = args.array<proteus_csr_index_t>("csrColumnOffsets_n_w");
    // Exterior-boundary CSR column offsets for the comp-1 boundary Jacobian
    // loop ported from calculateResidual_entropy_viscosity (STAB=0 comp-1
    // Dirichlet enforcement). Added to getJacobian's argsDict in Python.
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_eb_n_n                    = args.array<proteus_csr_index_t>("csrColumnOffsets_eb_n_n");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_eb_n_w                    = args.array<proteus_csr_index_t>("csrColumnOffsets_eb_n_w");
    // (0,1) cross-block CSR maps for the wetting eq.
    //   J_{wv,ij} = (dm/du_n)*N_i*N_j + (df/du_n)*grad N_i*N_j
    //               + (da/du_n)*grad u_w*grad N_i*N_j
    // The wetting equation row index is offset_u + stride_u * dof, and the column
    // index is offset_n + stride_n * dof.
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_w_n                          = args.array<proteus_csr_index_t>("csrRowIndeces_w_n");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_w_n                       = args.array<proteus_csr_index_t>("csrColumnOffsets_w_n");
    // (0,1) cross-block boundary CSR for the wetting-eq
    // exterior-flux Jacobian.
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_eb_w_n                    = args.array<proteus_csr_index_t>("csrColumnOffsets_eb_w_n");
    // PSK closure selector for evaluateCoefficients (read from argsDict).
    PSK_TYPE_member = args.scalar<int>("PSK_TYPE");
    immiscible_member = (args.scalar<int>("immiscible") != 0);
    T_C_member        = args.scalar<double>("T_C");      // temperature [degC] from input
    proteus_index_t                  nExteriorElementBoundaries_global          = args.scalar<proteus_index_t>("nExteriorElementBoundaries_global");
    proteus::pyarray<proteus_index_t>    &exteriorElementBoundariesArray             = args.array<proteus_index_t>("exteriorElementBoundariesArray");
    proteus::pyarray<proteus_index_t>    &elementBoundaryElementsArray               = args.array<proteus_index_t>("elementBoundaryElementsArray");
    proteus::pyarray<int>    &elementBoundaryLocalElementBoundariesArray = args.array<int>("elementBoundaryLocalElementBoundariesArray");
    proteus::pyarray<double> &ebqe_velocity_ext                          = args.array<double>("ebqe_velocity_ext");
    proteus::pyarray<int>    &isDOFBoundary_u                            = args.array<int>("isDOFBoundary_u");
    proteus::pyarray<double> &ebqe_bc_u_ext                              = args.array<double>("ebqe_bc_u_ext");
    // component-1 (S_n) boundary arrays.
    proteus::pyarray<int>    &isDOFBoundary_n                            = args.array<int>("isDOFBoundary_n");
    proteus::pyarray<double> &ebqe_bc_u_n_ext                            = args.array<double>("ebqe_bc_u_n_ext");
    proteus::pyarray<int>    &isFluxBoundary_u                           = args.array<int>("isFluxBoundary_u");
    proteus::pyarray<double> &ebqe_bc_flux_ext                           = args.array<double>("ebqe_bc_flux_ext");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_eb_u_u                    = args.array<proteus_csr_index_t>("csrColumnOffsets_eb_u_u");
    int                  LUMPED_MASS_MATRIX                         = args.scalar<int>("LUMPED_MASS_MATRIX");
    // Open p-Dirichlet boundary (m_comp_co2.NumericalFlux): two-point pass at the end.
    const int twoPointBoundaryFlux = args.scalar<int>("twoPointBoundaryFlux");
    const double twoPointLength    = args.scalar<double>("twoPointLength");   // T_b scaling
    proteus::pyarray<int>    &isAdvectiveFluxBoundary_n                  = args.array<int>("isAdvectiveFluxBoundary_n");
    assert(a_rowptr.data()[nSpace] == nnz);
    assert(a_rowptr.data()[nSpace] == nSpace);
    double Ct_sge = 4.0;

    //
    //loop over elements to compute volume integrals and load them into the element Jacobians and global Jacobian
    //
    for (proteus_index_t eN = 0; eN < nElements_global; eN++) {
      double elementJacobian_u_u[nDOF_test_element][nDOF_trial_element];
      // (0,1) cross-block element storage.
      double elementJacobian_u_n[nDOF_test_element][nDOF_trial_element];
      for (int i = 0; i < nDOF_test_element; i++) {
        for (int j = 0; j < nDOF_trial_element; j++) {
          elementJacobian_u_u[i][j] = 0.0;
          elementJacobian_u_n[i][j] = 0.0;
        }
      }
      for (int k = 0; k < nQuadraturePoints_element; k++) {
        proteus_index_t eN_k                  = eN * nQuadraturePoints_element + k, //index to a scalar at a quadrature point
          eN_k_nSpace             = eN_k * nSpace,
            eN_nDOF_trial_element = eN * nDOF_trial_element; //index to a vector at a quadrature point

        //declare local storage
        double u = 0.0, grad_u[nSpace], m = 0.0, dm = 0.0, f[nSpace], df[nSpace], a[nnz], da[nnz], as[nnz], m_t = 0.0, dm_t = 0.0, dpdeResidual_u_u[nDOF_trial_element], Lstar_u[nDOF_test_element], dsubgridError_u_u[nDOF_trial_element], tau = 0.0, tau0 = 0.0, tau1 = 0.0, jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], u_grad_trial[nDOF_trial_element * nSpace], dV, u_test_dV[nDOF_test_element], u_grad_test_dV[nDOF_test_element * nSpace], x, y, z, xt, yt, zt, G[nSpace * nSpace], G_dd_G, tr_G;
        //
        //calculate solution and gradients at quadrature points
        //
        //get jacobian, etc for mapping reference element
        ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(), mesh_trial_ref.data(), mesh_grad_trial_ref.data(), jac, jacDet, jacInv, x, y, z);
        ck.calculateMappingVelocity_element(eN, k, mesh_velocity_dof.data(), mesh_l2g.data(), mesh_trial_ref.data(), xt, yt, zt);
        //get the physical integration weight
        dV = fabs(jacDet) * dV_ref.data()[k];
        ck.calculateG(jacInv, G, G_dd_G, tr_G);
        //get the trial function gradients
        ck.gradTrialFromRef(&u_grad_trial_ref.data()[k * nDOF_trial_element * nSpace], jacInv, u_grad_trial);
        //get the solution
        ck.valFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], &u_trial_ref.data()[k * nDOF_trial_element], u);
        //get the solution gradients
        ck.gradFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], u_grad_trial, grad_u);
        //precalculate test function products with integration weights
        for (int j = 0; j < nDOF_trial_element; j++) {
          u_test_dV[j] = u_test_ref.data()[k * nDOF_trial_element + j] * dV;
          for (int I = 0; I < nSpace; I++) {
            u_grad_test_dV[j * nSpace + I] = u_grad_trial[j * nSpace + I] * dV; //cek warning won't work for Petrov-Galerkin
          }
        }
        //
        // Compositional (p,z) H2O-equation Jacobian (P3c).  Residual:
        //   R^w_i = (phi*N*(1-z))_t * N_i dV + VMS num.diff - F_0.gradN_i dV,
        //   F_0 = rho_g*(1-Y)*u_g + rho_a*(1-X)*u_a.  Differentiate wrt the
        //   primaries p=u_w (->(0,0)) and z=u_n (->(0,1)) and their gradients,
        //   chain-ruled through the analytic flash.  FD-verified in
        //   flux_jac_test.cpp.  (u is p, grad_u is grad p at this QP.)
        //
        const int    mat_eN0     = elementMaterialTypes.data()[eN];
        const double alpha_eN0   = alpha.data()[mat_eN0];
        const double n_vg_eN0    = n.data()[mat_eN0];
        const double krn_end_eN0 = krn_end.data()[mat_eN0];
        const double *KWs_eN0    = &KWs.data()[mat_eN0 * nnz];
        const double phi_eN0     = thetaR.data()[mat_eN0] + thetaSR.data()[mat_eN0];
        const double S_wr_loc0   = thetaR.data()[mat_eN0] / phi_eN0;
        const double one_m_Sr0   = 1.0 - S_wr_loc0;
        const double Se_trap_L1547 = 1.0 - S_gr.data()[mat_eN0] / one_m_Sr0;  // gas-only residual trapping
        double u_n_qp = 0.0, grad_u_n[nSpace];
        ck.valFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_ref.data()[k * nDOF_trial_element], u_n_qp);
        ck.gradFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial, grad_u_n);
        const double p_cl0 = fmax(u, 1.0e2);
        ::m_comp_co2::flash::FlashState fs0 =
            ::m_comp_co2::flash::flashPZ(p_cl0, u_n_qp, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        const double S_g0 = fs0.S_g, Sa0 = 1.0 - S_g0;
        // accumulation m_0 = phi*N*(1-z), N = rho_g*S_g + rho_a*S_a:
        const double N0     = fs0.rho_g*S_g0 + fs0.rho_a*Sa0;
        const double dN0_dp = fs0.drho_g_dp*S_g0 + fs0.rho_g*fs0.dS_g_dp
                            + fs0.drho_a_dp*Sa0   - fs0.rho_a*fs0.dS_g_dp;
        const double dN0_dz = fs0.drho_g_dz*S_g0 + fs0.rho_g*fs0.dS_g_dz
                            + fs0.drho_a_dz*Sa0   - fs0.rho_a*fs0.dS_g_dz;
        const double dm0_dp = phi_eN0 * dN0_dp * (1.0 - u_n_qp);
        const double dm0_dz = phi_eN0 * (dN0_dz * (1.0 - u_n_qp) - N0);
        // wetting effective saturation from the flash saturation + (p,z) derivs.
        const double Se_raw0 = (Sa0 - S_wr_loc0) / one_m_Sr0;
        double Se_a0, dSe0_dp, dSe0_dz;
        if (Se_raw0 <= 0.0)      { Se_a0 = 0.0; dSe0_dp = 0.0; dSe0_dz = 0.0; }
        else if (Se_raw0 >= 1.0) { Se_a0 = 1.0; dSe0_dp = 0.0; dSe0_dz = 0.0; }
        else { Se_a0 = Se_raw0; dSe0_dp = -fs0.dS_g_dp/one_m_Sr0; dSe0_dz = -fs0.dS_g_dz/one_m_Sr0; }
        double KWr0=0.0, DKWr0=0.0, thW0=0.0, DthW0=0.0, KNr0=0.0, DKNr0=0.0;
        double pc0=0.0, dpc_dSe0=0.0, d2pc0=0.0;
        if (PSK_TYPE_member == 1) {
          proteus::m_comp_co2::psk::bc_wetting_from_Se(Se_a0, alpha_eN0, n_vg_eN0,
              thetaR.data()[mat_eN0], thetaSR.data()[mat_eN0], thW0, DthW0, KWr0, DKWr0);
          proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se_a0, alpha_eN0, n_vg_eN0, KNr0, DKNr0, Se_trap_L1547);
          proteus::m_comp_co2::psk::bc_pc_from_Se(Se_a0, alpha_eN0, n_vg_eN0, bc_Se_min.data()[mat_eN0], pc0, dpc_dSe0, d2pc0);
        } else {
          proteus::m_comp_co2::psk::vgm_wetting_from_Se(Se_a0, alpha_eN0, n_vg_eN0,
              thetaR.data()[mat_eN0], thetaSR.data()[mat_eN0], thW0, DthW0, KWr0, DKWr0);
          proteus::m_comp_co2::psk::vgm_kr_nonwetting_from_Se(Se_a0, alpha_eN0, n_vg_eN0, KNr0, DKNr0, Se_trap_L1547);
          proteus::m_comp_co2::psk::vgm_pc_from_Se(Se_a0, alpha_eN0, n_vg_eN0, pc0, dpc_dSe0, d2pc0);
        }
        KNr0 *= krn_end_eN0;  DKNr0 *= krn_end_eN0;
        const double pcp0     = dpc_dSe0 / one_m_Sr0;            // pc'(S_a)
        const double dpcp0_dp = (d2pc0 / one_m_Sr0) * dSe0_dp;
        const double dpcp0_dz = (d2pc0 / one_m_Sr0) * dSe0_dz;
        const double dMm0 = ::m_comp_co2::eos::M_CO2_KG - ::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_g0 = fs0.Y*::m_comp_co2::eos::M_CO2_KG + (1.0-fs0.Y)*::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_a0 = fs0.X*::m_comp_co2::eos::M_CO2_KG + (1.0-fs0.X)*::m_comp_co2::eos::M_H2O_KG;
        const double rho_g_mass0 = fs0.rho_g*Mbar_g0, rho_a_mass0 = fs0.rho_a*Mbar_a0;
        const double drgm0_dp = fs0.drho_g_dp*Mbar_g0 + fs0.rho_g*fs0.dY_dp*dMm0;
        const double drgm0_dz =                          fs0.rho_g*fs0.dY_dz*dMm0;
        const double dram0_dp = fs0.drho_a_dp*Mbar_a0 + fs0.rho_a*fs0.dX_dp*dMm0;
        const double dram0_dz = fs0.drho_a_dz*Mbar_a0 + fs0.rho_a*fs0.dX_dz*dMm0;
        // H2O transport coefficients Ag=rho_g*(1-Y), Aa=rho_a*(1-X) + (p,z) derivs.
        const double Ag0 = fs0.rho_g*(1.0-fs0.Y), Aa0 = fs0.rho_a*(1.0-fs0.X);
        const double dAg0_dp = fs0.drho_g_dp*(1.0-fs0.Y) - fs0.rho_g*fs0.dY_dp;
        const double dAg0_dz =                            - fs0.rho_g*fs0.dY_dz;
        const double dAa0_dp = fs0.drho_a_dp*(1.0-fs0.X) - fs0.rho_a*fs0.dX_dp;
        const double dAa0_dz = fs0.drho_a_dz*(1.0-fs0.X) - fs0.rho_a*fs0.dX_dz;
        // per-direction Darcy velocities + value-block partials (gradients fixed).
        double ug0[nSpace], ua0[nSpace];
        double dug0_dp[nSpace], dug0_dz[nSpace], dua0_dp[nSpace], dua0_dz[nSpace];
        for (int I = 0; I < nSpace; I++) {
          double ugI=0.0, uaI=0.0, dugp=0.0, dugz=0.0, duap=0.0, duaz=0.0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
            const proteus_csr_index_t J = a_colind.data()[ii];
            const double Kii = KWs_eN0[ii];
            const double Mob_g = KNr0*Kii/mu_n, Mob_a = KWr0*Kii;
            const double dMobg_dp = (DKNr0*Kii/mu_n)*dSe0_dp, dMobg_dz = (DKNr0*Kii/mu_n)*dSe0_dz;
            const double dMoba_dp = (DKWr0*Kii)*dSe0_dp,        dMoba_dz = (DKWr0*Kii)*dSe0_dz;
            const double gJ = gravity.data()[J];
            const double gradSa = -(fs0.dS_g_dp*grad_u[J] + fs0.dS_g_dz*grad_u_n[J]);
            const double gp_a = grad_u[J] - rho_a_mass0*gJ;
            const double gp_g = grad_u[J] + pcp0*gradSa - rho_g_mass0*gJ;
            ugI -= Mob_g*gp_g;  uaI -= Mob_a*gp_a;
            const double dgradSa_dp = -(fs0.d2S_g_dp2 *grad_u[J] + fs0.d2S_g_dpdz*grad_u_n[J]);
            const double dgradSa_dz = -(fs0.d2S_g_dpdz*grad_u[J] + fs0.d2S_g_dz2 *grad_u_n[J]);
            const double dgpg_dp = dpcp0_dp*gradSa + pcp0*dgradSa_dp - drgm0_dp*gJ;
            const double dgpg_dz = dpcp0_dz*gradSa + pcp0*dgradSa_dz - drgm0_dz*gJ;
            dugp -= dMobg_dp*gp_g + Mob_g*dgpg_dp;
            dugz -= dMobg_dz*gp_g + Mob_g*dgpg_dz;
            duap -= dMoba_dp*gp_a + Mob_a*(-dram0_dp*gJ);
            duaz -= dMoba_dz*gp_a + Mob_a*(-dram0_dz*gJ);
          }
          ug0[I]=ugI; ua0[I]=uaI;
          dug0_dp[I]=dugp; dug0_dz[I]=dugz; dua0_dp[I]=duap; dua0_dz[I]=duaz;
        }
        // Aqueous diffusion (Dm > 0): F_0 += Fd, Fd = D grad X, D = phi S_a rho_a Dm,
        // grad X = X_p grad p + X_z grad z.  Value block (gradients fixed):
        //   dFd/dp = D_p grad X + D (X_pp grad p + X_pz grad z)   (same in z with X_pz, X_zz);
        // gradient block: dFd[I]/dgrad_p[J] = D X_p delta_IJ, dFd[I]/dgrad_z[J] = D X_z delta_IJ.
        double dFd0_dp[nSpace], dFd0_dz[nSpace];
        double D0 = 0.0;
        for (int I = 0; I < nSpace; I++) { dFd0_dp[I] = 0.0; dFd0_dz[I] = 0.0; }
        if (Dm > 0.0) {
          D0 = phi_eN0 * Sa0 * fs0.rho_a * Dm;
          const double D0_p = phi_eN0 * Dm * (Sa0 * fs0.drho_a_dp - fs0.dS_g_dp * fs0.rho_a);
          const double D0_z = phi_eN0 * Dm * (Sa0 * fs0.drho_a_dz - fs0.dS_g_dz * fs0.rho_a);
          for (int I = 0; I < nSpace; I++) {
            const double gX = fs0.dX_dp * grad_u[I] + fs0.dX_dz * grad_u_n[I];
            dFd0_dp[I] = D0_p * gX + D0 * (fs0.d2X_dp2  * grad_u[I] + fs0.d2X_dpdz * grad_u_n[I]);
            dFd0_dz[I] = D0_z * gX + D0 * (fs0.d2X_dpdz * grad_u[I] + fs0.d2X_dz2  * grad_u_n[I]);
          }
        }
        // Gas diffusion (Dm_g > 0): the same with Y and Dg = phi S_g rho_g(p) Dm_g.
        double Dg0 = 0.0;
        if (Dm_g > 0.0) {
          Dg0 = phi_eN0 * fs0.S_g * fs0.rho_g * Dm_g;
          const double Dg0_p = phi_eN0 * Dm_g * (fs0.S_g * fs0.drho_g_dp + fs0.dS_g_dp * fs0.rho_g);
          const double Dg0_z = phi_eN0 * Dm_g * fs0.dS_g_dz * fs0.rho_g;
          for (int I = 0; I < nSpace; I++) {
            const double gY = fs0.dY_dp * grad_u[I] + fs0.dY_dz * grad_u_n[I];
            dFd0_dp[I] += Dg0_p * gY + Dg0 * (fs0.d2Y_dp2  * grad_u[I] + fs0.d2Y_dpdz * grad_u_n[I]);
            dFd0_dz[I] += Dg0_z * gY + Dg0 * (fs0.d2Y_dpdz * grad_u[I] + fs0.d2Y_dz2  * grad_u_n[I]);
          }
        }
        // Assemble (0,0) [d/dp] and (0,1) [d/dz].
        //   dR^w_i/d(p_j) = alphaBDF*dm0/dp * N_j N_i dV
        //                 - [ (dF_0/dp)_val N_j + (dF_0/dgrad_p).gradN_j ].gradN_i dV
        //                 + VMS num.diff
        for (int i = 0; i < nDOF_test_element; i++) {
          const int i_nSpace = i * nSpace;
          double Sval_p = 0.0, Sval_z = 0.0;
          for (int I = 0; I < nSpace; I++) {
            const double gNiI = u_grad_trial[i_nSpace + I];
            Sval_p += (dAg0_dp*ug0[I] + Ag0*dug0_dp[I] + dAa0_dp*ua0[I] + Aa0*dua0_dp[I] + dFd0_dp[I]) * gNiI;
            Sval_z += (dAg0_dz*ug0[I] + Ag0*dug0_dz[I] + dAa0_dz*ua0[I] + Aa0*dua0_dz[I] + dFd0_dz[I]) * gNiI;
          }
          for (int j = 0; j < nDOF_trial_element; j++) {
            const int j_nSpace = j * nSpace;
            const double trial_j = u_trial_ref.data()[k * nDOF_trial_element + j];
            double Sgrad_p = 0.0, Sgrad_z = 0.0;
            if (Dm > 0.0 || Dm_g > 0.0) {
              double gNj_gNi = 0.0;
              for (int I = 0; I < nSpace; I++)
                gNj_gNi += u_grad_trial[j_nSpace + I] * u_grad_trial[i_nSpace + I];
              Sgrad_p += (D0 * fs0.dX_dp + Dg0 * fs0.dY_dp) * gNj_gNi;
              Sgrad_z += (D0 * fs0.dX_dz + Dg0 * fs0.dY_dz) * gNj_gNi;
            }
            for (int I = 0; I < nSpace; I++) {
              const double gNiI = u_grad_trial[i_nSpace + I];
              for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
                const proteus_csr_index_t J = a_colind.data()[ii];
                const double Kii = KWs_eN0[ii];
                const double Mob_g = KNr0*Kii/mu_n, Mob_a = KWr0*Kii;
                const double gNjJ = u_grad_trial[j_nSpace + J];
                const double dFdgp = Ag0*(-Mob_g*(1.0 - pcp0*fs0.dS_g_dp)) + Aa0*(-Mob_a);
                const double dFdgz = Ag0*(-Mob_g*(-pcp0*fs0.dS_g_dz));
                Sgrad_p += dFdgp * gNjJ * gNiI;
                Sgrad_z += dFdgz * gNjJ * gNiI;
              }
            }
            elementJacobian_u_u[i][j] += alphaBDF * dm0_dp * trial_j * u_test_dV[i];
            elementJacobian_u_u[i][j] -= (Sval_p * trial_j + Sgrad_p) * dV;
            elementJacobian_u_u[i][j] += VMS * ck.NumericalDiffusionJacobian(
                q_numDiff_u_last[eN_k], &u_grad_trial[j_nSpace], &u_grad_test_dV[i_nSpace]);
            elementJacobian_u_n[i][j] += alphaBDF * dm0_dz * trial_j * u_test_dV[i];
            elementJacobian_u_n[i][j] -= (Sval_z * trial_j + Sgrad_z) * dV;
          }
        }
      } //k
      //
      //load into element Jacobian into global Jacobian
      //
      for (int i = 0; i < nDOF_test_element; i++) {
        proteus_index_t eN_i = eN * nDOF_test_element + i;
        for (int j = 0; j < nDOF_trial_element; j++) {
          proteus_index_t eN_i_j = eN_i * nDOF_trial_element + j;
          globalJacobian.data()[csrRowIndeces_u_u[eN_i] + csrColumnOffsets_u_u[eN_i_j]] += elementJacobian_u_u[i][j];
          // load (0,1) cross-block coupling the wetting eq to S_n through
          // dm/du_n, df/du_n, da/du_n.
          globalJacobian.data()[csrRowIndeces_w_n.data()[eN_i] + csrColumnOffsets_w_n.data()[eN_i_j]] += elementJacobian_u_n[i][j];
        } //j
      } //i
    } //elements
    //
    //loop over exterior element boundaries to compute the surface integrals and load them into the global Jacobian
    //
    for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
      proteus_index_t ebN = exteriorElementBoundariesArray.data()[ebNE];
      proteus_index_t eN = elementBoundaryElementsArray.data()[ebN * 2 + 0], eN_nDOF_trial_element = eN * nDOF_trial_element;
        int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
      for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
        proteus_index_t ebNE_kb = ebNE * nQuadraturePoints_elementBoundary + kb, ebNE_kb_nSpace = ebNE_kb * nSpace;
        int ebN_local_kb = ebN_local * nQuadraturePoints_elementBoundary + kb, ebN_local_kb_nSpace = ebN_local_kb * nSpace;

        double u_ext = 0.0, grad_u_ext[nSpace], m_ext = 0.0, dm_ext = 0.0, f_ext[nSpace], df_ext[nSpace], a_ext[nnz], da_ext[nnz], as_ext[nnz], dflux_u_u_ext = 0.0, bc_u_ext = 0.0,
               //bc_grad_u_ext[nSpace],
          bc_m_ext = 0.0, bc_dm_ext = 0.0, bc_f_ext[nSpace], bc_df_ext[nSpace], bc_a_ext[nnz], bc_da_ext[nnz], bc_as_ext[nnz], fluxJacobian_u_u[nDOF_trial_element], jac_ext[nSpace * nSpace], jacDet_ext, jacInv_ext[nSpace * nSpace], boundaryJac[nSpace * (nSpace - 1)], metricTensor[(nSpace - 1) * (nSpace - 1)], metricTensorDetSqrt, dS, u_test_dS[nDOF_test_element], u_grad_trial_trace[nDOF_trial_element * nSpace], normal[3], x_ext, y_ext, z_ext, xt_ext, yt_ext, zt_ext, integralScaling, G[nSpace * nSpace], G_dd_G, tr_G;
        //
        //calculate the solution and gradients at quadrature points
        //
        ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb, mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(), mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(), jac_ext, jacDet_ext, jacInv_ext, boundaryJac, metricTensor, metricTensorDetSqrt,
                                            normal_ref.data(), normal, x_ext, y_ext, z_ext);
        ck.calculateMappingVelocity_elementBoundary(eN, ebN_local, kb, ebN_local_kb, mesh_velocity_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(), xt_ext, yt_ext, zt_ext, normal, boundaryJac, metricTensor, integralScaling);
        dS = ((1.0 - MOVING_DOMAIN) * metricTensorDetSqrt + MOVING_DOMAIN * integralScaling) * dS_ref.data()[kb];
        ck.calculateG(jacInv_ext, G, G_dd_G, tr_G);
        //compute shape and solution information
        //shape
        ck.gradTrialFromRef(&u_grad_trial_trace_ref.data()[ebN_local_kb_nSpace * nDOF_trial_element], jacInv_ext, u_grad_trial_trace);
        //solution and gradients
        ck.valFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element], u_ext);
        ck.gradFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], u_grad_trial_trace, grad_u_ext);
        //precalculate test function products with integration weights
        for (int j = 0; j < nDOF_trial_element; j++) { u_test_dS[j] = u_test_trace_ref.data()[ebN_local_kb * nDOF_test_element + j] * dS; }
        //
        //load the boundary values
        //
        bc_u_ext = isDOFBoundary_u.data()[ebNE_kb] * ebqe_bc_u_ext.data()[ebNE_kb] + (1 - isDOFBoundary_u.data()[ebNE_kb]) * u_ext;
        //
        //calculate the internal and external trace of the pde coefficients
        //
        double Kr, dKr, thetaW, thetaW_bc;
        const double rho_ext = ebqe_rho.data()[ebNE_kb];
        // Boundary closure for the wetting-equation Jacobian. (0,1) boundary
        // contribution is not assembled here.
        double dm_du_n_ext = 0.0, dkr_du_n_ext = 0.0;
        double df_du_n_ext[nSpace];
        double da_du_n_ext[nnz];
        double bc_dm_du_n = 0.0, bc_dkr_du_n = 0.0;
        double bc_df_du_n[nSpace];
        double bc_da_du_n[nnz];
        for (int I = 0; I < nSpace; I++) { df_du_n_ext[I] = 0.0; bc_df_du_n[I] = 0.0; }
        for (int ii = 0; ii < nnz; ii++)  { da_du_n_ext[ii] = 0.0; bc_da_du_n[ii] = 0.0; }
        // u_n_ext_qp & bc_u_n_ext_qp held at outer scope for the (0,1) boundary
        // Jacobian assembly below.
        double u_n_ext_qp_outer = 0.0;
        double bc_u_n_ext_qp_outer = 0.0;
        {
          double u_n_ext_qp = 0.0;
          ck.valFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                        &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element], u_n_ext_qp);
          const double bc_u_n_ext_qp = isDOFBoundary_n.data()[ebNE_kb] * ebqe_bc_u_n_ext.data()[ebNE_kb]
                                     + (1 - isDOFBoundary_n.data()[ebNE_kb]) * u_n_ext_qp;
          u_n_ext_qp_outer    = u_n_ext_qp;
          bc_u_n_ext_qp_outer = bc_u_n_ext_qp;
          evaluateCoefficients_from_Se(a_rowptr.data(), a_colind.data(), rho, rho_ext, beta, gravity.data(),
                                       alpha.data()[elementMaterialTypes.data()[eN]], n.data()[elementMaterialTypes.data()[eN]],
                                       thetaR.data()[elementMaterialTypes.data()[eN]], thetaSR.data()[elementMaterialTypes.data()[eN]],
                                       &KWs.data()[elementMaterialTypes.data()[eN] * nnz], u_ext, u_n_ext_qp,
                                       m_ext, dm_ext, dm_du_n_ext, f_ext, df_ext, df_du_n_ext, a_ext, da_ext, da_du_n_ext,
                                       as_ext, Kr, dKr, dkr_du_n_ext, thetaW);
          evaluateCoefficients_from_Se(a_rowptr.data(), a_colind.data(), rho, rho_ext, beta, gravity.data(),
                                       alpha.data()[elementMaterialTypes.data()[eN]], n.data()[elementMaterialTypes.data()[eN]],
                                       thetaR.data()[elementMaterialTypes.data()[eN]], thetaSR.data()[elementMaterialTypes.data()[eN]],
                                       &KWs.data()[elementMaterialTypes.data()[eN] * nnz], bc_u_ext, bc_u_n_ext_qp,
                                       bc_m_ext, bc_dm_ext, bc_dm_du_n, bc_f_ext, bc_df_ext, bc_df_du_n, bc_a_ext, bc_da_ext, bc_da_du_n,
                                       bc_as_ext, Kr, dKr, bc_dkr_du_n, thetaW_bc);
        }
        //
        // ===== P3c boundary: compositional comp-0 (H2O) flux Jacobian =====
        // d(flux_0)/d(p_j) -> fluxJacobian_u_u, d(flux_0)/d(z_j) -> fluxJacobian_u_n,
        // where flux_0 = F_0.n + penalty*(p - p_BC).  Mirrors the interior comp-0
        // flux Jacobian (grad N_i -> normal, + penalty*trial_j); the F_0 value/grad
        // partials are FD-verified (boundary0_test.cpp / flux_jac_test.cpp).
        // Nonzero only on Dirichlet-p faces; no-flow faces contribute 0.
        double fluxJacobian_u_n[nDOF_trial_element];
        for (int j = 0; j < nDOF_trial_element; j++) { fluxJacobian_u_u[j] = 0.0; fluxJacobian_u_n[j] = 0.0; }
        // With the two-point flux a p-Dirichlet point gets no trace/penalty flux
        // (matches the residual; the two-point pass at the end carries it).
        if (isDOFBoundary_u.data()[ebNE_kb] && !(twoPointBoundaryFlux && !isSeepageFace.data()[ebNE])) {
          double grad_u_n_ext[nSpace];
          ck.gradFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                         u_grad_trial_trace, grad_u_n_ext);
          const int    mat_b   = elementMaterialTypes.data()[eN];
          const double alpha_b = alpha.data()[mat_b];
          const double n_vg_b  = n.data()[mat_b];
          const double krn_end_b = krn_end.data()[mat_b];
          const double *KWs_b  = &KWs.data()[mat_b * nnz];
          const double phi_b   = thetaR.data()[mat_b] + thetaSR.data()[mat_b];
          const double S_wr_b  = thetaR.data()[mat_b] / phi_b;
          const double one_m_Sr_b = 1.0 - S_wr_b;
          const double Se_trap_L1775 = 1.0 - S_gr.data()[mat_b] / one_m_Sr_b;  // gas-only residual trapping
          const double p_clb   = fmax(u_ext, 1.0e2);
          ::m_comp_co2::flash::FlashState fsb =
              ::m_comp_co2::flash::flashPZ(p_clb, u_n_ext_qp_outer, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
          const double Sab = 1.0 - fsb.S_g;
          const double Se_rawb = (Sab - S_wr_b)/one_m_Sr_b;
          double Se_ab, dSeb_dp, dSeb_dz;
          if (Se_rawb<=0.0){Se_ab=0.0;dSeb_dp=0.0;dSeb_dz=0.0;}
          else if (Se_rawb>=1.0){Se_ab=1.0;dSeb_dp=0.0;dSeb_dz=0.0;}
          else {Se_ab=Se_rawb;dSeb_dp=-fsb.dS_g_dp/one_m_Sr_b;dSeb_dz=-fsb.dS_g_dz/one_m_Sr_b;}
          double KWrb=0,DKWrb=0,thWb=0,DthWb=0,KNrb=0,DKNrb=0,pcb=0,dpc_dSeb=0,d2pcb=0;
          if (PSK_TYPE_member == 1) {
            proteus::m_comp_co2::psk::bc_wetting_from_Se(Se_ab, alpha_b, n_vg_b, thetaR.data()[mat_b], thetaSR.data()[mat_b], thWb, DthWb, KWrb, DKWrb);
            proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se_ab, alpha_b, n_vg_b, KNrb, DKNrb, Se_trap_L1775);
            proteus::m_comp_co2::psk::bc_pc_from_Se(Se_ab, alpha_b, n_vg_b, bc_Se_min.data()[mat_b], pcb, dpc_dSeb, d2pcb);
          } else {
            proteus::m_comp_co2::psk::vgm_wetting_from_Se(Se_ab, alpha_b, n_vg_b, thetaR.data()[mat_b], thetaSR.data()[mat_b], thWb, DthWb, KWrb, DKWrb);
            proteus::m_comp_co2::psk::vgm_kr_nonwetting_from_Se(Se_ab, alpha_b, n_vg_b, KNrb, DKNrb, Se_trap_L1775);
            proteus::m_comp_co2::psk::vgm_pc_from_Se(Se_ab, alpha_b, n_vg_b, pcb, dpc_dSeb, d2pcb);
          }
          KNrb *= krn_end_b; DKNrb *= krn_end_b;
          const double pcpb     = dpc_dSeb / one_m_Sr_b;
          const double dpcpb_dp = (d2pcb / one_m_Sr_b) * dSeb_dp;
          const double dpcpb_dz = (d2pcb / one_m_Sr_b) * dSeb_dz;
          const double dMmb = ::m_comp_co2::eos::M_CO2_KG - ::m_comp_co2::eos::M_H2O_KG;
          const double Mbar_gb = fsb.Y*::m_comp_co2::eos::M_CO2_KG + (1.0-fsb.Y)*::m_comp_co2::eos::M_H2O_KG;
          const double Mbar_ab = fsb.X*::m_comp_co2::eos::M_CO2_KG + (1.0-fsb.X)*::m_comp_co2::eos::M_H2O_KG;
          const double rgmb = fsb.rho_g*Mbar_gb, ramb = fsb.rho_a*Mbar_ab;
          const double drgmb_dp = fsb.drho_g_dp*Mbar_gb + fsb.rho_g*fsb.dY_dp*dMmb;
          const double drgmb_dz =                          fsb.rho_g*fsb.dY_dz*dMmb;
          const double dramb_dp = fsb.drho_a_dp*Mbar_ab + fsb.rho_a*fsb.dX_dp*dMmb;
          const double dramb_dz = fsb.drho_a_dz*Mbar_ab + fsb.rho_a*fsb.dX_dz*dMmb;
          const double Agb = fsb.rho_g*(1.0-fsb.Y), Aab = fsb.rho_a*(1.0-fsb.X);
          const double dAgb_dp = fsb.drho_g_dp*(1.0-fsb.Y) - fsb.rho_g*fsb.dY_dp;
          const double dAgb_dz =                            - fsb.rho_g*fsb.dY_dz;
          const double dAab_dp = fsb.drho_a_dp*(1.0-fsb.X) - fsb.rho_a*fsb.dX_dp;
          const double dAab_dz = fsb.drho_a_dz*(1.0-fsb.X) - fsb.rho_a*fsb.dX_dz;
          double ugb[nSpace], uab[nSpace], dugb_dp[nSpace], dugb_dz[nSpace], duab_dp[nSpace], duab_dz[nSpace];
          for (int I=0;I<nSpace;I++){
            double ugI=0,uaI=0,dugp=0,dugz=0,duap=0,duaz=0;
            for (proteus_csr_index_t ii = a_rowptr.data()[I];ii<a_rowptr.data()[I+1];ii++){
              const proteus_csr_index_t J=a_colind.data()[ii];
              const double Kii=KWs_b[ii];
              const double Mob_g=KNrb*Kii/mu_n, Mob_a=KWrb*Kii;
              const double dMobg_dp=(DKNrb*Kii/mu_n)*dSeb_dp, dMobg_dz=(DKNrb*Kii/mu_n)*dSeb_dz;
              const double dMoba_dp=(DKWrb*Kii)*dSeb_dp, dMoba_dz=(DKWrb*Kii)*dSeb_dz;
              const double gJ=gravity.data()[J];
              const double gradSa=-(fsb.dS_g_dp*grad_u_ext[J]+fsb.dS_g_dz*grad_u_n_ext[J]);
              const double gp_a=grad_u_ext[J]-ramb*gJ;
              const double gp_g=grad_u_ext[J]+pcpb*gradSa-rgmb*gJ;
              ugI-=Mob_g*gp_g; uaI-=Mob_a*gp_a;
              const double dgradSa_dp=-(fsb.d2S_g_dp2*grad_u_ext[J]+fsb.d2S_g_dpdz*grad_u_n_ext[J]);
              const double dgradSa_dz=-(fsb.d2S_g_dpdz*grad_u_ext[J]+fsb.d2S_g_dz2*grad_u_n_ext[J]);
              const double dgpg_dp=dpcpb_dp*gradSa+pcpb*dgradSa_dp-drgmb_dp*gJ;
              const double dgpg_dz=dpcpb_dz*gradSa+pcpb*dgradSa_dz-drgmb_dz*gJ;
              dugp-=dMobg_dp*gp_g+Mob_g*dgpg_dp;
              dugz-=dMobg_dz*gp_g+Mob_g*dgpg_dz;
              duap-=dMoba_dp*gp_a+Mob_a*(-dramb_dp*gJ);
              duaz-=dMoba_dz*gp_a+Mob_a*(-dramb_dz*gJ);
            }
            ugb[I]=ugI;uab[I]=uaI;dugb_dp[I]=dugp;dugb_dz[I]=dugz;duab_dp[I]=duap;duab_dz[I]=duaz;
          }
          const double penb = ebqe_penalty_ext.data()[ebNE_kb];
          for (int j=0;j<nDOF_trial_element;j++){
            const int j_nSpace = j*nSpace;
            const double trial_j = u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + j];
            double accp=0.0, accz=0.0;
            for (int I=0;I<nSpace;I++){
              const double nI = normal[I];
              const double valp = dAgb_dp*ugb[I]+Agb*dugb_dp[I]+dAab_dp*uab[I]+Aab*duab_dp[I];
              const double valz = dAgb_dz*ugb[I]+Agb*dugb_dz[I]+dAab_dz*uab[I]+Aab*duab_dz[I];
              double gradp=0.0, gradz=0.0;
              for (proteus_csr_index_t ii = a_rowptr.data()[I];ii<a_rowptr.data()[I+1];ii++){
                const proteus_csr_index_t J=a_colind.data()[ii];
                const double Kii=KWs_b[ii];
                const double Mob_g=KNrb*Kii/mu_n, Mob_a=KWrb*Kii;
                const double gNjJ = u_grad_trial_trace[j_nSpace + J];
                const double dFdgp = Agb*(-Mob_g*(1.0 - pcpb*fsb.dS_g_dp)) + Aab*(-Mob_a);
                const double dFdgz = Agb*(-Mob_g*(-pcpb*fsb.dS_g_dz));
                gradp += dFdgp*gNjJ;
                gradz += dFdgz*gNjJ;
              }
              accp += nI*(valp*trial_j + gradp);
              accz += nI*(valz*trial_j + gradz);
            }
            fluxJacobian_u_u[j] = accp + penb*trial_j;
            fluxJacobian_u_n[j] = accz;
          }
        }
        //
        //update the global Jacobian from the flux Jacobian
        //
        for (int i = 0; i < nDOF_test_element; i++) {
          proteus_index_t eN_i = eN * nDOF_test_element + i;
          for (int j = 0; j < nDOF_trial_element; j++) {
            proteus_index_t ebN_i_j = ebN * 4 * nDOF_test_X_trial_element + i * nDOF_trial_element + j;
            globalJacobian.data()[csrRowIndeces_u_u[eN_i] + csrColumnOffsets_eb_u_u[ebN_i_j]] += fluxJacobian_u_u[j] * u_test_dS[i];
            // (0,1) cross-block boundary contribution (nonzero only on
            // Dirichlet faces for u_w).
            globalJacobian.data()[csrRowIndeces_w_n.data()[eN_i] + csrColumnOffsets_eb_w_n.data()[ebN_i_j]] += fluxJacobian_u_n[j] * u_test_dS[i];
          } //j
        } //i
      } //kb
    } //ebNE

    // ============================================================================
    // Compositional (p,z) component-1 (CO2) Jacobian -- accumulation + component
    // molar flux F_1 = rho_g*Y*u_g + rho_a*X*u_a, all flash-derived.  u_w = p,
    // u_n = z (overall CO2 mole fraction; NOT a saturation).
    //
    //   m_1 = phi*N*z,  N = rho_g*S_g + rho_a*S_a   (S_g, rho_a, rho_g from flash)
    //
    //   J_(1,1)[i,j] = dm_1/dz/dt * N_i N_j dV
    //                - [ (dF_1/dz)_val N_j + (dF_1/dgrad_z).gradN_j ].gradN_i dV
    //   J_(1,0)[i,j] = dm_1/dp/dt * N_i N_j dV
    //                - [ (dF_1/dp)_val N_j + (dF_1/dgrad_p).gradN_j ].gradN_i dV
    //
    // (0,1) cross-block (wetting eq dependence on z) is assembled in the element
    // loop above.  Per-QP flux partials FD-verified in flux_jac_test.cpp.
    // ============================================================================
    for (proteus_index_t eN = 0; eN < nElements_global; eN++) {
      const int    mat_eN    = elementMaterialTypes.data()[eN];
      const double phi_eN    = thetaR.data()[mat_eN] + thetaSR.data()[mat_eN];
      const double alpha_eN  = alpha.data()[mat_eN];
      const double krn_end_eN = krn_end.data()[mat_eN];
      const double n_vg_eN   = n.data()[mat_eN];
      const double *KWs_eN   = &KWs.data()[mat_eN * nnz];
      // dm_n_du_n is no longer hoisted: ρ_n depends on the Newton iterate
      // through the linear EOS, so phi*ρ_n*S_n derivative is QP-local.
      double elementJacobian_n_n[nDOF_test_element][nDOF_trial_element];
      double elementJacobian_n_w[nDOF_test_element][nDOF_trial_element];
      for (int i = 0; i < nDOF_test_element; i++)
        for (int j = 0; j < nDOF_trial_element; j++) {
          elementJacobian_n_n[i][j] = 0.0;
          elementJacobian_n_w[i][j] = 0.0;
        }
      for (int k = 0; k < nQuadraturePoints_element; k++) {
        const proteus_index_t eN_k = eN * nQuadraturePoints_element + k;
        const proteus_index_t eN_nDOF_trial_element = eN * nDOF_trial_element;
        double jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], x_q, y_q, z_q;
        ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(),
                                    mesh_trial_ref.data(), mesh_grad_trial_ref.data(),
                                    jac, jacDet, jacInv, x_q, y_q, z_q);
        const double dV = std::fabs(jacDet) * dV_ref.data()[k];
        // Trial gradients in physical coords.
        double u_grad_trial_qp[nDOF_trial_element * nSpace];
        ck.gradTrialFromRef(&u_grad_trial_ref.data()[k * nDOF_trial_element * nSpace],
                            jacInv, u_grad_trial_qp);
        // Saturation u_n at QP.
        double u_n = 0.0;
        ck.valFromDOF(u_dof_n.data(),
                      &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_ref.data()[k * nDOF_trial_element], u_n);
        // Wetting-pressure value (for linear EOS) and gradient at QP.
        double u_w_qp = 0.0;
        ck.valFromDOF(u_dof.data(),
                      &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_ref.data()[k * nDOF_trial_element], u_w_qp);
        double grad_u_w[nSpace];
        ck.gradFromDOF(u_dof.data(),
                       &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial_qp, grad_u_w);
        // Step 3d: saturation gradient at QP for the capillary diffusion term.
        double grad_u_n[nSpace];
        ck.gradFromDOF(u_dof_n.data(),
                       &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial_qp, grad_u_n);
        // =====================================================================
        // Compositional (p,z) CO2-equation Jacobian (P3c). The flux is the
        // component molar flux F_1 = rho_g*Y*u_g + rho_a*X*u_a assembled in the
        // residual; here we differentiate it (and the accumulation m_1=phi*N*z)
        // wrt the primaries (p=u_w, z=u_n) AND their gradients, chain-ruled
        // through the analytic flash.  Formulas FD-verified in flux_jac_test.cpp.
        // =====================================================================
        const double p_cl_j = fmax(u_w_qp, 1.0e2);
        ::m_comp_co2::flash::FlashState fs_j =
            ::m_comp_co2::flash::flashPZ(p_cl_j, u_n, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        const double S_g_j   = fs_j.S_g, Sa_j = 1.0 - S_g_j;
        // accumulation m_1 = phi*N*z, N = rho_g*S_g + rho_a*S_a:
        const double N_j     = fs_j.rho_g*S_g_j + fs_j.rho_a*Sa_j;
        const double dN_dp_j = fs_j.drho_g_dp*S_g_j + fs_j.rho_g*fs_j.dS_g_dp
                             + fs_j.drho_a_dp*Sa_j   - fs_j.rho_a*fs_j.dS_g_dp;
        const double dN_dz_j = fs_j.drho_g_dz*S_g_j + fs_j.rho_g*fs_j.dS_g_dz
                             + fs_j.drho_a_dz*Sa_j   - fs_j.rho_a*fs_j.dS_g_dz;
        const double dm_n_du_n = phi_eN * (dN_dz_j * u_n + N_j);   // d m_1/dz
        const double dm_n_du_w = phi_eN * (dN_dp_j * u_n);          // d m_1/dp
        // wetting effective saturation from the FLASH saturation + (p,z) derivs.
        const double S_wr_loc     = thetaR.data()[mat_eN] / phi_eN;
        const double one_m_Sr_loc = 1.0 - S_wr_loc;
        const double Se_trap_L1965 = 1.0 - S_gr.data()[mat_eN] / one_m_Sr_loc;  // gas-only residual trapping
        const double Se_raw_j = (Sa_j - S_wr_loc) / one_m_Sr_loc;
        double Se_a, dSe_dp, dSe_dz;
        if (Se_raw_j <= 0.0)      { Se_a = 0.0; dSe_dp = 0.0; dSe_dz = 0.0; }
        else if (Se_raw_j >= 1.0) { Se_a = 1.0; dSe_dp = 0.0; dSe_dz = 0.0; }
        else { Se_a = Se_raw_j; dSe_dp = -fs_j.dS_g_dp/one_m_Sr_loc; dSe_dz = -fs_j.dS_g_dz/one_m_Sr_loc; }
        double KWr_a=0.0, DKWr_a=0.0, thW_a=0.0, DthW_a=0.0, KNr_a=0.0, DKNr_a=0.0;
        double pc_a=0.0, dpc_dSe_a=0.0, d2pc_a=0.0;
        if (PSK_TYPE_member == 1) {
          proteus::m_comp_co2::psk::bc_wetting_from_Se(Se_a, alpha_eN, n_vg_eN,
              thetaR.data()[mat_eN], thetaSR.data()[mat_eN], thW_a, DthW_a, KWr_a, DKWr_a);
          proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se_a, alpha_eN, n_vg_eN, KNr_a, DKNr_a, Se_trap_L1965);
          proteus::m_comp_co2::psk::bc_pc_from_Se(Se_a, alpha_eN, n_vg_eN, bc_Se_min.data()[mat_eN], pc_a, dpc_dSe_a, d2pc_a);
        } else {
          proteus::m_comp_co2::psk::vgm_wetting_from_Se(Se_a, alpha_eN, n_vg_eN,
              thetaR.data()[mat_eN], thetaSR.data()[mat_eN], thW_a, DthW_a, KWr_a, DKWr_a);
          proteus::m_comp_co2::psk::vgm_kr_nonwetting_from_Se(Se_a, alpha_eN, n_vg_eN, KNr_a, DKNr_a, Se_trap_L1965);
          proteus::m_comp_co2::psk::vgm_pc_from_Se(Se_a, alpha_eN, n_vg_eN, pc_a, dpc_dSe_a, d2pc_a);
        }
        KNr_a *= krn_end_eN;  DKNr_a *= krn_end_eN;
        const double pcp_a   = dpc_dSe_a / one_m_Sr_loc;            // pc'(S_a)
        const double dpcp_dp = (d2pc_a / one_m_Sr_loc) * dSe_dp;    // d pc'(S_a)/dp
        const double dpcp_dz = (d2pc_a / one_m_Sr_loc) * dSe_dz;
        // mass densities for gravity (molar density * mean molar mass) + derivs.
        const double dMm = ::m_comp_co2::eos::M_CO2_KG - ::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_g = fs_j.Y*::m_comp_co2::eos::M_CO2_KG + (1.0-fs_j.Y)*::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_a = fs_j.X*::m_comp_co2::eos::M_CO2_KG + (1.0-fs_j.X)*::m_comp_co2::eos::M_H2O_KG;
        const double rho_g_mass = fs_j.rho_g*Mbar_g, rho_a_mass = fs_j.rho_a*Mbar_a;
        const double drgm_dp = fs_j.drho_g_dp*Mbar_g + fs_j.rho_g*fs_j.dY_dp*dMm;
        const double drgm_dz =                          fs_j.rho_g*fs_j.dY_dz*dMm;
        const double dram_dp = fs_j.drho_a_dp*Mbar_a + fs_j.rho_a*fs_j.dX_dp*dMm;
        const double dram_dz = fs_j.drho_a_dz*Mbar_a + fs_j.rho_a*fs_j.dX_dz*dMm;
        // CO2 transport coefficients Ag=rho_g*Y, Aa=rho_a*X + (p,z) derivatives.
        const double Ag = fs_j.rho_g*fs_j.Y, Aa = fs_j.rho_a*fs_j.X;
        const double dAg_dp = fs_j.drho_g_dp*fs_j.Y + fs_j.rho_g*fs_j.dY_dp;
        const double dAg_dz =                          fs_j.rho_g*fs_j.dY_dz;
        const double dAa_dp = fs_j.drho_a_dp*fs_j.X + fs_j.rho_a*fs_j.dX_dp;
        const double dAa_dz = fs_j.drho_a_dz*fs_j.X + fs_j.rho_a*fs_j.dX_dz;
        // per-direction Darcy velocities ug[I], ua[I] + their value-block partials
        // (gradients held fixed). Mobilities carry the 1/mu_n (gas) factor.
        double ug[nSpace], ua[nSpace];
        double dug_dp[nSpace], dug_dz[nSpace], dua_dp[nSpace], dua_dz[nSpace];
        for (int I = 0; I < nSpace; I++) {
          double ugI=0.0, uaI=0.0, dugp=0.0, dugz=0.0, duap=0.0, duaz=0.0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
            const proteus_csr_index_t J = a_colind.data()[ii];
            const double Kii = KWs_eN[ii];
            const double Mob_g = KNr_a*Kii/mu_n, Mob_a = KWr_a*Kii;
            const double dMobg_dp = (DKNr_a*Kii/mu_n)*dSe_dp, dMobg_dz = (DKNr_a*Kii/mu_n)*dSe_dz;
            const double dMoba_dp = (DKWr_a*Kii)*dSe_dp,        dMoba_dz = (DKWr_a*Kii)*dSe_dz;
            const double gJ = gravity.data()[J];
            const double gradSa = -(fs_j.dS_g_dp*grad_u_w[J] + fs_j.dS_g_dz*grad_u_n[J]);
            const double gp_a = grad_u_w[J] - rho_a_mass*gJ;
            const double gp_g = grad_u_w[J] + pcp_a*gradSa - rho_g_mass*gJ;
            ugI -= Mob_g*gp_g;  uaI -= Mob_a*gp_a;
            const double dgradSa_dp = -(fs_j.d2S_g_dp2 *grad_u_w[J] + fs_j.d2S_g_dpdz*grad_u_n[J]);
            const double dgradSa_dz = -(fs_j.d2S_g_dpdz*grad_u_w[J] + fs_j.d2S_g_dz2 *grad_u_n[J]);
            const double dgpg_dp = dpcp_dp*gradSa + pcp_a*dgradSa_dp - drgm_dp*gJ;
            const double dgpg_dz = dpcp_dz*gradSa + pcp_a*dgradSa_dz - drgm_dz*gJ;
            dugp -= dMobg_dp*gp_g + Mob_g*dgpg_dp;
            dugz -= dMobg_dz*gp_g + Mob_g*dgpg_dz;
            duap -= dMoba_dp*gp_a + Mob_a*(-dram_dp*gJ);
            duaz -= dMoba_dz*gp_a + Mob_a*(-dram_dz*gJ);
          }
          ug[I]=ugI; ua[I]=uaI;
          dug_dp[I]=dugp; dug_dz[I]=dugz; dua_dp[I]=duap; dua_dz[I]=duaz;
        }
        // (Kinetic R_diss dissolution sink removed -- dissolution is now handled
        // thermodynamically by the inline flash, so there is no sink Jacobian.)
        // Assemble per (i, j).  Residual:  R^c_i = m_1_t*N_i*dV - F_1.gradN_i*dV.
        // Flux Jacobian (chain rule through the flash):
        //   dR^c_i/d(z_j) = -[ (dF_1/dz)_val * N_j + (dF_1/dgrad_z) . gradN_j ] . gradN_i dV  -> (1,1)
        //   dR^c_i/d(p_j) = -[ (dF_1/dp)_val * N_j + (dF_1/dgrad_p) . gradN_j ] . gradN_i dV  -> (1,0)
        // Aqueous diffusion (Dm > 0): F_1 -= D grad X, D = phi S_a rho_a Dm -- the
        // negative of the H2O block's terms (see the comp-0 Jacobian).
        double dFd1_dp[nSpace], dFd1_dz[nSpace];
        double D1 = 0.0;
        for (int I = 0; I < nSpace; I++) { dFd1_dp[I] = 0.0; dFd1_dz[I] = 0.0; }
        if (Dm > 0.0) {
          D1 = phi_eN * Sa_j * fs_j.rho_a * Dm;
          const double D1_p = phi_eN * Dm * (Sa_j * fs_j.drho_a_dp - fs_j.dS_g_dp * fs_j.rho_a);
          const double D1_z = phi_eN * Dm * (Sa_j * fs_j.drho_a_dz - fs_j.dS_g_dz * fs_j.rho_a);
          for (int I = 0; I < nSpace; I++) {
            const double gX = fs_j.dX_dp * grad_u_w[I] + fs_j.dX_dz * grad_u_n[I];
            dFd1_dp[I] = -(D1_p * gX + D1 * (fs_j.d2X_dp2  * grad_u_w[I] + fs_j.d2X_dpdz * grad_u_n[I]));
            dFd1_dz[I] = -(D1_z * gX + D1 * (fs_j.d2X_dpdz * grad_u_w[I] + fs_j.d2X_dz2  * grad_u_n[I]));
          }
        }
        // Gas diffusion (Dm_g > 0): F_1 -= Dg grad Y, Dg = phi S_g rho_g(p) Dm_g.
        double Dg1 = 0.0;
        if (Dm_g > 0.0) {
          Dg1 = phi_eN * fs_j.S_g * fs_j.rho_g * Dm_g;
          const double Dg1_p = phi_eN * Dm_g * (fs_j.S_g * fs_j.drho_g_dp + fs_j.dS_g_dp * fs_j.rho_g);
          const double Dg1_z = phi_eN * Dm_g * fs_j.dS_g_dz * fs_j.rho_g;
          for (int I = 0; I < nSpace; I++) {
            const double gY = fs_j.dY_dp * grad_u_w[I] + fs_j.dY_dz * grad_u_n[I];
            dFd1_dp[I] -= Dg1_p * gY + Dg1 * (fs_j.d2Y_dp2  * grad_u_w[I] + fs_j.d2Y_dpdz * grad_u_n[I]);
            dFd1_dz[I] -= Dg1_z * gY + Dg1 * (fs_j.d2Y_dpdz * grad_u_w[I] + fs_j.d2Y_dz2  * grad_u_n[I]);
          }
        }
        for (int i = 0; i < nDOF_test_element; i++) {
          const double test_i = u_test_ref.data()[k * nDOF_test_element + i];
          // value-block scalars: sum_I (dF_1/dval) * gradN_i[I]   (val = p, z)
          double Sval_p = 0.0, Sval_z = 0.0;
          for (int I = 0; I < nSpace; I++) {
            const double gNiI = u_grad_trial_qp[i * nSpace + I];
            Sval_p += (dAg_dp*ug[I] + Ag*dug_dp[I] + dAa_dp*ua[I] + Aa*dua_dp[I] + dFd1_dp[I]) * gNiI;
            Sval_z += (dAg_dz*ug[I] + Ag*dug_dz[I] + dAa_dz*ua[I] + Aa*dua_dz[I] + dFd1_dz[I]) * gNiI;
          }
          for (int j = 0; j < nDOF_trial_element; j++) {
            const double trial_j = u_trial_ref.data()[k * nDOF_trial_element + j];
            // gradient-block scalars: sum_{I,ii} (dF_1[I]/dgrad_var[J]) gradN_j[J] gradN_i[I]
            double Sgrad_p = 0.0, Sgrad_z = 0.0;
            if (Dm > 0.0 || Dm_g > 0.0) {
              double gNj_gNi = 0.0;
              for (int I = 0; I < nSpace; I++)
                gNj_gNi += u_grad_trial_qp[j * nSpace + I] * u_grad_trial_qp[i * nSpace + I];
              Sgrad_p -= (D1 * fs_j.dX_dp + Dg1 * fs_j.dY_dp) * gNj_gNi;
              Sgrad_z -= (D1 * fs_j.dX_dz + Dg1 * fs_j.dY_dz) * gNj_gNi;
            }
            for (int I = 0; I < nSpace; I++) {
              const double gNiI = u_grad_trial_qp[i * nSpace + I];
              for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
                const proteus_csr_index_t J = a_colind.data()[ii];
                const double Kii = KWs_eN[ii];
                const double Mob_g = KNr_a*Kii/mu_n, Mob_a = KWr_a*Kii;
                const double gNjJ = u_grad_trial_qp[j * nSpace + J];
                // d ug[I]/d grad_p[J] = -Mob_g*(1 - pcp*dSg_dp); d ua[I]/d grad_p[J] = -Mob_a
                const double dFdgp = Ag*(-Mob_g*(1.0 - pcp_a*fs_j.dS_g_dp)) + Aa*(-Mob_a);
                // d ug[I]/d grad_z[J] = -Mob_g*(-pcp*dSg_dz); d ua[I]/d grad_z[J] = 0
                const double dFdgz = Ag*(-Mob_g*(-pcp_a*fs_j.dS_g_dz));
                Sgrad_p += dFdgp * gNjJ * gNiI;
                Sgrad_z += dFdgz * gNjJ * gNiI;
              }
            }
            // (1,1): accumulation (implicit BDF) + CO2 flux d/dz.
            elementJacobian_n_n[i][j] += (dm_n_du_n * test_i * trial_j * dV) / dt_n;
            elementJacobian_n_n[i][j] -= (Sval_z * trial_j + Sgrad_z) * dV;
            // (1,0): accumulation d/dp + CO2 flux d/dp.
            elementJacobian_n_w[i][j] += (dm_n_du_w * test_i * trial_j * dV) / dt_n;
            elementJacobian_n_w[i][j] -= (Sval_p * trial_j + Sgrad_p) * dV;
          }
        }
      }
      for (int i = 0; i < nDOF_test_element; i++) {
        const proteus_index_t eN_i = eN * nDOF_test_element + i;
        for (int j = 0; j < nDOF_trial_element; j++) {
          const proteus_index_t eN_i_j = eN_i * nDOF_trial_element + j;
          globalJacobian.data()[csrRowIndeces_n_n.data()[eN_i] + csrColumnOffsets_n_n.data()[eN_i_j]]
              += elementJacobian_n_n[i][j];
          globalJacobian.data()[csrRowIndeces_n_w.data()[eN_i] + csrColumnOffsets_n_w.data()[eN_i_j]]
              += elementJacobian_n_w[i][j];
        }
      }
    }

    // ============================================================================
    // Comp-1 (CO2 / z) exterior boundary Jacobian -- STAB=0 path. COMPOSITIONAL.
    // Matching Jacobian for the compositional F_1.n boundary residual term in
    // calculateResidual. Mirrors the FD-verified interior comp-1 flux Jacobian
    // (~line 1942) chain-ruled through the analytic flash, with the interior
    // gradN_i replaced by the boundary normal n_I:
    //   (1,1): d(F_1.n)/dz  (value-block * trial_j + grad-block . gradN_j)
    //          + Nitsche penalty * trial_j   (Dirichlet faces only)
    //   (1,0): d(F_1.n)/dp  (value-block * trial_j + grad-block . gradN_j)
    // Gated on isDir_n: no-flow faces contribute nothing (matches the residual).
    // ============================================================================
    for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
      const proteus_index_t ebN = exteriorElementBoundariesArray.data()[ebNE];
      const proteus_index_t eN  = elementBoundaryElementsArray.data()[ebN * 2 + 0];
      const int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
      const proteus_index_t eN_nDOF_trial_element = eN * nDOF_trial_element;
      const int    mat_eN    = elementMaterialTypes.data()[eN];
      const double phi_eN    = thetaR.data()[mat_eN] + thetaSR.data()[mat_eN];
      const double alpha_eN  = alpha.data()[mat_eN];
      const double krn_end_eN = krn_end.data()[mat_eN];
      const double n_vg_eN   = n.data()[mat_eN];
      const double *KWs_eN   = &KWs.data()[mat_eN * nnz];
      const double S_wr_loc      = thetaR.data()[mat_eN] / phi_eN;
      const double one_m_Sr_loc  = 1.0 - S_wr_loc;
      const double Se_trap_L2110 = 1.0 - S_gr.data()[mat_eN] / one_m_Sr_loc;  // gas-only residual trapping

      double elementJacobian_n_n_eb[nDOF_test_element][nDOF_trial_element];
      double elementJacobian_n_w_eb[nDOF_test_element][nDOF_trial_element];
      for (int i = 0; i < nDOF_test_element; i++)
        for (int j = 0; j < nDOF_trial_element; j++) {
          elementJacobian_n_n_eb[i][j] = 0.0;
          elementJacobian_n_w_eb[i][j] = 0.0;
        }

      // Open p-Dirichlet face with the two-point flux: Jacobian in the pass below.
      if (twoPointBoundaryFlux && !isSeepageFace.data()[ebNE]) {
        bool face_open1 = true;
        for (int k2 = 0; k2 < nQuadraturePoints_elementBoundary; k2++)
          face_open1 = face_open1 && isDOFBoundary_u.data()[ebNE * nQuadraturePoints_elementBoundary + k2];
        if (face_open1) continue;
      }

      for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
        const proteus_index_t ebNE_kb            = ebNE * nQuadraturePoints_elementBoundary + kb;
        const int ebN_local_kb       = ebN_local * nQuadraturePoints_elementBoundary + kb;
        const int ebN_local_kb_nSpace = ebN_local_kb * nSpace;

        double jac_ext[nSpace * nSpace], jacDet_ext, jacInv_ext[nSpace * nSpace];
        double boundaryJac_b[nSpace * (nSpace - 1)];
        double metricTensor_b[(nSpace - 1) * (nSpace - 1)];
        double metricTensorDetSqrt_b, dS_eb, normal_b[3];
        double xt_b, yt_b, zt_b, integralScaling_b;
        double x_eb, y_eb, z_eb;
        ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
            mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
            mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(),
            jac_ext, jacDet_ext, jacInv_ext, boundaryJac_b, metricTensor_b,
            metricTensorDetSqrt_b, normal_ref.data(), normal_b,
            x_eb, y_eb, z_eb);
        ck.calculateMappingVelocity_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
            mesh_velocity_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
            xt_b, yt_b, zt_b, normal_b, boundaryJac_b, metricTensor_b,
            integralScaling_b);
        dS_eb = ((1.0 - MOVING_DOMAIN) * metricTensorDetSqrt_b
                + MOVING_DOMAIN * integralScaling_b) * dS_ref.data()[kb];

        double u_grad_trial_trace_b[nDOF_trial_element * nSpace];
        ck.gradTrialFromRef(
            &u_grad_trial_trace_ref.data()[ebN_local_kb_nSpace * nDOF_trial_element],
            jacInv_ext, u_grad_trial_trace_b);
        double u_w_ext_b = 0.0, u_n_ext_b = 0.0;
        double grad_u_w_ext_b[nSpace], grad_u_n_ext_b[nSpace];
        ck.valFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element], u_w_ext_b);
        ck.valFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element], u_n_ext_b);
        ck.gradFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial_trace_b, grad_u_w_ext_b);
        ck.gradFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial_trace_b, grad_u_n_ext_b);

        // as the residual: consistent flux on p-Dirichlet points (weak path), plus
        // the z penalty where z is Dirichlet too; elsewhere a prescribed flux (data)
        const int    pDir_b   = !twoPointBoundaryFlux && isDOFBoundary_u.data()[ebNE_kb];
        const int    isDir_n  = pDir_b && isDOFBoundary_n.data()[ebNE_kb];
        const double penalty  = ebqe_penalty_ext.data()[ebNE_kb];

        // ====================================================================
        // P3c boundary (STAB=0): compositional comp-1 (CO2) flux Jacobian.
        // Matches the F_1.n residual boundary; mirrors the FD-verified interior
        // comp-1 Jacobian (~line 1942) chain-ruled through the analytic flash,
        // with the interior gradN_i replaced by the boundary normal n_I:
        //   (1,1) d(F_1.n)/dz  + Nitsche penalty * trial_j (Dirichlet faces),
        //   (1,0) d(F_1.n)/dp.
        // ====================================================================
        const double p_clb = fmax(u_w_ext_b, 1.0e2);
        ::m_comp_co2::flash::FlashState fsb =
            ::m_comp_co2::flash::flashPZ(p_clb, u_n_ext_b, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        const double Sa_b = 1.0 - fsb.S_g;
        const double Se_raw_b = (Sa_b - S_wr_loc) / one_m_Sr_loc;
        double Se_b, dSe_dp_b, dSe_dz_b;
        if (Se_raw_b <= 0.0)      { Se_b = 0.0; dSe_dp_b = 0.0; dSe_dz_b = 0.0; }
        else if (Se_raw_b >= 1.0) { Se_b = 1.0; dSe_dp_b = 0.0; dSe_dz_b = 0.0; }
        else { Se_b = Se_raw_b; dSe_dp_b = -fsb.dS_g_dp/one_m_Sr_loc; dSe_dz_b = -fsb.dS_g_dz/one_m_Sr_loc; }
        double KWr_b=0,DKWr_b=0,thW_b=0,DthW_b=0,KNr_b=0,DKNr_b=0,pc_b=0,dpc_dSe_b=0,d2pc_b=0;
        if (PSK_TYPE_member == 1) {
          proteus::m_comp_co2::psk::bc_wetting_from_Se(Se_b, alpha_eN, n_vg_eN, thetaR.data()[mat_eN], thetaSR.data()[mat_eN], thW_b, DthW_b, KWr_b, DKWr_b);
          proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se_b, alpha_eN, n_vg_eN, KNr_b, DKNr_b, Se_trap_L2110);
          proteus::m_comp_co2::psk::bc_pc_from_Se(Se_b, alpha_eN, n_vg_eN, bc_Se_min.data()[mat_eN], pc_b, dpc_dSe_b, d2pc_b);
        } else {
          proteus::m_comp_co2::psk::vgm_wetting_from_Se(Se_b, alpha_eN, n_vg_eN, thetaR.data()[mat_eN], thetaSR.data()[mat_eN], thW_b, DthW_b, KWr_b, DKWr_b);
          proteus::m_comp_co2::psk::vgm_kr_nonwetting_from_Se(Se_b, alpha_eN, n_vg_eN, KNr_b, DKNr_b, Se_trap_L2110);
          proteus::m_comp_co2::psk::vgm_pc_from_Se(Se_b, alpha_eN, n_vg_eN, pc_b, dpc_dSe_b, d2pc_b);
        }
        KNr_b *= krn_end_eN;  DKNr_b *= krn_end_eN;
        const double pcp_b     = dpc_dSe_b / one_m_Sr_loc;
        const double dpcp_dp_b = (d2pc_b / one_m_Sr_loc) * dSe_dp_b;
        const double dpcp_dz_b = (d2pc_b / one_m_Sr_loc) * dSe_dz_b;
        const double dMm_b = ::m_comp_co2::eos::M_CO2_KG - ::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_g_b = fsb.Y*::m_comp_co2::eos::M_CO2_KG + (1.0-fsb.Y)*::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_a_b = fsb.X*::m_comp_co2::eos::M_CO2_KG + (1.0-fsb.X)*::m_comp_co2::eos::M_H2O_KG;
        const double rho_g_mass_b = fsb.rho_g*Mbar_g_b, rho_a_mass_b = fsb.rho_a*Mbar_a_b;
        const double drgm_dp_b = fsb.drho_g_dp*Mbar_g_b + fsb.rho_g*fsb.dY_dp*dMm_b;
        const double drgm_dz_b =                          fsb.rho_g*fsb.dY_dz*dMm_b;
        const double dram_dp_b = fsb.drho_a_dp*Mbar_a_b + fsb.rho_a*fsb.dX_dp*dMm_b;
        const double dram_dz_b = fsb.drho_a_dz*Mbar_a_b + fsb.rho_a*fsb.dX_dz*dMm_b;
        const double Ag = fsb.rho_g*fsb.Y, Aa = fsb.rho_a*fsb.X;
        const double dAg_dp = fsb.drho_g_dp*fsb.Y + fsb.rho_g*fsb.dY_dp;
        const double dAg_dz =                        fsb.rho_g*fsb.dY_dz;
        const double dAa_dp = fsb.drho_a_dp*fsb.X + fsb.rho_a*fsb.dX_dp;
        const double dAa_dz = fsb.drho_a_dz*fsb.X + fsb.rho_a*fsb.dX_dz;
        double ug_b[nSpace], ua_b[nSpace];
        double dug_dp_b[nSpace], dug_dz_b[nSpace], dua_dp_b[nSpace], dua_dz_b[nSpace];
        for (int I = 0; I < nSpace; I++) {
          double ugI=0.0, uaI=0.0, dugp=0.0, dugz=0.0, duap=0.0, duaz=0.0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
            const proteus_csr_index_t J = a_colind.data()[ii];
            const double Kii = KWs_eN[ii];
            const double Mob_g = KNr_b*Kii/mu_n, Mob_a = KWr_b*Kii;
            const double dMobg_dp = (DKNr_b*Kii/mu_n)*dSe_dp_b, dMobg_dz = (DKNr_b*Kii/mu_n)*dSe_dz_b;
            const double dMoba_dp = (DKWr_b*Kii)*dSe_dp_b,        dMoba_dz = (DKWr_b*Kii)*dSe_dz_b;
            const double gJ = gravity.data()[J];
            const double gradSa = -(fsb.dS_g_dp*grad_u_w_ext_b[J] + fsb.dS_g_dz*grad_u_n_ext_b[J]);
            const double gp_a = grad_u_w_ext_b[J] - rho_a_mass_b*gJ;
            const double gp_g = grad_u_w_ext_b[J] + pcp_b*gradSa - rho_g_mass_b*gJ;
            ugI -= Mob_g*gp_g;  uaI -= Mob_a*gp_a;
            const double dgradSa_dp = -(fsb.d2S_g_dp2 *grad_u_w_ext_b[J] + fsb.d2S_g_dpdz*grad_u_n_ext_b[J]);
            const double dgradSa_dz = -(fsb.d2S_g_dpdz*grad_u_w_ext_b[J] + fsb.d2S_g_dz2 *grad_u_n_ext_b[J]);
            const double dgpg_dp = dpcp_dp_b*gradSa + pcp_b*dgradSa_dp - drgm_dp_b*gJ;
            const double dgpg_dz = dpcp_dz_b*gradSa + pcp_b*dgradSa_dz - drgm_dz_b*gJ;
            dugp -= dMobg_dp*gp_g + Mob_g*dgpg_dp;
            dugz -= dMobg_dz*gp_g + Mob_g*dgpg_dz;
            duap -= dMoba_dp*gp_a + Mob_a*(-dram_dp_b*gJ);
            duaz -= dMoba_dz*gp_a + Mob_a*(-dram_dz_b*gJ);
          }
          ug_b[I]=ugI; ua_b[I]=uaI;
          dug_dp_b[I]=dugp; dug_dz_b[I]=dugz; dua_dp_b[I]=duap; dua_dz_b[I]=duaz;
        }
        // value-block scalars dotted with the normal (interior gradN_i -> n_I).
        double Sval_p_b = 0.0, Sval_z_b = 0.0;
        for (int I = 0; I < nSpace; I++) {
          Sval_p_b += (dAg_dp*ug_b[I] + Ag*dug_dp_b[I] + dAa_dp*ua_b[I] + Aa*dua_dp_b[I]) * normal_b[I];
          Sval_z_b += (dAg_dz*ug_b[I] + Ag*dug_dz_b[I] + dAa_dz*ua_b[I] + Aa*dua_dz_b[I]) * normal_b[I];
        }
        // IIPG penalty scaled by the comp-1 diffusion magnitude a_n (frozen
        // coefficient) -- MUST match the residual loop in calculateResidual:
        // the total molar mobility, no Y, X weights.
        double Kw_rep = 0.0;
        for (int ii = 0; ii < nnz; ii++) Kw_rep = fmax(Kw_rep, fabs(KWs_eN[ii]));
        const double a_n_scale = (fsb.rho_g*KNr_b/mu_n + fsb.rho_a*KWr_b) * Kw_rep;
        const double pen_eff = penalty * a_n_scale;

        for (int i = 0; i < nDOF_test_element; i++) {
          const double test_i_dS = u_test_trace_ref.data()[
              ebN_local_kb * nDOF_test_element + i] * dS_eb;
          for (int j = 0; j < nDOF_trial_element; j++) {
            const double trial_j_b = u_trial_trace_ref.data()[
                ebN_local_kb * nDOF_test_element + j];
            double Sgrad_p_b = 0.0, Sgrad_z_b = 0.0;
            for (int I = 0; I < nSpace; I++) {
              for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
                const proteus_csr_index_t J = a_colind.data()[ii];
                const double Kii = KWs_eN[ii];
                const double Mob_g = KNr_b*Kii/mu_n, Mob_a = KWr_b*Kii;
                const double gNjJ = u_grad_trial_trace_b[j * nSpace + J];
                const double dFdgp = Ag*(-Mob_g*(1.0 - pcp_b*fsb.dS_g_dp)) + Aa*(-Mob_a);
                const double dFdgz = Ag*(-Mob_g*(-pcp_b*fsb.dS_g_dz));
                Sgrad_p_b += dFdgp * gNjJ * normal_b[I];
                Sgrad_z_b += dFdgz * gNjJ * normal_b[I];
              }
            }
            double jac_nn = Sval_z_b * trial_j_b + Sgrad_z_b;
            double jac_nw = Sval_p_b * trial_j_b + Sgrad_p_b;
            if (!pDir_b) {
              jac_nn = 0.0;                 // prescribed flux or no flow: data
              jac_nw = 0.0;
            } else if (isDir_n) {
              jac_nn += pen_eff * trial_j_b;
            }
            elementJacobian_n_n_eb[i][j] += jac_nn * test_i_dS;
            elementJacobian_n_w_eb[i][j] += jac_nw * test_i_dS;
          }
        }
      } // kb

      for (int i = 0; i < nDOF_test_element; i++) {
        const proteus_index_t eN_i = eN * nDOF_test_element + i;
        for (int j = 0; j < nDOF_trial_element; j++) {
          const proteus_index_t ebN_i_j = ebN * 4 * nDOF_test_X_trial_element
                            + i * nDOF_trial_element + j;
          globalJacobian.data()[csrRowIndeces_n_n.data()[eN_i]
              + csrColumnOffsets_eb_n_n.data()[ebN_i_j]] += elementJacobian_n_n_eb[i][j];
          globalJacobian.data()[csrRowIndeces_n_w.data()[eN_i]
              + csrColumnOffsets_eb_n_w.data()[ebN_i_j]] += elementJacobian_n_w_eb[i][j];
        }
      }
    } // ebNE

    // ============================================================================
    // Open p-Dirichlet boundary, STAB=0: Jacobian of the two-point pass at the end
    // of calculateResidual (same faces, weights and states).  B depends only on
    // (p_i, z_i); p_BC, z_BC and the exterior state are data, so only the (i, i)
    // entry of each block gets a term, reached through the face element's own
    // vertex a (test = trial = a):
    //   dB/dv = T_b sum_alpha [ lam_up dDPhi_alpha/dv + 1[out_alpha] dlam_i/dv DPhi_alpha ]
    //   dDPhi_a/dp = -1,  dDPhi_g/dp = -1 - dpc_i/dp,  dDPhi_g/dz = -dpc_i/dz
    // ============================================================================
    if (twoPointBoundaryFlux) {
      const proteus_index_t nNodes_tp = u_dof_n.size();
      std::vector<char>   face_open(nExteriorElementBoundaries_global, 0);
      std::vector<double> pbc_num(nNodes_tp, 0.0), pbc_den(nNodes_tp, 0.0);
      std::vector<double> zbc_num(nNodes_tp, 0.0), zbc_den(nNodes_tp, 0.0);
      for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
        bool open = !isSeepageFace.data()[ebNE];
        for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++)
          open = open && isDOFBoundary_u.data()[ebNE * nQuadraturePoints_elementBoundary + kb];
        if (!open) continue;
        face_open[ebNE] = 1;
        const proteus_index_t ebN = exteriorElementBoundariesArray.data()[ebNE];
        const proteus_index_t eN  = elementBoundaryElementsArray.data()[ebN * 2 + 0];
        const int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
        for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
          const proteus_index_t ebNE_kb = ebNE * nQuadraturePoints_elementBoundary + kb;
          const int ebN_local_kb = ebN_local * nQuadraturePoints_elementBoundary + kb;
          double jac_b[nSpace * nSpace], jacDet_b, jacInv_b[nSpace * nSpace];
          double boundaryJac_bb[nSpace * (nSpace - 1)], metricTensor_bb[(nSpace - 1) * (nSpace - 1)];
          double metricTensorDetSqrt_bb, normal_bb[3], x_bb, y_bb, z_bb;
          ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
              mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
              mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(),
              jac_b, jacDet_b, jacInv_b, boundaryJac_bb, metricTensor_bb,
              metricTensorDetSqrt_bb, normal_ref.data(), normal_bb, x_bb, y_bb, z_bb);
          const double dS_bb = metricTensorDetSqrt_bb * dS_ref.data()[kb];
          for (int a = 0; a < nDOF_trial_element; a++) {
            const double w = u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + a] * dS_bb;
            const proteus_index_t gv = u_l2g.data()[eN * nDOF_trial_element + a];
            pbc_num[gv] += ebqe_bc_u_ext.data()[ebNE_kb] * w;
            pbc_den[gv] += w;
            if (isDOFBoundary_n.data()[ebNE_kb]) {
              zbc_num[gv] += ebqe_bc_u_n_ext.data()[ebNE_kb] * w;
              zbc_den[gv] += w;
            }
          }
        }
      }
      for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
        if (!face_open[ebNE]) continue;
        const proteus_index_t ebN = exteriorElementBoundariesArray.data()[ebNE];
        const proteus_index_t eN  = elementBoundaryElementsArray.data()[ebN * 2 + 0];
        const int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
        const int mat_f = elementMaterialTypes.data()[eN];
        double vol_e = 0.0;
        for (int k = 0; k < nQuadraturePoints_element; k++) {
          double jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], x_e, y_e, z_e;
          ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(),
                                      mesh_trial_ref.data(), mesh_grad_trial_ref.data(),
                                      jac, jacDet, jacInv, x_e, y_e, z_e);
          vol_e += std::fabs(jacDet) * dV_ref.data()[k];
        }
        double area_f = 0.0, normal_f[3] = {0.0, 0.0, 0.0};
        double w_a[nDOF_trial_element];
        for (int a = 0; a < nDOF_trial_element; a++) w_a[a] = 0.0;
        bool co2_set = true;
        for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
          const proteus_index_t ebNE_kb = ebNE * nQuadraturePoints_elementBoundary + kb;
          const int ebN_local_kb = ebN_local * nQuadraturePoints_elementBoundary + kb;
          double jac_b[nSpace * nSpace], jacDet_b, jacInv_b[nSpace * nSpace];
          double boundaryJac_bb[nSpace * (nSpace - 1)], metricTensor_bb[(nSpace - 1) * (nSpace - 1)];
          double metricTensorDetSqrt_bb, normal_bb[3], x_bb, y_bb, z_bb;
          ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
              mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
              mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(),
              jac_b, jacDet_b, jacInv_b, boundaryJac_bb, metricTensor_bb,
              metricTensorDetSqrt_bb, normal_ref.data(), normal_bb, x_bb, y_bb, z_bb);
          const double dS_bb = metricTensorDetSqrt_bb * dS_ref.data()[kb];
          area_f += dS_bb;
          for (int I = 0; I < nSpace; I++) normal_f[I] = normal_bb[I];
          co2_set = co2_set && !isDOFBoundary_n.data()[ebNE_kb] && isAdvectiveFluxBoundary_n.data()[ebNE_kb];
          for (int a = 0; a < nDOF_trial_element; a++)
            w_a[a] += u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + a] * dS_bb;
        }
        const double h_perp = nSpace * vol_e / area_f;
        double K_n = 0.0;
        for (int I = 0; I < nSpace; I++)
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++)
            K_n += normal_f[I] * KWs.data()[mat_f * nnz + ii] * normal_f[a_colind.data()[ii]];
        const double phi_f     = thetaR.data()[mat_f] + thetaSR.data()[mat_f];
        const double Se_trap_f = 1.0 - S_gr.data()[mat_f] / (1.0 - thetaR.data()[mat_f] / phi_f);
        const double cg_f      = krn_end.data()[mat_f] / mu_n;
        for (int a = 0; a < nDOF_trial_element; a++) {
          if (w_a[a] <= 0.0) continue;
          const proteus_index_t i = u_l2g.data()[eN * nDOF_trial_element + a];
          // two_point_length L > 0: T_b = w 2 K_n L / h_perp^2 (O(h^2) gap to the outside state)
          const double T_b  = w_a[a] * 2.0 * K_n / h_perp * (twoPointLength > 0.0 ? twoPointLength / h_perp : 1.0);
          const double p_i  = u_dof.data()[i];
          const double p_bc = pbc_num[i] / pbc_den[i];
          const double z_in = (zbc_den[i] > 0.0) ? zbc_num[i] / zbc_den[i] : 0.0;
          const NodeClosure Ci = evaluateNodeClosure(
              alpha.data()[mat_f], n.data()[mat_f], thetaR.data()[mat_f], thetaSR.data()[mat_f],
              bc_Se_min.data()[mat_f], Se_trap_f, cg_f, p_i, u_dof_n.data()[i],
              false, 0.0, 0.0, 0.0, false, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
          const NodeClosure E = evaluateNodeClosure(
              alpha.data()[mat_f], n.data()[mat_f], thetaR.data()[mat_f], thetaSR.data()[mat_f],
              bc_Se_min.data()[mat_f], Se_trap_f, cg_f, p_bc, z_in,
              false, 0.0, 0.0, 0.0, false, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
          const double pc_E   = (E.S_g > 0.0) ? E.pc : 0.0;
          const double dPhi_a = p_bc - p_i;
          const double dPhi_g = (p_bc + pc_E) - (p_i + Ci.pc);
          const bool   out_a  = (dPhi_a < 0.0), out_g = (dPhi_g < 0.0);
          const double lam_a_up = out_a ? Ci.lam_a : E.lam_a;
          const double lwa_up   = out_a ? Ci.lwa   : E.lwa;
          const double lam_g_up = out_g ? Ci.lam_g : E.lam_g;
          const double lwg_up   = out_g ? Ci.lwg   : E.lwg;
          const double ddPhia_dp = -1.0;
          const double ddPhig_dp = -1.0 - Ci.dpc_dp, ddPhig_dz = -Ci.dpc_dz;
          double dBc_dp = T_b * (lam_g_up * ddPhig_dp + lam_a_up * ddPhia_dp);
          double dBc_dz = T_b * (lam_g_up * ddPhig_dz);
          double dBw_dp = T_b * (lwg_up * ddPhig_dp + lwa_up * ddPhia_dp);
          double dBw_dz = T_b * (lwg_up * ddPhig_dz);
          if (out_g) {
            dBc_dp += T_b * Ci.dlam_g_dp * dPhi_g;  dBc_dz += T_b * Ci.dlam_g_dz * dPhi_g;
            dBw_dp += T_b * Ci.dlwg_dp   * dPhi_g;  dBw_dz += T_b * Ci.dlwg_dz   * dPhi_g;
          }
          if (out_a) {
            dBc_dp += T_b * Ci.dlam_a_dp * dPhi_a;  dBc_dz += T_b * Ci.dlam_a_dz * dPhi_a;
            dBw_dp += T_b * Ci.dlwa_dp   * dPhi_a;  dBw_dz += T_b * Ci.dlwa_dz   * dPhi_a;
          }
          const proteus_index_t eN_a   = eN * nDOF_test_element + a;
          const proteus_index_t eN_a_a = eN_a * nDOF_trial_element + a;
          globalJacobian.data()[csrRowIndeces_u_u[eN_a] + csrColumnOffsets_u_u[eN_a_a]] += -dBw_dp;
          globalJacobian.data()[csrRowIndeces_w_n.data()[eN_a] + csrColumnOffsets_w_n.data()[eN_a_a]] += -dBw_dz;
          if (!co2_set) {
            globalJacobian.data()[csrRowIndeces_n_n.data()[eN_a] + csrColumnOffsets_n_n.data()[eN_a_a]] += -dBc_dz;
            globalJacobian.data()[csrRowIndeces_n_w.data()[eN_a] + csrColumnOffsets_n_w.data()[eN_a_a]] += -dBc_dp;
          }
        }
      }
    }
  } //computeJacobian

 

  // ============================================================================
  // FCTStep -- composition FCT (FCT_COMPOSITION.md), called by LevelModel.FCTStep
  // after Newton has converged on the low-order (upwind) residual (the proteus
  // FCT hook in Newton.solve, as Richards' semi-implicit FCT).
  //
  // Antidiffusive flux: dt_times_fH_minus_fL_n[ij] = dt f_ij, the aqueous CO2 flux
  // into i at the edge-mean composition minus the upwind one (DOF-graph loop of
  // the residual); 0 on every edge that touches a node that is not single-phase
  // brine.  It moves CO2 one way and H2O the other, so a node's moles are fixed.
  //
  // Bound variable b_i: z_i at a single-phase brine node (there
  // z = m_c / (m_c + m_w) exactly), X_i (dissolved composition) at any other node.
  //   pass 1: P+-_i = sum_j max/min(0, dt f_ij),
  //           Q+-_i = ML_i (m_c + m_w)_i (b^max/min_i - z_i)   (max/min over i and its neighbours)
  //           R+-_i = min(1, Q+-_i / P+-_i)                    (0 at a node not corrected)
  //   [Python: ghost-scatter Rpos_n, Rneg_n]
  //   pass 2: alpha_ij = min(R+_i, R-_j) if f_ij > 0, else min(R-_i, R+_j);
  //           dm_i = sum_j alpha_ij dt f_ij / ML_i;  m_c += dm, m_w -= dm;
  //           z = m_c / (m_c + m_w);  p from N(p, z) = N(p^L, z^L) (1-D Newton on the
  //           flash), so the corrected state is on the EOS and both masses are exact.
  //           Outputs: p_fct, z_fct (every node; unchanged where nothing is
  //           corrected), mLow_n / mLow overwritten with the corrected masses, and
  //           fct_stats over the owned nodes = [nodes corrected, max |dz|, max |dp|,
  //           max bound excess of z].
  // The upper bound of a brine node is capped at X_eq(p_i) - eps, the edge of the
  // flash band, so the correction cannot create gas (a two-phase neighbour j brings
  // b_j = X_j ~ X_eq(p_j), which exceeds X_eq(p_i) where p_j > p_i).
  //
  // pass 0 -- bounds of the monolithic convex limiter (FCT_TYPE='monolithic', MCL;
  // co2brine_model.tex Sec. "Monolithic correction"), at the current Newton iterate,
  // before the residual (Python ghost-scatters them):
  //   X^max_i = min( max(z^n_i, X_k : k in N(i) u {i}),  X_eq(p_i) - eps ),
  //   X^min_i = max( min(z^n_i, X_k : k in N(i) u {i}),  0 ).
  // ============================================================================
  void FCTStep(arguments_dict &args)
  {
    const int pass      = args.scalar<int>("pass");
    const int numDOFs_n = args.scalar<int>("numDOFs_n");
    immiscible_member   = (args.scalar<int>("immiscible") != 0);
    T_C_member          = args.scalar<double>("T_C");
    proteus::pyarray<double> &u_dof    = args.array<double>("u_dof");     // p^L
    proteus::pyarray<double> &u_dof_n  = args.array<double>("u_dof_n");   // z^L
    proteus::pyarray<double> &bc_mask  = args.array<double>("bc_mask");
    proteus::pyarray<proteus_csr_index_t> &rowptr = args.array<proteus_csr_index_t>("csrRowIndeces_n_DofLoops");
    proteus::pyarray<proteus_csr_index_t> &colind = args.array<proteus_csr_index_t>("csrColumnOffsets_n_DofLoops");

    // Nodal brine flag, bound variable and cap, from the same flash as the residual's.
    std::vector<char>   aq(numDOFs_n, 0);
    std::vector<double> b(numDOFs_n, 0.0), cap(numDOFs_n, 0.0);
    for (int i = 0; i < numDOFs_n; i++) {
      const ::m_comp_co2::flash::FlashState f =
          ::m_comp_co2::flash::flashPZ(fmax(u_dof.data()[i], 1.0e2), u_dof_n.data()[i], T_C_member,
                                       m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
      aq[i]  = (f.phase == 0 && bc_mask.data()[i] > 0.0) ? 1 : 0;
      b[i]   = aq[i] ? u_dof_n.data()[i] : f.X;
      cap[i] = f.Xeq - ::m_comp_co2::flash::EPS_Z;
    }
    auto bounds = [&](int i, double &bmin, double &bmax) {
      bmin = b[i];  bmax = b[i];
      for (proteus_csr_index_t off = rowptr.data()[i]; off < rowptr.data()[i + 1]; off++) {
        const proteus_csr_index_t j = colind.data()[off];
        bmin = fmin(bmin, b[j]);  bmax = fmax(bmax, b[j]);
      }
      if (aq[i]) bmax = fmax(b[i], fmin(bmax, cap[i]));
      // Floor at 0 (as pass 0): a neighbour Newton left at z_j < 0 must not let
      // the correction pull node i negative.  min with b[i] keeps bmin <= b_i,
      // so a node already below 0 is not pushed (Zalesak needs b_i in the bounds).
      bmin = fmin(b[i], fmax(bmin, 0.0));
    };

    if (pass == 0) {
      proteus::pyarray<double> &u_dof_n_old = args.array<double>("u_dof_n_old");   // z^n
      proteus::pyarray<double> &fct_bmin    = args.array<double>("fct_bmin");
      proteus::pyarray<double> &fct_bmax    = args.array<double>("fct_bmax");
      for (int i = 0; i < numDOFs_n; i++) {
        double bmin = u_dof_n_old.data()[i], bmax = u_dof_n_old.data()[i];
        for (proteus_csr_index_t off = rowptr.data()[i]; off < rowptr.data()[i + 1]; off++) {
          const proteus_csr_index_t j = colind.data()[off];
          bmin = fmin(bmin, b[j]);  bmax = fmax(bmax, b[j]);
        }
        fct_bmin.data()[i] = fmax(bmin, 0.0);
        fct_bmax.data()[i] = fmin(bmax, cap[i]);
      }
      return;
    }

    const int nOwned    = args.scalar<int>("nNodes_owned");
    proteus::pyarray<double> &ML_n     = args.array<double>("ML_n");
    proteus::pyarray<double> &mLow_n   = args.array<double>("mLow_n");
    proteus::pyarray<double> &mLow     = args.array<double>("mLow");
    proteus::pyarray<double> &dt_times_fH_minus_fL_n = args.array<double>("dt_times_fH_minus_fL_n");
    proteus::pyarray<double> &Rpos_n   = args.array<double>("Rpos_n");
    proteus::pyarray<double> &Rneg_n   = args.array<double>("Rneg_n");

    if (pass == 1) {
      proteus::pyarray<double> &fct_bmin = args.array<double>("fct_bmin");
      proteus::pyarray<double> &fct_bmax = args.array<double>("fct_bmax");
      for (int i = 0; i < numDOFs_n; i++) {
        if (!aq[i]) {
          Rpos_n.data()[i] = 0.0; Rneg_n.data()[i] = 0.0;
          fct_bmin.data()[i] = -1.0e300;  fct_bmax.data()[i] = 1.0e300;
          continue;
        }
        double bmin, bmax;
        bounds(i, bmin, bmax);
        fct_bmin.data()[i] = bmin;  fct_bmax.data()[i] = bmax;
        double Ppos = 0.0, Pneg = 0.0;
        for (proteus_csr_index_t off = rowptr.data()[i]; off < rowptr.data()[i + 1]; off++) {
          const double f = dt_times_fH_minus_fL_n.data()[off];
          if (f > 0.0) Ppos += f; else Pneg += f;
        }
        const double moles = ML_n.data()[i] * (mLow_n.data()[i] + mLow.data()[i]);
        const double z_i   = u_dof_n.data()[i];
        const double Qpos  = moles * (bmax - z_i), Qneg = moles * (bmin - z_i);
        Rpos_n.data()[i] = (Ppos == 0.0) ? 1.0 : fmin(1.0, Qpos / Ppos);
        Rneg_n.data()[i] = (Pneg == 0.0) ? 1.0 : fmin(1.0, Qneg / Pneg);
      }
      return;
    }

    // pass 2, implicit FCT (mode 1): export alpha_ij for the second Newton solve (0 on
    // every edge without antidiffusive flux), no correction here.
    if (args.scalar<int>("mode") == 1) {
      proteus::pyarray<double> &alpha_n = args.array<double>("alpha_n");
      for (int i = 0; i < numDOFs_n; i++)
        for (proteus_csr_index_t off = rowptr.data()[i]; off < rowptr.data()[i + 1]; off++) {
          const double f = dt_times_fH_minus_fL_n.data()[off];
          const proteus_csr_index_t j = colind.data()[off];
          alpha_n.data()[off] = (f == 0.0 || !aq[i] || !aq[j]) ? 0.0
                              : ((f > 0.0) ? fmin(Rpos_n.data()[i], Rneg_n.data()[j])
                                           : fmin(Rneg_n.data()[i], Rpos_n.data()[j]));
        }
      return;
    }
    proteus::pyarray<double> &p_fct     = args.array<double>("p_fct");
    proteus::pyarray<double> &z_fct     = args.array<double>("z_fct");
    proteus::pyarray<double> &fct_stats = args.array<double>("fct_stats");
    for (int s = 0; s < 4; s++) fct_stats.data()[s] = 0.0;
    for (int i = 0; i < numDOFs_n; i++) {
      const double p_i = u_dof.data()[i], z_i = u_dof_n.data()[i];
      p_fct.data()[i] = p_i;
      z_fct.data()[i] = z_i;
      if (!aq[i]) continue;
      double sum = 0.0;
      for (proteus_csr_index_t off = rowptr.data()[i]; off < rowptr.data()[i + 1]; off++) {
        const double f = dt_times_fH_minus_fL_n.data()[off];
        if (f == 0.0) continue;
        const proteus_csr_index_t j = colind.data()[off];
        const double a = (f > 0.0) ? fmin(Rpos_n.data()[i], Rneg_n.data()[j])
                                   : fmin(Rneg_n.data()[i], Rpos_n.data()[j]);
        sum += a * f;
      }
      if (sum == 0.0) continue;
      const double dm  = sum / ML_n.data()[i];
      const double m_c = mLow_n.data()[i] + dm;
      const double m_w = mLow.data()[i] - dm;
      const double z_new = m_c / (m_c + m_w);
      // p: N(p, z_new) = N(p^L, z^L), so phi N (the node's moles) is unchanged.
      const ::m_comp_co2::flash::FlashState fL =
          ::m_comp_co2::flash::flashPZ(fmax(p_i, 1.0e2), z_i, T_C_member, m_NaCl_member,
                                       ::m_comp_co2::flash::EPS_Z, immiscible_member);
      const double N_L = fL.rho_g * fL.S_g + fL.rho_a * (1.0 - fL.S_g);
      double p_new = p_i;
      for (int it = 0; it < 50; it++) {
        const ::m_comp_co2::flash::FlashState f =
            ::m_comp_co2::flash::flashPZ(fmax(p_new, 1.0e2), z_new, T_C_member, m_NaCl_member,
                                         ::m_comp_co2::flash::EPS_Z, immiscible_member);
        const double N     = f.rho_g * f.S_g + f.rho_a * (1.0 - f.S_g);
        const double dN_dp = f.drho_g_dp * f.S_g + f.rho_g * f.dS_g_dp
                           + f.drho_a_dp * (1.0 - f.S_g) - f.rho_a * f.dS_g_dp;
        const double r = N - N_L;
        if (std::fabs(r) <= 1.0e-14 * N_L || dN_dp <= 0.0) break;
        p_new -= r / dN_dp;
      }
      p_fct.data()[i]  = p_new;
      z_fct.data()[i]  = z_new;
      mLow_n.data()[i] = m_c;
      mLow.data()[i]   = m_w;
      if (i < nOwned) {
        double bmin, bmax;
        bounds(i, bmin, bmax);
        fct_stats.data()[0] += 1.0;
        fct_stats.data()[1] = fmax(fct_stats.data()[1], std::fabs(z_new - z_i));
        fct_stats.data()[2] = fmax(fct_stats.data()[2], std::fabs(p_new - p_i));
        fct_stats.data()[3] = fmax(fct_stats.data()[3], fmax(z_new - bmax, bmin - z_new));
      }
    }
  }


  void kth_FCT_step(arguments_dict &args)
  {
    proteus_csr_index_t                  NNZ                       = args.scalar<proteus_csr_index_t>("NNZ");     //number on non-zero entries on sparsity pattern
    proteus_index_t                  numDOFs                   = args.scalar<proteus_index_t>("numDOFs"); //number of DOFs
    int                  num_fct_iter              = args.scalar<int>("num_fct_iter");
    double               dt                        = args.scalar<double>("dt");
    proteus::pyarray<double> &lumped_mass_matrix        = args.array<double>("lumped_mass_matrix"); //lumped mass matrix (as vector)
    proteus::pyarray<double> &soln                      = args.array<double>("soln");               //DOFs of solution at time tn
    proteus::pyarray<double> &pn                        = args.array<double>("pn");                 //DOFs of solution at time tn
    proteus::pyarray<double> &solH                      = args.array<double>("solH");               //DOFs of high order solution at tnp1
    proteus::pyarray<double> &uLow                      = args.array<double>("uLow");
    proteus::pyarray<double> &uDotLow                   = args.array<double>("uDotLow");
    proteus::pyarray<double> &dLow                      = args.array<double>("dLow");
    proteus::pyarray<double> &solLim                    = args.array<double>("limited_solution");
    proteus::pyarray<double> &MC                        = args.array<double>("MC");
    proteus::pyarray<double> &ML                        = args.array<double>("ML");
    proteus::pyarray<double> &FluxMatrix                = args.array<double>("FluxMatrix");
    proteus::pyarray<double> &limitedFlux               = args.array<double>("limited_Flux");
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_DofLoops    = args.array<proteus_csr_index_t>("csrRowIndeces_DofLoops");    //csr row indeces
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_DofLoops = args.array<proteus_csr_index_t>("csrColumnOffsets_DofLoops"); //csr column offsets
    proteus::pyarray<double> &MassMatrix                = args.array<double>("MassMatrix");             //mass matrix
    proteus::pyarray<double> &dt_times_fH_minus_fL      = args.array<double>("dt_times_fH_minus_fL");   //low minus high order dissipative matrices
    proteus::pyarray<double> &min_m_bc                  = args.array<double>("min_m_bc");               //min/max value at BCs. If DOF is not at boundary then min=1E10, max=-1E10
    proteus::pyarray<double> &max_m_bc                  = args.array<double>("max_m_bc");
    int                  LUMPED_MASS_MATRIX        = args.scalar<int>("LUMPED_MASS_MATRIX");
    int                  MONOLITHIC                = args.scalar<int>("MONOLITHIC");
    double               Rpos[numDOFs], Rneg[numDOFs];
    proteus_csr_index_t ij = 0;

    //////////////////////////////////////////////////////
    // ********** COMPUTE LOW ORDER SOLUTION ********** //
    //////////////////////////////////////////////////////
    if (num_fct_iter == 0) { // No FCT for global bounds
      for (proteus_index_t i=0; i<numDOFs; i++) { solLim.data()[i] = uLow.data()[i]; }
    } else // do FCT iterations (with global bounds) on low order solution
    {
      for (int iter = 0; iter < num_fct_iter; iter++) {
        ij = 0;
        for (proteus_index_t i=0; i<numDOFs; i++) {
          double maxi = 1.0, Pposi = 0;
          for (proteus_csr_index_t offset = csrRowIndeces_DofLoops.data()[i]; offset < csrRowIndeces_DofLoops.data()[i + 1]; offset++) {
            proteus_csr_index_t j = csrColumnOffsets_DofLoops.data()[offset];
            // compute Flux correction
            double Fluxij = FluxMatrix.data()[ij] - limitedFlux.data()[ij];
            Pposi += Fluxij * ((Fluxij > 0) ? 1. : 0.);
            // update ij
            ij += 1;
          }
          // compute Q vectors
          double mi      = ML.data()[i];
          double solLimi = solLim.data()[i];
          double Qposi   = mi * (maxi - solLimi);
          // compute R vectors
          Rpos[i] = ((Pposi == 0) ? 1. : fmin(1.0, Qposi / Pposi));
        }
        ij = 0;
        for (proteus_index_t i=0; i<numDOFs; i++) {
          double ith_Limiter_times_FluxCorrectionMatrix = 0.;
          double Rposi                                  = Rpos[i];
          for (proteus_csr_index_t offset = csrRowIndeces_DofLoops.data()[i]; offset < csrRowIndeces_DofLoops.data()[i + 1]; offset++) {
            proteus_csr_index_t j = csrColumnOffsets_DofLoops.data()[offset];
            // Flux Correction
            double Fluxij = FluxMatrix.data()[ij] - limitedFlux.data()[ij];
            // compute limiter
            double Lij = 1.0;
            Lij        = (Fluxij > 0 ? Rposi : Rpos[j]);
            // compute limited flux
            ith_Limiter_times_FluxCorrectionMatrix += Lij * Fluxij;

            // update limited flux
            limitedFlux.data()[ij] = Lij * Fluxij;

            //update FluxMatrix
            FluxMatrix.data()[ij] = Fluxij;

            //update ij
            ij += 1;
          }
          //update limited solution
          double mi = ML.data()[i];
        }
      }
    }

    // ***************************************** //
    // ********** HIGH ORDER SOLUTION ********** //
    // ***************************************** //
    ij = 0;
    for (proteus_index_t i=0; i<numDOFs; i++) {
      double mini = soln.data()[i], maxi = soln.data()[i];
      double Pposi = 0, Pnegi = 0.;
      for (proteus_csr_index_t offset = csrRowIndeces_DofLoops.data()[i]; offset < csrRowIndeces_DofLoops.data()[i + 1]; offset++) {
        proteus_csr_index_t j = csrColumnOffsets_DofLoops.data()[offset];
        // compute local bounds //
        mini = fmin(mini, soln.data()[j]);
        maxi = fmax(maxi, soln.data()[j]);
        // compute P vectors //
        double fij = (MC.data()[ij] * (uDotLow.data()[i] - uDotLow.data()[j]) / dt + dLow.data()[ij] * (uLow.data()[i] - uLow.data()[j]));
        Pposi += fij * (fij > 0 ? 1. : 0.);
        Pnegi += fij * (fij < 0 ? 1. : 0.);
        //update ij
        ij += 1;
      }
      // compute Q vectors //
      double mi    = ML.data()[i];
      double Qposi = mi * (maxi - solLim.data()[i]);
      double Qnegi = mi * (mini - solLim.data()[i]);
      // compute R vectors //
      Rpos[i] = ((Pposi == 0) ? 1. : fmin(1.0, Qposi / Pposi));
      Rneg[i] = ((Pnegi == 0) ? 1. : fmin(1.0, Qnegi / Pnegi));
    }

    // COMPUTE LIMITERS //
    ij = 0;
    for (proteus_index_t i=0; i<numDOFs; i++) {
      double ith_limited_flux_correction = 0;
      double Rposi                       = Rpos[i];
      double Rnegi                       = Rneg[i];
      for (proteus_csr_index_t offset = csrRowIndeces_DofLoops.data()[i]; offset < csrRowIndeces_DofLoops.data()[i + 1]; offset++) {
        proteus_csr_index_t j = csrColumnOffsets_DofLoops.data()[offset];
        // compute flux correction
        double fij = (MC.data()[ij] * (uDotLow.data()[i] - uDotLow.data()[j]) / dt + dLow.data()[ij] * (uLow.data()[i] - uLow.data()[j]));

        // compute limiters
        double Lij = 1.0;
        Lij        = fij > 0 ? fmin(Rposi, Rneg[j]) : fmin(Rnegi, Rpos[j]);
        // compute ith_limited_flux_correction
        ith_limited_flux_correction += Lij * fij;
        ij += 1;
      }
      double mi = ML.data()[i];
      solLim[i] += 1. / mi * ith_limited_flux_correction;
    }
  }

  void calculateResidual_entropy_viscosity(arguments_dict &args)
  {
    proteus::pyarray<double> &globalJacobian            = args.array<double>("globalJacobian");
    double               Theta                     = args.scalar<double>("Theta");
    double               Theta_h                   = args.scalar<double>("Theta_h");
    proteus::pyarray<double> &bc_mask                   = args.array<double>("bc_mask");
    double               dt                        = args.scalar<double>("dt");
    proteus::pyarray<double> &mesh_trial_ref            = args.array<double>("mesh_trial_ref");
    proteus::pyarray<double> &mesh_grad_trial_ref       = args.array<double>("mesh_grad_trial_ref");
    proteus::pyarray<double> &mesh_dof                  = args.array<double>("mesh_dof");
    proteus::pyarray<double> &mesh_velocity_dof         = args.array<double>("mesh_velocity_dof");
    double               MOVING_DOMAIN             = args.scalar<double>("MOVING_DOMAIN");
    proteus::pyarray<proteus_index_t>    &mesh_l2g                  = args.array<proteus_index_t>("mesh_l2g");
    proteus::pyarray<double> &dV_ref                    = args.array<double>("dV_ref");
    proteus::pyarray<double> &u_trial_ref               = args.array<double>("u_trial_ref");
    proteus::pyarray<double> &u_grad_trial_ref          = args.array<double>("u_grad_trial_ref");
    proteus::pyarray<double> &u_test_ref                = args.array<double>("u_test_ref");
    proteus::pyarray<double> &u_grad_test_ref           = args.array<double>("u_grad_test_ref");
    proteus::pyarray<double> &mesh_trial_trace_ref      = args.array<double>("mesh_trial_trace_ref");
    proteus::pyarray<double> &mesh_grad_trial_trace_ref = args.array<double>("mesh_grad_trial_trace_ref");
    proteus::pyarray<double> &dS_ref                    = args.array<double>("dS_ref");
    proteus::pyarray<double> &u_trial_trace_ref         = args.array<double>("u_trial_trace_ref");

    proteus::pyarray<double> &u_grad_trial_trace_ref                     = args.array<double>("u_grad_trial_trace_ref");
    proteus::pyarray<double> &u_test_trace_ref                           = args.array<double>("u_test_trace_ref");
    proteus::pyarray<double> &u_grad_test_trace_ref                      = args.array<double>("u_grad_test_trace_ref");
    proteus::pyarray<double> &normal_ref                                 = args.array<double>("normal_ref");
    proteus::pyarray<double> &boundaryJac_ref                            = args.array<double>("boundaryJac_ref");
    proteus_index_t                  nElements_global                           = args.scalar<proteus_index_t>("nElements_global");
    proteus::pyarray<double> &ebqe_penalty_ext                           = args.array<double>("ebqe_penalty_ext");
    proteus::pyarray<int>    &elementMaterialTypes                       = args.array<int>("elementMaterialTypes");
    proteus::pyarray<int>    &isSeepageFace                              = args.array<int>("isSeepageFace");
    proteus::pyarray<proteus_csr_index_t>    &a_rowptr                                   = args.array<proteus_csr_index_t>("a_rowptr");
    proteus::pyarray<proteus_csr_index_t>    &a_colind                                   = args.array<proteus_csr_index_t>("a_colind");
    double               rho                                        = args.scalar<double>("rho");
    double               beta                                       = args.scalar<double>("beta");
    //////////////////////////////Density Coupling ///////////////////////////////
    proteus::pyarray<double> &q_rho                                     = args.array<double>("q_rho");
    proteus::pyarray<double> &ebqe_rho                                  = args.array<double>("ebqe_rho");
    ////////////////////////////////////////////////////////////////////////////


    proteus::pyarray<double> &gravity                                    = args.array<double>("gravity");
    proteus::pyarray<double> &alpha                                      = args.array<double>("alpha");
    proteus::pyarray<double> &n                                          = args.array<double>("n");
    proteus::pyarray<double> &thetaR                                     = args.array<double>("thetaR");
    proteus::pyarray<double> &thetaSR                                    = args.array<double>("thetaSR");
    proteus::pyarray<double> &KWs                                        = args.array<double>("KWs");
    proteus::pyarray<double> &krn_end                                    = args.array<double>("krn_end");
    proteus::pyarray<double> &S_gr                                       = args.array<double>("S_gr");
    proteus::pyarray<double> &bc_Se_min                                  = args.array<double>("bc_Se_min");
    double               mu_n                                       = args.scalar<double>("mu_n");
    // Molecular diffusion coefficients [m^2/s], aqueous (Coefficients.Dm) and gas
    // (Coefficients.Dm_g); 0 = off.
    const double         Dm                                         = args.scalar<double>("Dm");
    const double         Dm_g                                       = args.scalar<double>("Dm_g");
    // Face coefficient of the edge diffusion (Coefficients.Dm_mean): true = upwind
    // (default; smaller X in brine, larger Y in gas), false = arithmetic mean
    // (comparison only; breaks 0 <= z <= 1).
    const bool           Dm_upwind                                  = (args.scalar<int>("Dm_upwind") != 0);
    double               useMetrics                                 = args.scalar<double>("useMetrics");
    double               alphaBDF                                   = args.scalar<double>("alphaBDF");
    int                  lag_shockCapturing                         = args.scalar<int>("lag_shockCapturing");
    double               shockCapturingDiffusion                    = args.scalar<double>("shockCapturingDiffusion");
    double               sc_uref                                    = args.scalar<double>("sc_uref");
    double               sc_alpha                                   = args.scalar<double>("sc_alpha");
    proteus::pyarray<proteus_index_t>    &u_l2g                                      = args.array<proteus_index_t>("u_l2g");
    // Component-1 (z) element-to-DOF map (comp-1's own femSpace.dofMap.l2g).  On
    // the shared P1 mesh it equals u_l2g element-wise.
    proteus::pyarray<proteus_index_t>    &u_l2g_n                                    = args.array<proteus_index_t>("u_l2g_n");
    proteus::pyarray<proteus_index_t>    &r_l2g                                     = args.array<proteus_index_t>("r_l2g");
    proteus::pyarray<double> &elementDiameter                            = args.array<double>("elementDiameter");
    int                  degree_polynomial                          = args.scalar<int>("degree_polynomial");
    proteus::pyarray<double> &u_dof                                      = args.array<double>("u_dof");
    proteus::pyarray<double> &u_dof_old                                  = args.array<double>("u_dof_old");
    proteus::pyarray<double> &velocity                                   = args.array<double>("velocity");
    proteus::pyarray<double> &q_m                                        = args.array<double>("q_m");
    proteus::pyarray<double> &q_theta                                    = args.array<double>("q_theta");
    proteus::pyarray<double> &q_u                                        = args.array<double>("q_u");
    proteus::pyarray<double> &q_dV                                       = args.array<double>("q_dV");
    proteus::pyarray<double> &q_m_betaBDF                                = args.array<double>("q_m_betaBDF");
    proteus::pyarray<double> &cfl                                        = args.array<double>("cfl");
    proteus::pyarray<double> &q_numDiff_u                                = args.array<double>("q_numDiff_u");
    proteus::pyarray<double> &q_numDiff_u_last                           = args.array<double>("q_numDiff_u_last");
    proteus_index_t                  offset_u                                   = args.scalar<proteus_index_t>("offset_u");
    proteus_index_t                  stride_u                                   = args.scalar<proteus_index_t>("stride_u");
    // component-1 (S_n) mass equation args.
    // (dt is already declared at the top of this function for the EV path.)
    proteus::pyarray<double> &u_dof_n                                    = args.array<double>("u_dof_n");
    proteus::pyarray<double> &u_dof_n_old                                = args.array<double>("u_dof_n_old");
    // gas-phase density: EXPONENTIAL EOS mirroring comp-0's slightly-compressible
    // water (rho_w = rho*exp(beta*u_w)).  rho_n is the reference density at
    // p_n = 0 (gauge = atmospheric); p_ref_n is the e-folding pressure scale:
    //   rho_n(p_n) = rho_n * exp(p_n / p_ref_n),   p_n = u_w + p_c,
    //   drho_n/dp_n = rho_n(p_n) / p_ref_n   (state-dependent, NOT a constant).
    // beta_n = 1/p_ref_n is the constant gas compressibility.  CO2 near
    // atmospheric in a lab rig is ideal-gas-like (rho ~ P_abs), so p_ref_n ~
    // atmospheric in head ~ 10.3 m gives beta_n ~ 0.1 /m.  p_ref_n <= 0 ->
    // incompressible (constant rho_n).  Exponential (vs the old linear c_n*p_n)
    // keeps rho_n = rho_n at gauge p_n = 0 rather than collapsing to 0.
    const double         rho_n                                      = args.scalar<double>("rho_n");
    const double         p_ref_n                                    = args.scalar<double>("p_ref_n");
    const bool           rho_n_compressible                         = (p_ref_n > 0.0);
    const double         inv_p_ref_n                                = rho_n_compressible ? (1.0 / p_ref_n) : 0.0;
    const proteus_index_t            offset_n                                   = args.scalar<proteus_index_t>("offset_n");
    const proteus_index_t            stride_n                                   = args.scalar<proteus_index_t>("stride_n");
    // Consistent (Galerkin) point-source injection (MOOSE DiracKernel form):
    //   R^c_i -= Q_port * N_i(x_p)  on the element containing the port.
    // sum_i N_i = 1 (partition of unity) -> total injected mass is EXACT and
    // mesh-independent; no elementMass lumping.  Solution-independent => zero
    // Jacobian (same as the lumped path).  inj_point_mode==0 keeps the legacy
    // lumped volumetric-disk source (injection_dof) byte-identical.
    const int            inj_point_mode = args.scalar<int>("inj_point_mode");
    const int            inj_n_ports    = args.scalar<int>("inj_n_ports");
    proteus::pyarray<int>    &inj_element    = args.array<int>("inj_element");   // containing elem id / rank (-1 if absent)
    proteus::pyarray<double> &inj_weight     = args.array<double>("inj_weight"); // N_i(x_p), [port*nDOF_test_element + i]
    proteus::pyarray<double> &inj_rate       = args.array<double>("inj_rate");   // Q_port * ramp(t)  [mol/(s*m_depth)]
    // Stage 3b: gas-side kinetic dissolution sink.  R_diss = k_d * S_n *
    // (1 - S_n) * theta_w * rho_w(c) * (c_sat - c) is subtracted from the
    // gas-equation residual at each quadrature point.  c is read from TADR's
    // u[0].dof aliased Python-side and passed in as c_dof.  k_d=0 disables
    // the sink (legacy behavior).
    proteus::pyarray<double> &c_dof                                      = args.array<double>("c_dof");
    const double         k_d                                        = args.scalar<double>("k_d");
    const double         c_sat                                      = args.scalar<double>("c_sat");
    // CO2 injection: per-node source field (built Python-side, schedule-gated).
    // Applied like R_diss but with opposite sign -- a source, not a sink.
    // All-zero array when no injection is configured.
    proteus::pyarray<double> &injection_dof                              = args.array<double>("injection_dof");
    proteus::pyarray<double> &globalResidual                             = args.array<double>("globalResidual");
    proteus_index_t                  nExteriorElementBoundaries_global          = args.scalar<proteus_index_t>("nExteriorElementBoundaries_global");
    proteus::pyarray<proteus_index_t>    &exteriorElementBoundariesArray             = args.array<proteus_index_t>("exteriorElementBoundariesArray");
    proteus::pyarray<proteus_index_t>    &elementBoundaryElementsArray               = args.array<proteus_index_t>("elementBoundaryElementsArray");
    proteus::pyarray<int>    &elementBoundaryLocalElementBoundariesArray = args.array<int>("elementBoundaryLocalElementBoundariesArray");
    proteus::pyarray<double> &ebqe_velocity_ext                          = args.array<double>("ebqe_velocity_ext");
    proteus::pyarray<int>    &isDOFBoundary_u                            = args.array<int>("isDOFBoundary_u");
    proteus::pyarray<double> &ebqe_bc_u_ext                              = args.array<double>("ebqe_bc_u_ext");
    // component-1 (S_n) boundary arrays.
    proteus::pyarray<int>    &isDOFBoundary_n                            = args.array<int>("isDOFBoundary_n");
    proteus::pyarray<double> &ebqe_bc_u_n_ext                            = args.array<double>("ebqe_bc_u_n_ext");
    proteus::pyarray<int>    &isFluxBoundary_u                           = args.array<int>("isFluxBoundary_u");
    proteus::pyarray<double> &ebqe_bc_flux_ext                           = args.array<double>("ebqe_bc_flux_ext");
    // Open p-Dirichlet boundary (numericalFluxType = m_comp_co2.NumericalFlux):
    // per-phase two-point flux of both components (OPEN_TOP_BOUNDARY.md).  The
    // comp-1 advective-flux flags/values say what the CO2 row does on a face.
    const int twoPointBoundaryFlux = args.scalar<int>("twoPointBoundaryFlux");
    const double twoPointLength    = args.scalar<double>("twoPointLength");   // T_b scaling
    proteus::pyarray<int>    &isAdvectiveFluxBoundary_n                  = args.array<int>("isAdvectiveFluxBoundary_n");
    proteus::pyarray<double> &ebqe_bc_advectiveFlux_n_ext                = args.array<double>("ebqe_bc_advectiveFlux_n_ext");
    proteus::pyarray<double> &boundary_flux_node                         = args.array<double>("boundary_flux_node");
    proteus::pyarray<double> &ebqe_phi                                   = args.array<double>("ebqe_phi");
    double               epsFact                                    = args.scalar<double>("epsFact");
    proteus::pyarray<double> &ebqe_u                                     = args.array<double>("ebqe_u");
    proteus::pyarray<double> &ebqe_theta                                 = args.array<double>("ebqe_theta");
    proteus::pyarray<double> &ebqe_flux                                  = args.array<double>("ebqe_flux");
    // PARAMETERS FOR EDGE BASED STABILIZATION
    double cE = args.scalar<double>("cE");
    double cK = args.scalar<double>("cK");
    // PARAMETERS FOR LOG BASED ENTROPY FUNCTION
    double uL = args.scalar<double>("uL");
    double uR = args.scalar<double>("uR");
    // PARAMETERS FOR EDGE VISCOSITY
    proteus_index_t               numDOFs                       = args.scalar<proteus_index_t>("numDOFs");
    // numDOFs is the compact component-0 free-DOF count used by the stabilized
    // DOF loops. Full matrix slots are recovered from the interleaved global
    // CSR using offset/stride-aware indexing.
    int               numDOFs_u                     = args.scalar<int>("numDOFs_u");
    proteus_csr_index_t               NNZ                           = args.scalar<proteus_csr_index_t>("NNZ");
    proteus::pyarray<proteus_csr_index_t> &csrRowIndeces_DofLoops        = args.array<proteus_csr_index_t>("csrRowIndeces_DofLoops");
    proteus::pyarray<proteus_csr_index_t> &csrColumnOffsets_DofLoops     = args.array<proteus_csr_index_t>("csrColumnOffsets_DofLoops");
    proteus::pyarray<proteus_csr_index_t> &csrRowIndeces_Full            = args.array<proteus_csr_index_t>("csrRowIndeces_Full");
    proteus::pyarray<proteus_csr_index_t> &csrColumnOffsets_Full         = args.array<proteus_csr_index_t>("csrColumnOffsets_Full");
    proteus::pyarray<proteus_csr_index_t> &csrRowIndeces_CellLoops       = args.array<proteus_csr_index_t>("csrRowIndeces_CellLoops");
    proteus::pyarray<proteus_csr_index_t> &csrColumnOffsets_CellLoops    = args.array<proteus_csr_index_t>("csrColumnOffsets_CellLoops");
    proteus::pyarray<proteus_csr_index_t> &csrColumnOffsets_eb_CellLoops = args.array<proteus_csr_index_t>("csrColumnOffsets_eb_CellLoops");
    // C matrices
    proteus::pyarray<double> &Cx  = args.array<double>("Cx");
    proteus::pyarray<double> &Cy  = args.array<double>("Cy");
    proteus::pyarray<double> &Cz  = args.array<double>("Cz");
    proteus::pyarray<double> &CTx = args.array<double>("CTx");
    proteus::pyarray<double> &CTy = args.array<double>("CTy");
    proteus::pyarray<double> &CTz = args.array<double>("CTz");
    proteus::pyarray<double> &ML  = args.array<double>("ML");
    proteus::pyarray<double> &MC  = args.array<double>("MC");

    proteus::pyarray<double> &delta_x_ij = args.array<double>("delta_x_ij");
    // PARAMETERS FOR 1st or 2nd ORDER MPP METHOD
    int LUMPED_MASS_MATRIX = args.scalar<int>("LUMPED_MASS_MATRIX");
    STABILIZATION STABILIZATION_TYPE{static_cast<STABILIZATION>(args.scalar<int>("STABILIZATION_TYPE"))};

    int ENTROPY_TYPE = args.scalar<int>("ENTROPY_TYPE");
    PSK_TYPE_member = args.scalar<int>("PSK_TYPE");
    immiscible_member = (args.scalar<int>("immiscible") != 0);
    T_C_member        = args.scalar<double>("T_C");      // temperature [degC] from input
    // FOR FCT
    proteus::pyarray<double> &dLow                 = args.array<double>("dLow");
    proteus::pyarray<double> &fluxMatrix           = args.array<double>("fluxMatrix");
    proteus::pyarray<double> &mDotLow              = args.array<double>("mDotLow");
    proteus::pyarray<double> &mLow                 = args.array<double>("mLow");
    proteus::pyarray<double> &dt_times_fH_minus_fL = args.array<double>("dt_times_fH_minus_fL");
    proteus::pyarray<double> &min_m_bc             = args.array<double>("min_m_bc");
    proteus::pyarray<double> &max_m_bc             = args.array<double>("max_m_bc");
    // AUX QUANTITIES OF INTEREST
    proteus::pyarray<double> &quantDOFs = args.array<double>("quantDOFs");
    proteus::pyarray<double> &mn        = args.array<double>("mn");
    proteus::pyarray<double> &fluxCorrection        = args.array<double>("fluxCorrection");
    proteus::pyarray<double> &limited_solution          = args.array<double>("limited_solution");
    proteus::pyarray<int>    &freeDOFMaterialTypes      = args.array<int>("freeDOFMaterialTypes");
    proteus::pyarray<int>    &freeDOFToNode_u           = args.array<int>("freeDOFToNode_u");
    // Per-comp-1-DOF volume material (mesh node index == comp-1 DOF index, since
    // gas has no Dirichlet). Used by the nodal closure-eval block below to
    // evaluate krn / p_c / rho_n with the node's actual sand parameters --
    // exact at the node, so dkrn/dS_n and dp_c/dS_n in the Jacobian match the
    // lambda used in the residual (needed for quadratic Newton / the mass-leak fix).
    proteus::pyarray<int>    &nodeMaterialTypes_n       = args.array<int>("nodeMaterialTypes_n");
    // Coarsest incident capillary entry pressure p_d=1/alpha [head] per mesh
    // node, for the comp-1 element-side capillary entry-pressure barrier.
    proteus::pyarray<double> &node_pd_min               = args.array<double>("node_pd_min");
    // Full gas saturation 1-S_wr of the coarsest incident medium per node (the
    // saturation the coarse pool fills to against a seal); anchors the valve.
    proteus::pyarray<double> &node_Sn_max               = args.array<double>("node_Sn_max");
    // DIAGNOSTIC (mass-creation hunt): gas_diag[0]=max|T_ij - T_ji| (tau
    // symmetry), [1]=max|T_ij| (scale), [2]=sum_ij F_ij (flux imbalance ->
    // net mass created/destroyed by the edge flux), [3]=sum_ij|F_ij| (scale).
    proteus::pyarray<double> &gas_diag                  = args.array<double>("gas_diag");

    proteus::pyarray<double> &velocity_couple               = args.array<double>("velocity_couple");
    proteus::pyarray<double> &ebqe_velocity_ext_couple      = args.array<double>("ebqe_velocity_ext_couple");
    // proteus::pyarray<double> &q_x    = args.array<double>("q_x");
    // proteus::pyarray<double> &ebqe_x = args.array<double>("ebqe_x");
    
    proteus::pyarray<double> &anb_seepage_flux_n = args.array<double>("anb_seepage_flux_n");
    proteus::pyarray<double> &q_velocity = args.array<double>("q_velocity");
    double &anb_seepage_flux(args.scalar<double>("anb_seepage_flux"));
    anb_seepage_flux = 0.0;
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_u_u                          = args.array<proteus_csr_index_t>("csrRowIndeces_u_u");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_u_u                       = args.array<proteus_csr_index_t>("csrColumnOffsets_u_u");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_eb_u_u                    = args.array<proteus_csr_index_t>("csrColumnOffsets_eb_u_u");
    // CSR maps for the (1,1) Jacobian block. Used by the
    // dedicated component-1 element loop appended at the end to assemble
    // the gas-side mass-matrix Jacobian / dt.
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_n_n                          = args.array<proteus_csr_index_t>("csrRowIndeces_n_n");
    // (1,0) cross-block CSR maps for the gas-eq diffusion
    // against grad u_w. Currently allocated by the framework but unused by
    // the C++ assembly - 3c.2/3c.3 will write into them.
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_n_w                          = args.array<proteus_csr_index_t>("csrRowIndeces_n_w");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_n_n                       = args.array<proteus_csr_index_t>("csrColumnOffsets_n_n");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_n_w                       = args.array<proteus_csr_index_t>("csrColumnOffsets_n_w");
    // P1: comp-0 (H2O) (0,0) and (0,1) block CSR maps -- the framework's
    // authoritative (row,col)->flat-nzval offsets for the water equation's
    // dependence on p (w_w) and z (w_n).  Used by the Richards-style block
    // scatter of the two-sided water flux Jacobian (replaces the Full-CSR
    // column search that dropped the (0,1) off-diagonal coupling).
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_w_w                          = args.array<proteus_csr_index_t>("csrRowIndeces_w_w");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_w_w                       = args.array<proteus_csr_index_t>("csrColumnOffsets_w_w");
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_w_n                          = args.array<proteus_csr_index_t>("csrRowIndeces_w_n");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_w_n                       = args.array<proteus_csr_index_t>("csrColumnOffsets_w_n");
    // Comp-1 boundary CSR maps used by the exterior boundary loop appended
    // at the end of this routine.
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_eb_n_n                    = args.array<proteus_csr_index_t>("csrColumnOffsets_eb_n_n");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_eb_n_w                    = args.array<proteus_csr_index_t>("csrColumnOffsets_eb_n_w");
    // COMPONENT-1 (m_n = phi*rho_n*u_n) EV plumbing. Mirrors the comp-0
    // EV scaffolding: a compact DOF graph (csrRowIndeces_n_DofLoops), per-edge
    // dLow_n / dEV_n storage, and per-DOF mLow_n / mDotLow_n. Sensor / sensor
    // bounds (u_n_L, u_n_R) operate on S_n; the stabilization itself acts on
    // m_n through chain rule dm_n/du_n = -phi*rho_n.
    int                  numDOFs_n                  = args.scalar<int>("numDOFs_n");
    int                  NNZ_n                      = args.scalar<int>("NNZ_n");
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_n_DofLoops    = args.array<proteus_csr_index_t>("csrRowIndeces_n_DofLoops");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_n_DofLoops = args.array<proteus_csr_index_t>("csrColumnOffsets_n_DofLoops");
    // Full-matrix offsets of the (CO2|H2O row, z|p column) blocks along the comp-1
    // compact graph (built once in Python), for the DOF-graph flux loop.
    proteus::pyarray<proteus_csr_index_t>    &csrFull_n_n_DofLoops = args.array<proteus_csr_index_t>("csrFull_n_n_DofLoops");
    proteus::pyarray<proteus_csr_index_t>    &csrFull_n_w_DofLoops = args.array<proteus_csr_index_t>("csrFull_n_w_DofLoops");
    proteus::pyarray<proteus_csr_index_t>    &csrFull_w_n_DofLoops = args.array<proteus_csr_index_t>("csrFull_w_n_DofLoops");
    proteus::pyarray<proteus_csr_index_t>    &csrFull_w_w_DofLoops = args.array<proteus_csr_index_t>("csrFull_w_w_DofLoops");
    proteus::pyarray<double> &dLow_n                    = args.array<double>("dLow_n");
    proteus::pyarray<double> &dEV_n                      = args.array<double>("dEV_n");
    proteus::pyarray<double> &fluxMatrix_n               = args.array<double>("fluxMatrix_n");
    proteus::pyarray<double> &mLow_n                     = args.array<double>("mLow_n");
    proteus::pyarray<double> &mDotLow_n                  = args.array<double>("mDotLow_n");
    double               u_n_L                       = args.scalar<double>("u_n_L");
    double               u_n_R                       = args.scalar<double>("u_n_R");
    proteus::pyarray<double> &mn_n        = args.array<double>("mn_n");           // m_n at t^n (numDOFs_u)
    proteus::pyarray<double> &quantDOFs_n = args.array<double>("quantDOFs_n");     // sensor scratch (numDOFs_u)
    // Per-node gas-residual BUDGET (mass-creation hunt). Each gas-equation
    // residual contribution is accumulated into its own slot at the node i it
    // is scattered to, so Python can sum over OWNED nodes only and MPI-reduce
    // (parallel-exact, no overlap double-count -- the owned-node pattern, like
    // mLow_n/mn_n). Layout is term-major, size 6*numDOFs_n:
    //   [0]=accumulation (m_n - mn_n)/dt    [1]=interior upwind flux  -sum F
    //   [2]=dissolution sink +R_diss        [3]=injection             -Q_inj
    //   [4]=exterior boundary flux          [5]=TOTAL scattered residual (~0 @ conv)
    // At convergence slot5~0, so slot0 = -(slot1+slot2+slot3+slot4). If the gas
    // mass grows yet slots 1+4 (the only non-telescoping, non-source terms) sum
    // to ~0, the creation is POST-kernel (FCT/inversion/coupling); if slot1 or
    // slot4 is the culprit it shows up here directly -- including a per-rank
    // boundary leak (slot4 != 0 on a partition that mis-tags an interior face).
    proteus::pyarray<double> &gas_budget_node = args.array<double>("gas_budget_node");
    // Comp-1 FCT plumbing read here so the gate at the end of this routine
    // can call FCTStep_n with all args present.
    proteus::pyarray<double> &dt_times_fH_minus_fL_n = args.array<double>("dt_times_fH_minus_fL_n");
    proteus::pyarray<double> &fluxCorrection_n       = args.array<double>("fluxCorrection_n");
    int                  FCT_n                  = args.scalar<int>("FCT_n");
    // Implicit FCT (FCT_COMPOSITION.md 2.5b): fct_stage 2 = the second Newton solve,
    // which adds alpha_ij f_ij(u) (alpha frozen from the low-order solve) to both rows.
    const int            fct_stage              = args.scalar<int>("fct_stage");
    proteus::pyarray<double> &alpha_n            = args.array<double>("alpha_n");
    // ===== Per-rock nodal closure (Z_ACROSS_ROCK_INTERFACES.md Sec. 3) =====
    // At a node shared by several rocks the flash's S_g is the pore-volume
    // average of the per-rock gas saturations: substituting c_r, w_r into the
    // design's G(pi) = 0 gives
    //   sum_r W_ir S_r(pi_i) = W_i S_g(p_i, z_i),   W_i = sum_r W_ir,
    // one capillary pressure pi_i per node, S_r = the inverse of rock r's
    // bc_pc_from_Se (bc_Se_from_pc).  dS_r/d(p,z) follow from the
    // implicit-function theorem.  Storage needs only W_i (it is W_i N z for
    // CO2 and W_i N (1-z) for H2O), so the S_r cache is read by the flux loops
    // only.  One-rock nodes keep the flash's S_g (node_multi = 0), so the
    // closure changes nothing away from rock interfaces.  Built for the current
    // iterate and the old time level.  1D prototype:
    // test/m_comp_co2/verification/rock_interface_1d/column_1d.py.
    //
    // Slab average (capillary-gravity equilibrium inside the control volume,
    // column_1d.py --ve).  pi_i is the capillary pressure at the node's
    // elevation; inside rock r's part of the control volume p_c(zeta) = pi_i +
    // drho g zeta, zeta <= 0 the height below the node (parts above the node
    // keep p_c = pi_i).  With zeta_q the nVE equal-area heights of that part
    // (node_ve_zeta, filled below in the node_iface loop),
    //   S_r    = (1 - S_wr,r) mean_q [1 - S_e,r(pi + drho g zeta_q)],
    //   k_rn,r = mean_q k_rn(S_e,q),  k_rw,r = mean_q k_rw(S_e,q),
    //   p_c,r  = pc_r(S_e,r(pi))   (the node-elevation value, as before),
    // drho g = (rho_a M_a - rho_g M_g) |g| from the node's flash, held fixed in
    // d/dpi (its p-dependence is the brine compressibility).  The flux loops
    // read k_r and p_c from this cache instead of evaluating them from S_r.
    // node_ve marks the nodes that use it: flagged in node_ve_zeta when this
    // closure ran (two or more rocks, not on a Dirichlet / seepage face, where
    // the boundary loops evaluate k_r from S_r).
    const int per_rock = args.scalar<int>("per_rock_closure");
    proteus::pyarray<double> &node_rock_W = args.array<double>("node_rock_W");   // [node][rock]
    const int nRock = args.scalar<int>("nRockTypes");
    proteus::pyarray<double> &node_ve_zeta = args.array<double>("node_ve_zeta"); // [node][rock * nVE + q], flag last
    const int node_ve_ready = args.scalar<int>("node_ve_ready");
    const int ncol_ve = static_cast<int>(node_ve_zeta.shape()[1]);
    const int nVE     = (ncol_ve - 1) / nRock;
    double g_mag = 0.0;
    for (int I = 0; I < nSpace; I++) g_mag += gravity.data()[I] * gravity.data()[I];
    g_mag = std::sqrt(g_mag);
    std::vector<char>   node_multi;
    std::vector<double> node_W;                         // W_i = sum_r W_ir
    std::vector<double> rS, rS_dp, rS_dz;               // [node * nRock + rock], current
    std::vector<double> rS_o, rS_dz_o;                  // old time level
    std::vector<char>   node_ve;                        // slab average used at this node
    std::vector<char>   ve_dir;                         // node on a Dirichlet / seepage face
    // Slab-averaged k_rn, k_rw (krn_end applied by the flux loops) and p_c with
    // d/dp, d/dz; old level: values and d/dz (lagged graph viscosity).
    std::vector<double> rKn, rKn_dp, rKn_dz, rKw, rKw_dp, rKw_dz, rPc, rPc_dp, rPc_dz;
    std::vector<double> rKn_o, rKn_dz_o, rKw_o, rKw_dz_o, rPc_o, rPc_dz_o;
    if (per_rock) {
      node_multi.assign(numDOFs_n, 0);
      node_W.assign(numDOFs_n, 0.0);
      rS.assign(numDOFs_n * nRock, 0.0);  rS_dp.assign(numDOFs_n * nRock, 0.0);
      rS_dz.assign(numDOFs_n * nRock, 0.0);
      rS_o.assign(numDOFs_n * nRock, 0.0);  rS_dz_o.assign(numDOFs_n * nRock, 0.0);
      node_ve.assign(numDOFs_n, 0);
      ve_dir.assign(numDOFs_n, 0);
      rKn.assign(numDOFs_n * nRock, 0.0);  rKn_dp.assign(numDOFs_n * nRock, 0.0);  rKn_dz.assign(numDOFs_n * nRock, 0.0);
      rKw.assign(numDOFs_n * nRock, 0.0);  rKw_dp.assign(numDOFs_n * nRock, 0.0);  rKw_dz.assign(numDOFs_n * nRock, 0.0);
      rPc.assign(numDOFs_n * nRock, 0.0);  rPc_dp.assign(numDOFs_n * nRock, 0.0);  rPc_dz.assign(numDOFs_n * nRock, 0.0);
      rKn_o.assign(numDOFs_n * nRock, 0.0);  rKn_dz_o.assign(numDOFs_n * nRock, 0.0);
      rKw_o.assign(numDOFs_n * nRock, 0.0);  rKw_dz_o.assign(numDOFs_n * nRock, 0.0);
      rPc_o.assign(numDOFs_n * nRock, 0.0);  rPc_dz_o.assign(numDOFs_n * nRock, 0.0);
      for (int i = 0; i < numDOFs_n; i++) {
        const double *Wi = &node_rock_W.data()[i * nRock];
        int n_r = 0;
        for (int r = 0; r < nRock; r++) {
          node_W[i] += Wi[r];
          if (Wi[r] > 0.0) n_r++;
        }
        if (n_r < 2) continue;
        node_multi[i] = 1;
        // Flag 1 (0 before the samples exist); 0.5 separates the two exact values.
        node_ve[i] = (node_ve_zeta.data()[i * ncol_ve + nRock * nVE] > 0.5);
        const double *zq = &node_ve_zeta.data()[i * ncol_ve];   // [rock * nVE + q]
        double zeta_min = 0.0;                                   // deepest sample, <= 0
        if (node_ve[i])
          for (int r = 0; r < nRock; r++)
            if (Wi[r] > 0.0)
              for (int q = 0; q < nVE; q++) zeta_min = fmin(zeta_min, zq[r * nVE + q]);
        // Bracket for pi: gas first enters the coarsest rock at its p_d; above
        // the largest pc(S_e = 0) every rock is at its S_e = 0 cap.
        double pi_lo = 1.0e300, pi_hi = 0.0;
        for (int r = 0; r < nRock; r++) {
          if (Wi[r] <= 0.0) continue;
          double pc0, dpc0, d2pc0;
          proteus::m_comp_co2::psk::bc_pc_from_Se(0.0, alpha.data()[r], n.data()[r], bc_Se_min.data()[r], pc0, dpc0, d2pc0);
          pi_lo = std::min(pi_lo, 1.0 / alpha.data()[r]);
          pi_hi = std::max(pi_hi, pc0);
        }
        for (int lvl = 0; lvl < 2; lvl++) {
          const double p_i = fmax((lvl == 0 ? u_dof.data()[i] : u_dof_old.data()[i]), 1.0e2);
          const double z_i = (lvl == 0 ? u_dof_n.data()[i] : u_dof_n_old.data()[i]);
          ::m_comp_co2::flash::FlashState f =
              ::m_comp_co2::flash::flashPZ(p_i, z_i, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
          const double target = node_W[i] * f.S_g;
          // drho g of the slab average; the deepest sample reaches every rock's
          // S_e = 0 cap only at pi_top = pi_hi + drho g |zeta_min|.
          double dgr = 0.0;
          if (node_ve[i]) {
            const double Mg_v = f.Y*::m_comp_co2::eos::M_CO2_KG + (1.0-f.Y)*::m_comp_co2::eos::M_H2O_KG;
            const double Ma_v = f.X*::m_comp_co2::eos::M_CO2_KG + (1.0-f.X)*::m_comp_co2::eos::M_H2O_KG;
            dgr = fmax(f.rho_a * Ma_v - f.rho_g * Mg_v, 0.0) * g_mag;
          }
          const double pi_top = pi_hi - dgr * zeta_min;
          // H(pi) = sum_r W_ir S_r(pi) - W_i S_g and dH/dpi; S_r = (1 - S_wr,r)(1 - S_e,r),
          // S_e,r the slab mean at node_ve nodes.
          auto H = [&](const double pi, double &dH) {
            double s = 0.0;
            dH = 0.0;
            for (int r = 0; r < nRock; r++) {
              if (Wi[r] <= 0.0) continue;
              const double om = thetaSR.data()[r] / (thetaR.data()[r] + thetaSR.data()[r]);
              double Se, dSe;
              if (node_ve[i]) {
                Se = 0.0;  dSe = 0.0;
                for (int q = 0; q < nVE; q++) {
                  double Se_q, dSe_q;
                  proteus::m_comp_co2::psk::bc_Se_from_pc(pi + dgr * zq[r * nVE + q], alpha.data()[r], n.data()[r], bc_Se_min.data()[r], Se_q, dSe_q);
                  Se += Se_q;  dSe += dSe_q;
                }
                Se /= nVE;  dSe /= nVE;
              } else {
                proteus::m_comp_co2::psk::bc_Se_from_pc(pi, alpha.data()[r], n.data()[r], bc_Se_min.data()[r], Se, dSe);
              }
              s  += Wi[r] * om * (1.0 - Se);
              dH -= Wi[r] * om * dSe;
            }
            return s - target;
          };
          double pi = pi_lo, dH = 0.0;
          bool capped = false;
          if (target <= 0.0) {
            pi = pi_lo;                         // single-phase node: every S_r = 0
          } else if (H(pi_top, dH) < 0.0) {
            capped = true;                      // branch (d): beyond every rock's S_e = 0
          } else {
            // Safeguarded Newton from the low end of the bracket; bisection
            // whenever the step leaves it.  1e-15 relative resolves S_r to roundoff.
            double a = pi_lo, b = pi_top;
            for (int it = 0; it < 200; it++) {
              const double h = H(pi, dH);
              if (h < 0.0) a = pi; else b = pi;
              if (std::fabs(h) <= 1.0e-15 * target || b - a <= 1.0e-15 * b) break;
              const double pn = (dH > 0.0) ? pi - h / dH : 0.5 * (a + b);
              pi = (pn > a && pn < b) ? pn : 0.5 * (a + b);
            }
            H(pi, dH);
          }
          for (int r = 0; r < nRock; r++) {
            if (Wi[r] <= 0.0) continue;
            const int o = i * nRock + r;
            const double om = thetaSR.data()[r] / (thetaR.data()[r] + thetaSR.data()[r]);
            double S_r, dS_dp, dS_dz;
            if (capped) {
              // S_g > Sbar = sum_r W_ir om_r / W_i: every rock is at S_e = 0 and the
              // excess comes out of the residual water, the same fraction eta in
              // every rock (tex idp:eq:cap_spread):
              //   S_r = om_r + eta (1 - om_r),  eta = (S_g - Sbar) / (1 - Sbar),
              // so sum_r W_ir S_r = W_i S_g, 0 <= S_r <= 1, S_a,r = 0 in every rock
              // at S_g = 1 (no water diffuses out of an all-gas node), and S_r = om_r
              // at S_g = Sbar.  S_e stays clamped at 0: no k_r or p_c changes.
              // 1 - Sbar >= S_g - Sbar > 0 on this branch (S_g <= 1); the guard
              // covers S_wr = 0 in every rock (Sbar = 1, where only round-off in
              // H(pi_top) can reach this branch; then S_r = om_r = 1 = S_g).
              double Sbar = 0.0;
              for (int rr = 0; rr < nRock; rr++)
                if (Wi[rr] > 0.0)
                  Sbar += Wi[rr] * thetaSR.data()[rr] / (thetaR.data()[rr] + thetaSR.data()[rr]);
              Sbar /= node_W[i];
              if (1.0 - Sbar > 1.0e-12) {
                const double inv  = 1.0 / (1.0 - Sbar);
                const double eta  = (f.S_g - Sbar) * inv;
                const double deta = (1.0 - om) * inv;   // dS_r / dS_g
                S_r   = om + eta * (1.0 - om);
                dS_dp = deta * f.dS_g_dp;  dS_dz = deta * f.dS_g_dz;
              } else {
                S_r   = om;
                dS_dp = 0.0;  dS_dz = 0.0;
              }
            } else {
              double Se, dSe;
              if (node_ve[i]) {
                Se = 0.0;  dSe = 0.0;
                for (int q = 0; q < nVE; q++) {
                  double Se_q, dSe_q;
                  proteus::m_comp_co2::psk::bc_Se_from_pc(pi + dgr * zq[r * nVE + q], alpha.data()[r], n.data()[r], bc_Se_min.data()[r], Se_q, dSe_q);
                  Se += Se_q;  dSe += dSe_q;
                }
                Se /= nVE;  dSe /= nVE;
              } else {
                proteus::m_comp_co2::psk::bc_Se_from_pc(pi, alpha.data()[r], n.data()[r], bc_Se_min.data()[r], Se, dSe);
              }
              S_r = (target <= 0.0) ? 0.0 : om * (1.0 - Se);
              // dpi/d(p,z) = W_i dS_g/d(p,z) / dH/dpi; with dH = 0 (flat at the
              // root, measure zero) fall back to the average's derivative.
              const double dSr_dpi = -om * dSe;
              if (target > 0.0 && dH > 0.0) {
                dS_dp = dSr_dpi * node_W[i] * f.dS_g_dp / dH;
                dS_dz = dSr_dpi * node_W[i] * f.dS_g_dz / dH;
              } else if (target > 0.0) {
                dS_dp = f.dS_g_dp;  dS_dz = f.dS_g_dz;
              } else {
                dS_dp = 0.0;  dS_dz = 0.0;
              }
            }
            if (lvl == 0) { rS[o] = S_r; rS_dp[o] = dS_dp; rS_dz[o] = dS_dz; }
            else          { rS_o[o] = S_r; rS_dz_o[o] = dS_dz; }
            if (node_ve[i]) {
              // Slab-mean k_rn, k_rw and node-elevation p_c, with d/dpi; times
              // dpi/d(p,z) = W_i dS_g/d(p,z) / dH/dpi (0 where pi is not moved:
              // single phase, capped, or dH = 0, where every sample has dS_e = 0).
              const double Se_trap_r = 1.0 - S_gr.data()[r] / om;   // gas-only residual trapping
              double krn_v = 0.0, dkrn_v = 0.0, krw_v = 0.0, dkrw_v = 0.0, pc_v = 0.0, dpc_v = 0.0;
              double thW_v, DthW_v, dk_v, dpc_dSe_v, d2pc_v;
              if (capped) {
                // every sample beyond the S_e = 0 cap, as the vertex block's S_e = 0 clamp
                proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(0.0, alpha.data()[r], n.data()[r], krn_v, dk_v, Se_trap_r);
                proteus::m_comp_co2::psk::bc_wetting_from_Se(0.0, alpha.data()[r], n.data()[r], thetaR.data()[r], thetaSR.data()[r], thW_v, DthW_v, krw_v, dk_v);
                proteus::m_comp_co2::psk::bc_pc_from_Se(0.0, alpha.data()[r], n.data()[r], bc_Se_min.data()[r], pc_v, dpc_dSe_v, d2pc_v);
              } else {
                for (int q = 0; q < nVE; q++) {
                  double Se_q, dSe_q, kn_q, dkn_q, kw_q, dkw_q;
                  proteus::m_comp_co2::psk::bc_Se_from_pc(pi + dgr * zq[r * nVE + q], alpha.data()[r], n.data()[r], bc_Se_min.data()[r], Se_q, dSe_q);
                  proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se_q, alpha.data()[r], n.data()[r], kn_q, dkn_q, Se_trap_r);
                  proteus::m_comp_co2::psk::bc_wetting_from_Se(Se_q, alpha.data()[r], n.data()[r], thetaR.data()[r], thetaSR.data()[r], thW_v, DthW_v, kw_q, dkw_q);
                  krn_v += kn_q;  dkrn_v += dkn_q * dSe_q;
                  krw_v += kw_q;  dkrw_v += dkw_q * dSe_q;
                }
                krn_v /= nVE;  dkrn_v /= nVE;  krw_v /= nVE;  dkrw_v /= nVE;
                double Se0, dSe0;
                proteus::m_comp_co2::psk::bc_Se_from_pc(pi, alpha.data()[r], n.data()[r], bc_Se_min.data()[r], Se0, dSe0);
                proteus::m_comp_co2::psk::bc_pc_from_Se(Se0, alpha.data()[r], n.data()[r], bc_Se_min.data()[r], pc_v, dpc_dSe_v, d2pc_v);
                dpc_v = dpc_dSe_v * dSe0;
              }
              double dpi_dp = 0.0, dpi_dz = 0.0;
              if (!capped && target > 0.0 && dH > 0.0) {
                dpi_dp = node_W[i] * f.dS_g_dp / dH;
                dpi_dz = node_W[i] * f.dS_g_dz / dH;
              }
              if (lvl == 0) {
                rKn[o] = krn_v;  rKn_dp[o] = dkrn_v * dpi_dp;  rKn_dz[o] = dkrn_v * dpi_dz;
                rKw[o] = krw_v;  rKw_dp[o] = dkrw_v * dpi_dp;  rKw_dz[o] = dkrw_v * dpi_dz;
                rPc[o] = pc_v;   rPc_dp[o] = dpc_v * dpi_dp;   rPc_dz[o] = dpc_v * dpi_dz;
              } else {
                rKn_o[o] = krn_v;  rKn_dz_o[o] = dkrn_v * dpi_dz;
                rKw_o[o] = krw_v;  rKw_dz_o[o] = dkrw_v * dpi_dz;
                rPc_o[o] = pc_v;   rPc_dz_o[o] = dpc_v * dpi_dz;
              }
            }
          }
        }
      }
      Sg_rock_min_member.assign(numDOFs_n, std::nan(""));
      Sg_rock_max_member.assign(numDOFs_n, std::nan(""));
      for (int i = 0; i < numDOFs_n; i++) {
        if (!node_multi[i]) continue;
        double s_lo = 1.0e300, s_hi = -1.0e300;
        for (int r = 0; r < nRock; r++) {
          if (node_rock_W.data()[i * nRock + r] <= 0.0) continue;
          s_lo = std::min(s_lo, rS[i * nRock + r]);
          s_hi = std::max(s_hi, rS[i * nRock + r]);
        }
        Sg_rock_min_member[i] = s_lo;
        Sg_rock_max_member[i] = s_hi;
      }
    }
    // double Rpos[numDOFs], Rneg[numDOFs];
     std::vector<double> Rpos(numDOFs, 0.0), Rneg(numDOFs, 0.0);
    //double FluxCorrectionMatrix[NNZ];
    // NOTE: This function follows a different (but equivalent) implementation of the smoothness based indicator than NCLS.h
    // Allocate space for the transport matrices
    // This is used for first order KUZMIN'S METHOD
    // double                TransportMatrix[NNZ], TransportMatrixConsistent[NNZ];
    // double                TransportMatrixn[NNZ], TransportMatrixConsistentn[NNZ];
    std::valarray<double> u_free_dof(numDOFs);
    std::valarray<double> u_free_dof_old(numDOFs);
    // Lumped L2 projection buffers for density
    std::vector<double> rho_dof(numDOFs, 0.0);
    std::vector<double> ML_rho(numDOFs, 0.0);
    std::fill(velocity_couple.data(), velocity_couple.data() + velocity_couple.size(), 0.0);
    std::fill(ebqe_velocity_ext_couple.data(), ebqe_velocity_ext_couple.data() + ebqe_velocity_ext_couple.size(), 0.0);
    auto full_offset_from_compact = [&](proteus_index_t i_compact, proteus_csr_index_t j_compact) -> proteus_csr_index_t
    {
      const proteus_index_t full_i = offset_u + stride_u * i_compact;
      const proteus_csr_index_t full_j = static_cast<proteus_csr_index_t>(offset_u + stride_u * j_compact); // a matrix column
      for (proteus_csr_index_t offset = csrRowIndeces_Full.data()[full_i]; offset < csrRowIndeces_Full.data()[full_i + 1]; ++offset)
        if (csrColumnOffsets_Full.data()[offset] == full_j) return offset;
      return -1;
    };
    
     for (proteus_index_t eN = 0; eN < nElements_global; eN++)
      for (int j = 0; j < nDOF_trial_element; j++) {
        proteus_index_t eN_nDOF_trial_element                               = eN * nDOF_trial_element;
        u_free_dof[r_l2g.data()[eN_nDOF_trial_element + j]]     = u_dof.data()[u_l2g.data()[eN_nDOF_trial_element + j]];
        u_free_dof_old[r_l2g.data()[eN_nDOF_trial_element + j]] = u_dof_old.data()[u_l2g.data()[eN_nDOF_trial_element + j]];
      }

    // Project quadrature density to nodal DOFs before constructing nodal
    // stabilization potentials so Phi uses a true nodal density field.
    for (proteus_index_t eN = 0; eN < nElements_global; eN++) {
      const proteus_index_t eN_nDOF_trial_element = eN * nDOF_trial_element;
      for (int k = 0; k < nQuadraturePoints_element; k++) {
        const proteus_index_t eN_k = eN * nQuadraturePoints_element + k;
        double jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], x, y, z;
        ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(),
                                    mesh_trial_ref.data(), mesh_grad_trial_ref.data(),
                                    jac, jacDet, jacInv, x, y, z);
        const double dV = fabs(jacDet) * dV_ref.data()[k];
        for (int i = 0; i < nDOF_test_element; i++) {
          const proteus_index_t eN_i = eN * nDOF_test_element + i;
          const proteus_index_t free_gi = r_l2g.data()[eN_i];
          const double u_test_dV = u_test_ref.data()[k * nDOF_trial_element + i] * dV;
          rho_dof[free_gi] += q_rho.data()[eN_k] * u_test_dV;
          ML_rho[free_gi] += u_test_dV;
        }
      }
    }
    for (proteus_index_t i=0; i<numDOFs; ++i) {
      if (ML_rho[i] > 0.0) rho_dof[i] /= ML_rho[i];
      else rho_dof[i] = rho;
    }
    // Cache the projected, salinity-coupled density for use in invert() so
    // the m -> u inversion is consistent with the forward residual.
    rho_dof_member = rho_dof;

    // -------- Comp-1: lumped L2 projections for the upwind potential flux --------
    // ML_n (lumped volume) and PV_n (pore volume) per node; phi*N and its
    // derivatives come from one flash per node after the element loop.
    
    std::vector<double> rho_n_phi_dof(numDOFs_n, 0.0);
    // Old-time phi*N for the accumulation old mass m_c_old = (phi*N_old)*z_old.
    std::vector<double> rho_n_phi_dof_old(numDOFs_n, 0.0);
    // Lumped nodal phi*dN/dz and phi*dN/dp -- the compositional accumulation
    // Jacobian needs dm_c/dz = phi*(dN/dz*z + N) and dm_c/dp = phi*dN/dp*z.
    std::vector<double> dphiN_dz_dof(numDOFs_n, 0.0);
    std::vector<double> dphiN_dp_dof(numDOFs_n, 0.0);
    std::vector<double> ML_n(numDOFs_n, 0.0);
    // Nodal pore volume PV_i = sum_e phi_e int_e N_i dV (exact for P1 with any
    // element quadrature).  The CO2 storage phi*N is evaluated NODALLY below,
    // (phi*N)_i = PV_i/ML_i * N(p_i, z_i), like the H2O storage, so the two
    // components stay consistent whatever quadrature the deck uses.
    std::vector<double> PV_n(numDOFs_n, 0.0);
    // Nodal total molar density N = rho_g*S_g + rho_a*(1-S_g) and its (p, z)
    // derivatives, current and t^n: the storage of BOTH components,
    //   m_w = (PV_i/ML_i) N_i (1-z_i),   m_c = (PV_i/ML_i) N_i z_i.
    std::vector<double> N_dof(numDOFs_n, 0.0), dN_dp_dof(numDOFs_n, 0.0),
                        dN_dz_dof(numDOFs_n, 0.0), N_old_dof(numDOFs_n, 0.0);
    // FCT (FCT_COMPOSITION.md): nodal dissolved composition X (>= 0) and whether
    // the node takes part in the composition antidiffusion (single-phase brine,
    // flash phase 0, i.e. X = z exactly, and a free H2O row).
    std::vector<double> fct_X(numDOFs_n, 0.0), fct_dX_dp(numDOFs_n, 0.0), fct_dX_dz(numDOFs_n, 0.0);
    std::vector<char>   fct_aq(numDOFs_n, 0);
    // Monolithic convex limiting (fct_mcl = 1, FCT_TYPE='monolithic'): smooth gate
    // w_i of the correction, 1 for z_i <= X_eq - 2 eps, 0 for z_i >= X_eq - eps
    // (inside the gate X_i = z_i exactly), smoothstep between, so the residual stays
    // continuous when a node leaves single-phase brine; 0 at a strong-Dirichlet p node.
    // fct_bmin / fct_bmax: the limiter's bounds (FCTStep pass 0, ghost-scattered).
    const int fct_mcl = args.scalar<int>("fct_mcl");
    proteus::pyarray<double> &fct_bmin = args.array<double>("fct_bmin");
    proteus::pyarray<double> &fct_bmax = args.array<double>("fct_bmax");
    std::vector<double> mcl_w(numDOFs_n, 0.0), mcl_dw_dp(numDOFs_n, 0.0), mcl_dw_dz(numDOFs_n, 0.0);
    // General MCL (fct_mcl = 2, FCT_TYPE='monolithic-full'; GENERAL_MCL_IMPLEMENTATION.md):
    // a correction on every edge slot, any phase state, no gate and no cap.
    //   mcl_part: 0 = central minus upwind component mobility, 1 = today's aqueous
    //             composition flux only (testing).
    //   mcl_have_bounds: 0 before the first accepted step (no correction, low order).
    //   fct_bmin / fct_bmax: the LAGGED bar-state bounds of node i (Python, postStep).
    //   mcl_zbar_min / mcl_zbar_max: exported, the extrema of node i's own z and its
    //   bar compositions at this iterate (edge slots, open faces, injection); the
    //   accepted step's values become the next step's bounds.
    //   mc, mw: nodal moles M n z, M n (1-z), and their (p, z) derivatives.
    const int mcl_part        = args.scalar<int>("mcl_part");
    const int mcl_have_bounds = args.scalar<int>("mcl_have_bounds");
    proteus::pyarray<double> &mcl_zbar_min = args.array<double>("mcl_zbar_min");
    proteus::pyarray<double> &mcl_zbar_max = args.array<double>("mcl_zbar_max");
    const double mcl_eps_m = 1.0e-14;
    std::vector<double> mcl_mc(numDOFs_n, 0.0), mcl_mw(numDOFs_n, 0.0),
                        mcl_dmc_dp(numDOFs_n, 0.0), mcl_dmc_dz(numDOFs_n, 0.0),
                        mcl_dmw_dp(numDOFs_n, 0.0), mcl_dmw_dz(numDOFs_n, 0.0);
    for (proteus_index_t eN = 0; eN < nElements_global; eN++) {
      const int    mat_eN_proj = elementMaterialTypes.data()[eN];
      const double phi_eN      = thetaR.data()[mat_eN_proj] + thetaSR.data()[mat_eN_proj];
      for (int k = 0; k < nQuadraturePoints_element; k++) {
        double jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], x_p, y_p, z_p;
        ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(),
                                    mesh_trial_ref.data(), mesh_grad_trial_ref.data(),
                                    jac, jacDet, jacInv, x_p, y_p, z_p);
        const double dV = std::fabs(jacDet) * dV_ref.data()[k];
        for (int i = 0; i < nDOF_test_element; i++) {
          const proteus_index_t eN_i = eN * nDOF_test_element + i;
          const proteus_index_t gi   = u_l2g_n.data()[eN_i];   // comp-1 DOF
          const double u_test_dV = u_test_ref.data()[k * nDOF_trial_element + i] * dV;
          // Pore volume for the nodal CO2 storage (flash at the node, below).
          PV_n[gi] += phi_eN * u_test_dV;
          ML_n[gi]          += u_test_dV;
        }
      }
    }
    // Nodal state of both components, over every node (numDOFs_n = numDOFs_u:
    // the Dirichlet p DOFs stay free, weak-Dirichlet DOF sets).
    for (int i = 0; i < numDOFs_n; ++i) {
      if (ML_n[i] > 0.0) {
        // Nodal CO2 storage: phi*N at the node's own (p, z), current and t^n.
        // p is mesh-node indexed (u_dof) and z comp-1 indexed; equal for P1.
        const double phi_i = PV_n[i] / ML_n[i];
        ::m_comp_co2::flash::FlashState fs_i =
            ::m_comp_co2::flash::flashPZ(fmax(u_dof.data()[i], 1.0e2), u_dof_n.data()[i],
                                         T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        ::m_comp_co2::flash::FlashState fs_i_old =
            ::m_comp_co2::flash::flashPZ(fmax(u_dof_old.data()[i], 1.0e2), u_dof_n_old.data()[i],
                                         T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        const double Sa_i  = 1.0 - fs_i.S_g;
        N_dof[i]     = fs_i.rho_g*fs_i.S_g + fs_i.rho_a*Sa_i;
        N_old_dof[i] = fs_i_old.rho_g*fs_i_old.S_g + fs_i_old.rho_a*(1.0 - fs_i_old.S_g);
        dN_dz_dof[i] = fs_i.drho_g_dz*fs_i.S_g + fs_i.rho_g*fs_i.dS_g_dz
                     + fs_i.drho_a_dz*Sa_i     - fs_i.rho_a*fs_i.dS_g_dz;
        dN_dp_dof[i] = fs_i.drho_g_dp*fs_i.S_g + fs_i.rho_g*fs_i.dS_g_dp
                     + fs_i.drho_a_dp*Sa_i     - fs_i.rho_a*fs_i.dS_g_dp;
        fct_X[i]     = fs_i.X;
        fct_dX_dp[i] = fs_i.dX_dp;
        fct_dX_dz[i] = fs_i.dX_dz;
        fct_aq[i] = (fs_i.phase == 0 && bc_mask.data()[i] > 0.0) ? 1 : 0;
        if (fct_mcl == 1 && bc_mask.data()[i] > 0.0) {
          const double eps = ::m_comp_co2::flash::EPS_Z;
          const double t   = (u_dof_n.data()[i] - fs_i.Xeq + 2.0 * eps) / eps;   // 0 at X_eq - 2 eps, 1 at X_eq - eps
          if (t <= 0.0) {
            mcl_w[i] = 1.0;
          } else if (t < 1.0) {
            const double dw_dz = -6.0 * t * (1.0 - t) / eps;
            mcl_w[i]     = 1.0 - t * t * (3.0 - 2.0 * t);
            mcl_dw_dz[i] = dw_dz;
            mcl_dw_dp[i] = -dw_dz * fs_i.dXeq_dp;
          }
        }
        rho_n_phi_dof[i]     = phi_i * N_dof[i];
        rho_n_phi_dof_old[i] = phi_i * N_old_dof[i];
        dphiN_dz_dof[i]      = phi_i * dN_dz_dof[i];
        dphiN_dp_dof[i]      = phi_i * dN_dp_dof[i];
      } else {
        rho_n_phi_dof[i] = thetaR.data()[0] + thetaSR.data()[0]; // fallback
        rho_n_phi_dof_old[i] = thetaR.data()[0] + thetaSR.data()[0]; // fallback
      }
      rho_n_phi_dof[i] = std::max(rho_n_phi_dof[i], 1.0e-16);
      if (fct_mcl == 2) {
        // nodal moles of both components (the storage of the residual, times dt),
        // and the extrema start from the node's own z
        const double z_i = u_dof_n.data()[i];
        mcl_mc[i]     = ML_n[i] * rho_n_phi_dof[i] * z_i;
        mcl_mw[i]     = ML_n[i] * rho_n_phi_dof[i] * (1.0 - z_i);
        mcl_dmc_dp[i] = ML_n[i] * z_i * dphiN_dp_dof[i];
        mcl_dmc_dz[i] = ML_n[i] * (rho_n_phi_dof[i] + z_i * dphiN_dz_dof[i]);
        mcl_dmw_dp[i] = ML_n[i] * (1.0 - z_i) * dphiN_dp_dof[i];
        mcl_dmw_dz[i] = ML_n[i] * (dphiN_dz_dof[i] * (1.0 - z_i) - rho_n_phi_dof[i]);
        mcl_zbar_min.data()[i] = z_i;
        mcl_zbar_max.data()[i] = z_i;
      }
    }
    rho_n_phi_dof_member = rho_n_phi_dof;

    // compute entropy and init global_entropy_residual and boundary_integral
    double psi[numDOFs], eta[numDOFs], global_entropy_residual[numDOFs], boundary_integral[numDOFs];
    for (proteus_index_t i=0; i<numDOFs; i++) {
      // NODAL ENTROPY //
      if (STABILIZATION_TYPE == STABILIZATION::EV_Stab) //EV stab
      {
        double solni = 1.0 * u_free_dof_old[i];
        eta[i]                      = ENTROPY_TYPE == 1 ? ENTROPY(solni, uL, uR) : ENTROPY_LOG(solni, uL, uR);
        global_entropy_residual[i]  = 0.;
      }
      boundary_integral[i] = 0.;
    }

    //////////////////////////////////////////////
    // ** LOOP IN CELLS FOR CELL BASED TERMS ** //
    //////////////////////////////////////////////
    // HERE WE COMPUTE:
    //    * Time derivative term. u_t
    //    * cell based CFL (for reference)
    //    * Entropy residual
    //    * Transport matrices

    for (proteus_index_t eN = 0; eN < nElements_global; eN++) {
      const proteus_index_t eN_nDOF_trial_element = eN * nDOF_trial_element;
      const proteus_index_t eN_nDOF_mesh_trial_element = eN * nDOF_mesh_trial_element;
      //declare local storage for local contributions and initialize
      double elementResidual_u[nDOF_test_element], element_entropy_residual[nDOF_test_element], Phi[nDOF_trial_element], Phi_n[nDOF_trial_element];
      for (int j = 0; j < nDOF_trial_element; j++) {
        const proteus_index_t u_gj = u_l2g.data()[eN_nDOF_trial_element + j];
        const proteus_index_t free_gj = r_l2g.data()[eN_nDOF_trial_element + j];
        const proteus_index_t x_gj = mesh_l2g.data()[eN_nDOF_mesh_trial_element + j];
        const double rho_node_j = rho_dof[free_gj];
        Phi[j]   = u_dof.data()[u_gj];
        Phi_n[j] = u_dof_old.data()[u_gj];
        for (int I = 0; I < nSpace; I++) {
          // Pressure form: grad(p) - rho_w g (no /rho0 factor).
          Phi[j]   -= rho_node_j * mesh_dof.data()[x_gj * 3 + I] * gravity[I];
          Phi_n[j] -= rho_node_j * mesh_dof.data()[x_gj * 3 + I] * gravity[I];
        }
      }
      for (int i = 0; i < nDOF_test_element; i++) {
        elementResidual_u[i]        = 0.0;
        element_entropy_residual[i] = 0.0;
      }
      //loop over quadrature points and compute integrands
      for (int k = 0; k < nQuadraturePoints_element; k++) {
        //compute indeces and declare local storage
        proteus_index_t eN_k = eN * nQuadraturePoints_element + k, eN_k_nSpace = eN_k * nSpace;
        double
          // for entropy residual
          aux_entropy_residual = 0.,
          DENTROPY_un, DENTROPY_uni,
          //for mass matrix contributions
          u = 0.0, un = 0.0, grad_phi[nSpace], grad_phi_n[nSpace], grad_u_velocity[nSpace], velocity_loc[nSpace], u_test_dV[nDOF_trial_element], u_grad_trial[nDOF_trial_element * nSpace], u_grad_test_dV[nDOF_test_element * nSpace],
          //for general use
          jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], dV, x, y, z, xt, yt, zt, m, dm, f[nSpace], df[nSpace], a[nnz], da[nnz], as[nnz], mn, dmn, fn[nSpace], dfn[nSpace], an[nnz], dan[nnz], asn[nnz];
        //get the physical integration weight
        ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(), mesh_trial_ref.data(), mesh_grad_trial_ref.data(), jac, jacDet, jacInv, x, y, z);
        ck.calculateMappingVelocity_element(eN, k, mesh_velocity_dof.data(), mesh_l2g.data(), mesh_trial_ref.data(), xt, yt, zt);
        dV = fabs(jacDet) * dV_ref.data()[k];
        //get the solution (of Newton's solver). To compute time derivative term
        ck.valFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], &u_trial_ref.data()[k * nDOF_trial_element], u);
        //get the solution at quad point at tn and tnm1 for entropy viscosity
        ck.valFromDOF(u_dof_old.data(), &u_l2g.data()[eN_nDOF_trial_element], &u_trial_ref.data()[k * nDOF_trial_element], un);
        //get the solution gradients at tn for entropy viscosity
        ck.gradTrialFromRef(&u_grad_trial_ref.data()[k * nDOF_trial_element * nSpace], jacInv, u_grad_trial);
        ck.gradFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], u_grad_trial, grad_u_velocity);

        //populate q_x 
        // const int eN_k_3d = eN_k * 3;
        // q_x.data()[eN_k_3d + 0] = x;
        // q_x.data()[eN_k_3d + 1] = y;
        // q_x.data()[eN_k_3d + 2] = z;
        //precalculate test function products with integration weights for mass matrix terms
        for (int I = 0; I < nSpace; I++) {
          grad_phi[I]  = 0.0;
          grad_phi_n[I] = 0.0;
        }
        for (int j = 0; j < nDOF_trial_element; j++) {
          u_test_dV[j] = u_test_ref.data()[k * nDOF_trial_element + j] * dV;
          for (int I = 0; I < nSpace; I++) {
            grad_phi_n[I] += Phi_n[j] * u_grad_trial[j * nSpace + I];
            grad_phi[I] += Phi[j] * u_grad_trial[j * nSpace + I];
            u_grad_test_dV[j * nSpace + I] = u_grad_trial[j * nSpace + I] * dV; //cek warning won't work for Petrov-Galerkin
          }
        }
        //
        //calculate pde coefficients at quadrature points
        //
        double Kr, dKr, Krn, dKrn, thetaW, thetaWn;
        const double rho_local = q_rho.data()[eN_k];
        const double rho_velocity = std::fabs(rho_local) > 1.0e-12 ? rho_local : rho;

        // Cross-derivative buffers are filled by _from_Se but ignored downstream;
        // the EV residual only uses (mn, fn, an) and (m, f, a).
        double dm_du_n_qp_n = 0.0, dkr_du_n_qp_n = 0.0;
        double dm_du_n_qp = 0.0, dkr_du_n_qp = 0.0;
        double df_du_n_qp_n[nSpace], df_du_n_qp[nSpace];
        double da_du_n_qp_n[nnz],    da_du_n_qp[nnz];
        for (int I = 0; I < nSpace; I++) { df_du_n_qp_n[I] = 0.0; df_du_n_qp[I] = 0.0; }
        for (int ii = 0; ii < nnz; ii++) { da_du_n_qp_n[ii] = 0.0; da_du_n_qp[ii] = 0.0; }
        double u_n_qp = 0.0, u_n_qp_old = 0.0;
        ck.valFromDOF(u_dof_n.data(),
                      &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_ref.data()[k * nDOF_trial_element], u_n_qp);
        ck.valFromDOF(u_dof_n_old.data(),
                      &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_ref.data()[k * nDOF_trial_element], u_n_qp_old);
        evaluateCoefficients_from_Se(a_rowptr.data(), a_colind.data(), rho, rho_local, beta, gravity.data(),
                                     alpha.data()[elementMaterialTypes[eN]], n.data()[elementMaterialTypes[eN]],
                                     thetaR.data()[elementMaterialTypes[eN]], thetaSR.data()[elementMaterialTypes[eN]],
                                     &KWs.data()[elementMaterialTypes[eN] * nnz], un, u_n_qp_old,
                                     mn, dmn, dm_du_n_qp_n, fn, dfn, df_du_n_qp_n, an, dan, da_du_n_qp_n,
                                     asn, Krn, dKrn, dkr_du_n_qp_n, thetaWn);
        evaluateCoefficients_from_Se(a_rowptr.data(), a_colind.data(), rho, rho_local, beta, gravity.data(),
                                     alpha.data()[elementMaterialTypes[eN]], n.data()[elementMaterialTypes[eN]],
                                     thetaR.data()[elementMaterialTypes[eN]], thetaSR.data()[elementMaterialTypes[eN]],
                                     &KWs.data()[elementMaterialTypes[eN] * nnz], u, u_n_qp,
                                     m, dm, dm_du_n_qp, f, df, df_du_n_qp, a, da, da_du_n_qp,
                                     as, Kr, dKr, dkr_du_n_qp, thetaW);
        q_theta.data()[eN_k] = thetaW;

        // Darcy velocity for coupling should use the direct FE gradient of the
        // pressure head. The Phi-based gradients are only for stabilization.
        for (int I = 0; I < nSpace; ++I) {
          q_velocity.data()[eN_k_nSpace + I] = grad_u_velocity[I];
        }

        double pressure_gradient[nSpace];
        for (int J = 0; J < nSpace; ++J)
          pressure_gradient[J] = grad_u_velocity[J] - rho_velocity * gravity.data()[J];

        for (int I = 0; I < nSpace; ++I) {
          double acc = 0.0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I+1]; ++ii) {
            const proteus_csr_index_t J = a_colind.data()[ii];
            acc += (a[ii] / rho_velocity) * pressure_gradient[J];
          }
          velocity.data()[eN_k_nSpace + I] = -acc;
          velocity_couple.data()[eN_k_nSpace + I] = -acc;
        }
        // static int debug_ev_prints = 0;
        // if (debug_ev_prints < 6 && eN < 2 && k < 2)
        // {
        //   std::cout << "[Richards EV fixed] eN=" << eN
        //             << " k=" << k
        //             << " u=" << u
        //             << " un=" << un
        //             << " grad_phi=(" << grad_phi[0];
        //   for (int I = 1; I < nSpace; ++I)
        //     std::cout << "," << grad_phi[I];
        //   std::cout << ") grad_u_velocity=(" << grad_u_velocity[0];
        //   for (int I = 1; I < nSpace; ++I)
        //     std::cout << "," << grad_u_velocity[I];
        //   std::cout << ") velocity_couple=(" << velocity_couple.data()[eN_k_nSpace + 0];
        //   for (int I = 1; I < nSpace; ++I)
        //     std::cout << "," << velocity_couple.data()[eN_k_nSpace + I];
        //   std::cout << ")" << std::endl;
        //   for (int j = 0; j < nDOF_trial_element; ++j)
        //   {
        //     const proteus_index_t u_gj = u_l2g.data()[eN_nDOF_trial_element + j];
        //     const proteus_index_t x_gj = mesh_l2g.data()[eN_nDOF_mesh_trial_element + j];
        //     const proteus_index_t free_gj = r_l2g.data()[eN_nDOF_trial_element + j];
        //     std::cout << "  [EV fixed dof] j=" << j
        //               << " mapped_u=" << u_dof.data()[u_gj]
        //               << " mapped_u_old=" << u_dof_old.data()[u_gj]
        //               << " free_material=" << freeDOFMaterialTypes.data()[free_gj]
        //               << " mapped_x=(" << mesh_dof.data()[x_gj * 3 + 0]
        //               << "," << mesh_dof.data()[x_gj * 3 + 1]
        //               << "," << mesh_dof.data()[x_gj * 3 + 2]
        //               << ") Phi=" << Phi[j]
        //               << " Phi_n=" << Phi_n[j]
        //               << std::endl;
        //   }
        //   debug_ev_prints++;
        // }
       // if (nSpace != 2) {std::cout << "WARNING nSpace=" << nSpace << std::endl;}
        //
        //moving mesh
        //
        double mesh_velocity[3];
        mesh_velocity[0] = xt;
        mesh_velocity[1] = yt;
        mesh_velocity[2] = zt;
        //relative velocity at tn
        for (int I = 0; I < nSpace; I++) {
          f[I] -= MOVING_DOMAIN * m * mesh_velocity[I];
          velocity_loc[I] = df[I] * (2.0 * dm * dm / (dm * dm + fmax(1.0e-16, dm * dm)));
        }
        //////////////////////////////
        // CALCULATE CELL BASED CFL //
        //////////////////////////////
        calculateCFL(elementDiameter.data()[eN] / degree_polynomial, velocity_loc, cfl.data()[eN_k]);
        //////////////////////////////////////////////
        // CALCULATE ENTROPY RESIDUAL AT QUAD POINT //
        //////////////////////////////////////////////
        if (STABILIZATION_TYPE == STABILIZATION::EV_Stab) // EV stab
        {
          for (int I = 0; I < nSpace; I++) aux_entropy_residual += velocity_loc[I] * grad_phi_n[I];
          DENTROPY_un = ENTROPY_TYPE == 1 ? DENTROPY(un, uL, uR) : DENTROPY_LOG(un, uL, uR);
        }
        //////////////
        // ith-LOOP //
        //////////////
        for (int i = 0; i < nDOF_test_element; i++) {
          // VECTOR OF ENTROPY RESIDUAL //
          proteus_index_t eN_i = eN * nDOF_test_element + i;
          if (STABILIZATION_TYPE == STABILIZATION::EV_Stab) // EV stab
          {
            double uni = u_dof_old.data()[u_l2g.data()[eN_i]];
            DENTROPY_uni              = ENTROPY_TYPE == 1 ? DENTROPY(uni, uL, uR) : DENTROPY_LOG(uni, uL, uR);
            element_entropy_residual[i] += (DENTROPY_un - DENTROPY_uni) * aux_entropy_residual * u_test_dV[i];
          }

          elementResidual_u[i] += m * u_test_dV[i];
        } //i 
        //save solution for other models
        q_u.data()[eN_k] = u;
        q_m.data()[eN_k] = m;
      }
      /////////////////
      // DISTRIBUTE // load cell based element into global residual
      ////////////////
      for (int i = 0; i < nDOF_test_element; i++) {
        proteus_index_t eN_i = eN * nDOF_test_element + i;
        proteus_index_t gi   = r_l2g.data()[eN_i];
        // distribute entropy_residual
        if (STABILIZATION_TYPE == STABILIZATION::EV_Stab) // EV Stab
          global_entropy_residual[gi] += element_entropy_residual[i];
      } //i
      
    } //elementsxw

    // double s = 0.0, sabs = 0.0;
    // double vmin = 1e300, vmax = -1e300;
    // size_t n_nonzero = 0;

    // for (size_t i = 0; i < velocity.size(); i++) {
    //   double v = velocity.data()[i];
    //   s += v;
    //   sabs += std::abs(v);
    //   vmin = std::min(vmin, v);
    //   vmax = std::max(vmax, v);
    //   if (std::abs(v) > 1e-14) n_nonzero++;
    // }

    // std::cout << "[after compute] size=" << velocity.size()
    //           << " nnz=" << n_nonzero
    //           << " min=" << vmin << " max=" << vmax
    //           << " sumabs=" << sabs << std::endl;

        //loop over exterior element boundaries to calculate surface integrals and load into element and global residuals
    //
    //ebNE is the Exterior element boundary INdex
    //ebN is the element boundary INdex
    //eN is the element index
    for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
      proteus_index_t    ebN = exteriorElementBoundariesArray.data()[ebNE], eN = elementBoundaryElementsArray.data()[ebN * 2 + 0], eN_nDOF_trial_element = eN * nDOF_trial_element;
        int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
      double elementResidual_u[nDOF_test_element];
      for (int i = 0; i < nDOF_test_element; i++) { elementResidual_u[i] = 0.0; }
      for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
        proteus_index_t ebNE_kb = ebNE * nQuadraturePoints_elementBoundary + kb, ebNE_kb_nSpace = ebNE_kb * nSpace;
        int ebN_local_kb = ebN_local * nQuadraturePoints_elementBoundary + kb, ebN_local_kb_nSpace = ebN_local_kb * nSpace;
        double u_ext = 0.0, un_ext, grad_u_ext[nSpace], m_ext = 0.0, dm_ext = 0.0, f_ext[nSpace], df_ext[nSpace], a_ext[nnz], da_ext[nnz], as_ext[nnz], 
        mn_ext = 0.0, dmn_ext = 0.0, fn_ext[nSpace], dfn_ext[nSpace], an_ext[nnz], dan_ext[nnz], asn_ext[nnz], flux_ext = 0.0, bflux_ext = 0.0,
               //anb_seepage_flux=0.0, // for flux calculation
          bc_u_ext = 0.0, bc_grad_u_ext[nSpace], bc_m_ext = 0.0, bc_dm_ext = 0.0, bc_f_ext[nSpace], bc_df_ext[nSpace], bc_a_ext[nnz], bc_da_ext[nnz], bc_as_ext[nnz], jac_ext[nSpace * nSpace], jacDet_ext, jacInv_ext[nSpace * nSpace], boundaryJac[nSpace * (nSpace - 1)], metricTensor[(nSpace - 1) * (nSpace - 1)], metricTensorDetSqrt, dS, u_test_dS[nDOF_test_element], u_grad_trial_trace[nDOF_trial_element * nSpace], normal[3], x_ext, y_ext, z_ext, xt_ext, yt_ext, zt_ext, integralScaling, G[nSpace * nSpace], G_dd_G, tr_G, fluxJacobian_u_u[nDOF_trial_element], bfluxJacobian_u_u[nDOF_trial_element], fluxJacobian_un_un[nDOF_trial_element];
        //
        //calculate the solution and gradients at quadrature points
        //
        //compute information about mapping from reference element to physical element
        ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb, mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(), mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(), jac_ext, jacDet_ext, jacInv_ext, boundaryJac, metricTensor, metricTensorDetSqrt,
                                            normal_ref.data(), normal, x_ext, y_ext, z_ext);
        ck.calculateMappingVelocity_elementBoundary(eN, ebN_local, kb, ebN_local_kb, mesh_velocity_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(), xt_ext, yt_ext, zt_ext, normal, boundaryJac, metricTensor, integralScaling);
        dS = ((1.0 - MOVING_DOMAIN) * metricTensorDetSqrt + MOVING_DOMAIN * integralScaling) * dS_ref.data()[kb];
        //get the metric tensor
        //cek todo use symmetry
        ck.calculateG(jacInv_ext, G, G_dd_G, tr_G);
        //compute shape and solution information
        //shape
        ck.gradTrialFromRef(&u_grad_trial_trace_ref.data()[ebN_local_kb_nSpace * nDOF_trial_element], jacInv_ext, u_grad_trial_trace);
        //solution and gradient
        ck.valFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element], u_ext);
        ck.valFromDOF(u_dof_old.data(), &u_l2g.data()[eN_nDOF_trial_element], &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element], un_ext);
        ck.gradFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], u_grad_trial_trace, grad_u_ext);
        
        //populate ebqe_x
        // const int ebNE_kb_3d = ebNE_kb * 3;
        // ebqe_x.data()[ebNE_kb_3d + 0] = x_ext;
        // ebqe_x.data()[ebNE_kb_3d + 1] = y_ext;
        // ebqe_x.data()[ebNE_kb_3d + 2] = z_ext;

        
        //precalculate test function products with integration weights
        for (int j = 0; j < nDOF_trial_element; j++) { u_test_dS[j] = u_test_trace_ref.data()[ebN_local_kb * nDOF_test_element + j] * dS; }
        //
        //load the boundary values
        //
        bc_u_ext = isDOFBoundary_u.data()[ebNE_kb] * ebqe_bc_u_ext.data()[ebNE_kb] + (1 - isDOFBoundary_u.data()[ebNE_kb]) * u_ext;
        //
        //calculate the pde coefficients using the solution and the boundary values for the solution
        //
        double bc_Kr, bc_dKr,bc_Kr_ext, bc_dKr_ext, bc_Krn, bc_dKrn, thetaW_ext, thetaWn_ext, thetaW_bc_ext;
        const double rho_ext = ebqe_rho.data()[ebNE_kb];
        const double rho_velocity_ext = std::fabs(rho_ext) > 1.0e-12 ? rho_ext : rho;

        // EV exterior boundary closure.
        double dm_du_n_ext = 0.0, dkr_du_n_ext = 0.0;
        double dmn_du_n_ext = 0.0, dkrn_du_n_ext = 0.0;
        double bc_dm_du_n = 0.0, bc_dkr_du_n = 0.0;
        double df_du_n_ext[nSpace], dfn_du_n_ext[nSpace], bc_df_du_n[nSpace];
        double da_du_n_ext[nnz], dan_du_n_ext[nnz], bc_da_du_n[nnz];
        for (int I = 0; I < nSpace; I++) {
          df_du_n_ext[I] = 0.0; dfn_du_n_ext[I] = 0.0; bc_df_du_n[I] = 0.0;
        }
        for (int ii = 0; ii < nnz; ii++) {
          da_du_n_ext[ii] = 0.0; dan_du_n_ext[ii] = 0.0; bc_da_du_n[ii] = 0.0;
        }
        double u_n_ext_qp = 0.0, u_n_ext_qp_old = 0.0;
        ck.valFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element], u_n_ext_qp);
        ck.valFromDOF(u_dof_n_old.data(), &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element], u_n_ext_qp_old);
        const double bc_u_n_ext_qp = isDOFBoundary_n.data()[ebNE_kb] * ebqe_bc_u_n_ext.data()[ebNE_kb]
                                   + (1 - isDOFBoundary_n.data()[ebNE_kb]) * u_n_ext_qp;
        evaluateCoefficients_from_Se(a_rowptr.data(), a_colind.data(), rho, rho_ext, beta, gravity.data(),
                                     alpha.data()[elementMaterialTypes.data()[eN]], n.data()[elementMaterialTypes.data()[eN]],
                                     thetaR.data()[elementMaterialTypes.data()[eN]], thetaSR.data()[elementMaterialTypes.data()[eN]],
                                     &KWs.data()[elementMaterialTypes.data()[eN] * nnz], u_ext, u_n_ext_qp,
                                     m_ext, dm_ext, dm_du_n_ext, f_ext, df_ext, df_du_n_ext, a_ext, da_ext, da_du_n_ext,
                                     as_ext, bc_Kr, bc_dKr, dkr_du_n_ext, thetaW_ext);
        evaluateCoefficients_from_Se(a_rowptr.data(), a_colind.data(), rho, rho_ext, beta, gravity.data(),
                                     alpha.data()[elementMaterialTypes.data()[eN]], n.data()[elementMaterialTypes.data()[eN]],
                                     thetaR.data()[elementMaterialTypes.data()[eN]], thetaSR.data()[elementMaterialTypes.data()[eN]],
                                     &KWs.data()[elementMaterialTypes.data()[eN] * nnz], un_ext, u_n_ext_qp_old,
                                     mn_ext, dmn_ext, dmn_du_n_ext, fn_ext, dfn_ext, dfn_du_n_ext, an_ext, dan_ext, dan_du_n_ext,
                                     asn_ext, bc_Krn, bc_dKrn, dkrn_du_n_ext, thetaWn_ext);
        evaluateCoefficients_from_Se(a_rowptr.data(), a_colind.data(), rho, rho_ext, beta, gravity.data(),
                                     alpha.data()[elementMaterialTypes.data()[eN]], n.data()[elementMaterialTypes.data()[eN]],
                                     thetaR.data()[elementMaterialTypes.data()[eN]], thetaSR.data()[elementMaterialTypes.data()[eN]],
                                     &KWs.data()[elementMaterialTypes.data()[eN] * nnz], bc_u_ext, bc_u_n_ext_qp,
                                     bc_m_ext, bc_dm_ext, bc_dm_du_n, bc_f_ext, bc_df_ext, bc_df_du_n, bc_a_ext, bc_da_ext, bc_da_du_n,
                                     bc_as_ext, bc_Kr_ext, bc_dKr_ext, bc_dkr_du_n, thetaW_bc_ext);
        ebqe_theta.data()[ebNE_kb] = thetaW_ext;
        
        //
        //Calculate Darcy Velocity at external faces
        //
        
        // double  darcy_velocity_loc_ext[nSpace];
        // for (int I = 0; I < nSpace; I++) { darcy_velocity_loc_ext[I] = 0.0; }
        
        // for (int I = 0; I < nSpace; I++) {
        //   for (int J = 0; J < nSpace; J++) { darcy_velocity_loc_ext[I] -= bc_Kr * KWs.data()[elementMaterialTypes[eN] * nSpace * nSpace + I * nSpace + J] * (grad_u_ext[J]+  gravity.data()[J]); }
        // }
        // for (int I = 0; I < nSpace; I++) { ebqe_velocity_ext_couple.data()[ebNE_kb_nSpace + I] = darcy_velocity_loc_ext[I] ; }
        
        double ext_pressure_gradient[nSpace];
        for (int J = 0; J < nSpace; ++J)
          ext_pressure_gradient[J] = grad_u_ext[J] - rho_velocity_ext * gravity.data()[J];

        for (int I = 0; I < nSpace; ++I) {
          double acc = 0.0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I+1]; ++ii) {
            const proteus_csr_index_t J = a_colind.data()[ii];
            acc += (a_ext[ii] / rho_velocity_ext) * ext_pressure_gradient[J];
          }
          ebqe_velocity_ext.data()[ebNE_kb_nSpace + I] = -acc;
          ebqe_velocity_ext_couple.data()[ebNE_kb_nSpace + I] = -acc;
        }
        bool useConsistentFlux=false;
        double grad_u_n_ext_b[nSpace];
        ck.gradFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial_trace, grad_u_n_ext_b);
        const int    mat_b0  = elementMaterialTypes.data()[eN];
        const double alpha_b0 = alpha.data()[mat_b0];
        const double n_vg_b0  = n.data()[mat_b0];
        const double krn_end_b0 = krn_end.data()[mat_b0];
        const double *KWs_b0  = &KWs.data()[mat_b0 * nnz];
        const double phi_b0   = thetaR.data()[mat_b0] + thetaSR.data()[mat_b0];
        const double S_wr_b0  = thetaR.data()[mat_b0] / phi_b0;
        const double one_m_Sr_b0 = 1.0 - S_wr_b0;
        const double Se_trap_L3616 = 1.0 - S_gr.data()[mat_b0] / one_m_Sr_b0;  // gas-only residual trapping
        const double p_clb0   = fmax(u_ext, 1.0e2);
        ::m_comp_co2::flash::FlashState fsb0 =
            ::m_comp_co2::flash::flashPZ(p_clb0, u_n_ext_qp, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        double Sgb0 = fsb0.S_g, dSgb0_dp = fsb0.dS_g_dp, dSgb0_dz = fsb0.dS_g_dz;
        // Per-rock closure: with vertex (Lobatto) boundary quadrature this point is
        // a face vertex; at an interface node read this element's rock's S_r.
        if (per_rock) {
          int a_v = -1;
          for (int a = 0; a < nDOF_trial_element; a++)
            if (u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + a] > 1.0 - 1.0e-12) a_v = a;
          // A non-vertex point (non-Lobatto boundary rule) keeps the flash S_g: this
          // loop only uses the closure for diagnostics and the IIPG consistent
          // flux, not for a residual term.  The ve marking then covers the vertices
          // of the face.
          const bool on_dir = isSeepageFace.data()[ebNE] || isDOFBoundary_u.data()[ebNE_kb] || isDOFBoundary_n.data()[ebNE_kb];
          if (a_v >= 0) {
            const proteus_index_t gv = u_l2g.data()[eN_nDOF_trial_element + a_v];
            if (node_multi[gv]) {
              const proteus_index_t o = gv * nRock + mat_b0;
              Sgb0 = rS[o];  dSgb0_dp = rS_dp[o];  dSgb0_dz = rS_dz[o];
            }
            // This loop and the comp-1 one evaluate k_r from S_r on these faces,
            // so their nodes keep the uniform closure (slab samples, node_iface loop).
            if (on_dir) ve_dir[gv] = 1;
          } else if (on_dir) {
            for (int a = 0; a < nDOF_trial_element; a++)
              for (int k2 = 0; k2 < nQuadraturePoints_elementBoundary; k2++)
                if (u_trial_trace_ref.data()[(ebN_local * nQuadraturePoints_elementBoundary + k2) * nDOF_test_element + a] > 1.0e-12)
                  ve_dir[u_l2g.data()[eN_nDOF_trial_element + a]] = 1;
          }
        }
        const double Sab0 = 1.0 - Sgb0;
        const double Se_rawb0 = (Sab0 - S_wr_b0)/one_m_Sr_b0;
        double Se_ab0, dSeb0_dp, dSeb0_dz;
        if (Se_rawb0<=0.0){Se_ab0=0.0;dSeb0_dp=0.0;dSeb0_dz=0.0;}
        else if (Se_rawb0>=1.0){Se_ab0=1.0;dSeb0_dp=0.0;dSeb0_dz=0.0;}
        else {Se_ab0=Se_rawb0;dSeb0_dp=-dSgb0_dp/one_m_Sr_b0;dSeb0_dz=-dSgb0_dz/one_m_Sr_b0;}
        double KWrb0=0,DKWrb0=0,thWb0=0,DthWb0=0,KNrb0=0,DKNrb0=0,pcb0=0,dpc_dSeb0=0,d2pcb0=0;
        if (PSK_TYPE_member == 1) {
          proteus::m_comp_co2::psk::bc_wetting_from_Se(Se_ab0, alpha_b0, n_vg_b0, thetaR.data()[mat_b0], thetaSR.data()[mat_b0], thWb0, DthWb0, KWrb0, DKWrb0);
          proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se_ab0, alpha_b0, n_vg_b0, KNrb0, DKNrb0, Se_trap_L3616);
          proteus::m_comp_co2::psk::bc_pc_from_Se(Se_ab0, alpha_b0, n_vg_b0, bc_Se_min.data()[mat_b0], pcb0, dpc_dSeb0, d2pcb0);
        } else {
          proteus::m_comp_co2::psk::vgm_wetting_from_Se(Se_ab0, alpha_b0, n_vg_b0, thetaR.data()[mat_b0], thetaSR.data()[mat_b0], thWb0, DthWb0, KWrb0, DKWrb0);
          proteus::m_comp_co2::psk::vgm_kr_nonwetting_from_Se(Se_ab0, alpha_b0, n_vg_b0, KNrb0, DKNrb0, Se_trap_L3616);
          proteus::m_comp_co2::psk::vgm_pc_from_Se(Se_ab0, alpha_b0, n_vg_b0, pcb0, dpc_dSeb0, d2pcb0);
        }
        KNrb0 *= krn_end_b0; DKNrb0 *= krn_end_b0;
        const double pcpb0 = dpc_dSeb0/one_m_Sr_b0;
        const double dpcpb0_dp = (d2pcb0/one_m_Sr_b0)*dSeb0_dp;
        const double dpcpb0_dz = (d2pcb0/one_m_Sr_b0)*dSeb0_dz;
        const double dMmb0 = ::m_comp_co2::eos::M_CO2_KG - ::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_gb0 = fsb0.Y*::m_comp_co2::eos::M_CO2_KG + (1.0-fsb0.Y)*::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_ab0 = fsb0.X*::m_comp_co2::eos::M_CO2_KG + (1.0-fsb0.X)*::m_comp_co2::eos::M_H2O_KG;
        const double rgmb0 = fsb0.rho_g*Mbar_gb0, ramb0 = fsb0.rho_a*Mbar_ab0;
        const double drgmb0_dp = fsb0.drho_g_dp*Mbar_gb0 + fsb0.rho_g*fsb0.dY_dp*dMmb0;
        const double drgmb0_dz =                            fsb0.rho_g*fsb0.dY_dz*dMmb0;
        const double dramb0_dp = fsb0.drho_a_dp*Mbar_ab0 + fsb0.rho_a*fsb0.dX_dp*dMmb0;
        const double dramb0_dz = fsb0.drho_a_dz*Mbar_ab0 + fsb0.rho_a*fsb0.dX_dz*dMmb0;
        const double Agb0 = fsb0.rho_g*(1.0-fsb0.Y), Aab0 = fsb0.rho_a*(1.0-fsb0.X);
        const double dAgb0_dp = fsb0.drho_g_dp*(1.0-fsb0.Y) - fsb0.rho_g*fsb0.dY_dp;
        const double dAgb0_dz =                              - fsb0.rho_g*fsb0.dY_dz;
        const double dAab0_dp = fsb0.drho_a_dp*(1.0-fsb0.X) - fsb0.rho_a*fsb0.dX_dp;
        const double dAab0_dz = fsb0.drho_a_dz*(1.0-fsb0.X) - fsb0.rho_a*fsb0.dX_dz;
        double F0n_b = 0.0;
        double valp_b[nSpace], valz_b[nSpace];
        for (int I=0;I<nSpace;I++){
          double ugI=0,uaI=0,dugp=0,dugz=0,duap=0,duaz=0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I];ii<a_rowptr.data()[I+1];ii++){
            const proteus_csr_index_t J=a_colind.data()[ii];
            const double Kii=KWs_b0[ii];
            const double Mob_g=KNrb0*Kii/mu_n, Mob_a=KWrb0*Kii;
            const double dMobg_dp=(DKNrb0*Kii/mu_n)*dSeb0_dp, dMobg_dz=(DKNrb0*Kii/mu_n)*dSeb0_dz;
            const double dMoba_dp=(DKWrb0*Kii)*dSeb0_dp, dMoba_dz=(DKWrb0*Kii)*dSeb0_dz;
            const double gJ=gravity.data()[J];
            const double gradSa=-(dSgb0_dp*grad_u_ext[J]+dSgb0_dz*grad_u_n_ext_b[J]);
            const double gp_a=grad_u_ext[J]-ramb0*gJ;
            const double gp_g=grad_u_ext[J]+pcpb0*gradSa-rgmb0*gJ;
            ugI-=Mob_g*gp_g; uaI-=Mob_a*gp_a;
            const double dgradSa_dp=-(fsb0.d2S_g_dp2*grad_u_ext[J]+fsb0.d2S_g_dpdz*grad_u_n_ext_b[J]);
            const double dgradSa_dz=-(fsb0.d2S_g_dpdz*grad_u_ext[J]+fsb0.d2S_g_dz2*grad_u_n_ext_b[J]);
            const double dgpg_dp=dpcpb0_dp*gradSa+pcpb0*dgradSa_dp-drgmb0_dp*gJ;
            const double dgpg_dz=dpcpb0_dz*gradSa+pcpb0*dgradSa_dz-drgmb0_dz*gJ;
            dugp-=dMobg_dp*gp_g+Mob_g*dgpg_dp;
            dugz-=dMobg_dz*gp_g+Mob_g*dgpg_dz;
            duap-=dMoba_dp*gp_a+Mob_a*(-dramb0_dp*gJ);
            duaz-=dMoba_dz*gp_a+Mob_a*(-dramb0_dz*gJ);
          }
          F0n_b += (Agb0*ugI + Aab0*uaI) * normal[I];
          valp_b[I] = (dAgb0_dp*ugI + Agb0*dugp + dAab0_dp*uaI + Aab0*duap);
          valz_b[I] = (dAgb0_dz*ugI + Agb0*dugz + dAab0_dz*uaI + Aab0*duaz);
        }
        const double penb0 = ebqe_penalty_ext.data()[ebNE_kb];
        (void)valz_b;
        {
          const int isSeep = isSeepageFace.data()[ebNE];
          if (isSeep || isDOFBoundary_u.data()[ebNE_kb]) {
            const double bc_u_pen = isSeep ? 0.0 : bc_u_ext;
            const double pen_term = penb0*(u_ext - bc_u_pen);
            flux_ext  = F0n_b + pen_term;     // consistent -> TransportMatrix*
            // penalty -> globalResidual.  With the two-point flux no p-Dirichlet
            // point gets the penalty: on an open face the boundary pass carries
            // the flux, and a point of a face that is not open (e.g. the top
            // corner of a side wall) is a wall.
            bflux_ext = (twoPointBoundaryFlux && !isSeep) ? 0.0 : pen_term;
            if (isSeep && flux_ext <= 0.0) { flux_ext = 0.0; bflux_ext = 0.0; }
          } else {
            flux_ext  = ebqe_bc_flux_ext[ebNE_kb];
            bflux_ext = ebqe_bc_flux_ext[ebNE_kb];
          }
        }

        ebqe_flux.data()[ebNE_kb] = flux_ext;

        anb_seepage_flux             = seepagefluxcalculator(anb_seepage_flux, isSeepageFace.data()[ebNE], dS, flux_ext);
        anb_seepage_flux_n.data()[0] = anb_seepage_flux;
        ebqe_u.data()[ebNE_kb]       = u_ext;
        //
        //update residuals
        //
        for (int i = 0; i < nDOF_test_element; i++) {
          if (useConsistentFlux) {
            elementResidual_u[i] += ck.ExteriorElementBoundaryFlux(flux_ext, u_test_dS[i]);
          } else {
            elementResidual_u[i] += ck.ExteriorElementBoundaryFlux(bflux_ext, u_test_dS[i]);
          }
        } //i
        for (int j = 0; j < nDOF_trial_element; j++) {
          if (useConsistentFlux) {
          exteriorNumericalFluxJacobian(a_rowptr.data(), a_colind.data(), isDOFBoundary_u.data()[ebNE_kb], normal, a_ext, da_ext, grad_u_ext, &u_grad_trial_trace[j * nSpace], df_ext, u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + j],
                                        ebqe_penalty_ext.data()[ebNE_kb], //penalty,
                                        fluxJacobian_u_u[j]);
          } else {
            // P3c boundary (STAB=2): compositional comp-0 flux Jacobian.
            // Consistent d(F_0.n)/d(p_j) -> fluxJacobian_u_u (TransportMatrix*);
            // penalty -> bfluxJacobian_u_u (globalJacobian).  value/grad blocks
            // reuse valp_b + the stored flash/psk state (FD-verified, b0test).
            // (0,1) cross-block not assembled here (matches the original).
            if (isDOFBoundary_u.data()[ebNE_kb]) {
              const double trial_j = u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + j];
              double accp = 0.0;
              for (int I=0;I<nSpace;I++){
                accp += normal[I]*valp_b[I]*trial_j;
                for (proteus_csr_index_t ii = a_rowptr.data()[I];ii<a_rowptr.data()[I+1];ii++){
                  const proteus_csr_index_t J=a_colind.data()[ii];
                  const double Kii=KWs_b0[ii];
                  const double Mob_g=KNrb0*Kii/mu_n, Mob_a=KWrb0*Kii;
                  const double dFdgp = Agb0*(-Mob_g*(1.0 - pcpb0*dSgb0_dp)) + Aab0*(-Mob_a);
                  accp += normal[I]*dFdgp*u_grad_trial_trace[j*nSpace + J];
                }
              }
              fluxJacobian_u_u[j]  = accp;            // consistent (no penalty)
              bfluxJacobian_u_u[j] = (twoPointBoundaryFlux && !isSeepageFace.data()[ebNE]) ? 0.0 : penb0*trial_j;   // penalty (none with the two-point flux)
            } else {
              fluxJacobian_u_u[j]  = 0.0;
              bfluxJacobian_u_u[j] = 0.0;
            }
          }
          exteriorNumericalFluxJacobian(a_rowptr.data(), a_colind.data(),
              isDOFBoundary_u.data()[ebNE_kb], normal,
              asn_ext, dan_ext, grad_u_ext,
              &u_grad_trial_trace[j * nSpace], dfn_ext,
              u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + j],
              ebqe_penalty_ext.data()[ebNE_kb],
              fluxJacobian_un_un[j]);
        } //j
        //
        //update the element and global residual storage
        //
        for (int i = 0; i < nDOF_test_element; i++) {
          proteus_index_t eN_i = eN * nDOF_test_element + i;
          for (int j = 0; j < nDOF_trial_element; j++) {
            proteus_index_t ebN_i_j = ebN * 4 * nDOF_test_X_trial_element + i * nDOF_trial_element + j;
            if (useConsistentFlux) {
              globalJacobian.data()[csrRowIndeces_u_u[eN_i] + csrColumnOffsets_eb_u_u[ebN_i_j]] += fluxJacobian_u_u[j] * u_test_dS[i];
            } else {
              globalJacobian.data()[csrRowIndeces_u_u[eN_i] + csrColumnOffsets_eb_u_u[ebN_i_j]] += bfluxJacobian_u_u[j] * u_test_dS[i];
            }
          } //j
        } //i
      } //kb
      // comp-0 rows are indexed by FREE DOF (r_l2g) and Dirichlet-masked, as in
      // the element loop's H2O scatter.  u_l2g (mesh node) is only equal to
      // r_l2g because the decks keep Dirichlet DOFs free (weak-Dirichlet DOF sets).
      for (int i = 0; i < nDOF_test_element; i++) {
          const proteus_index_t fi = r_l2g.data()[eN * nDOF_test_element + i];
          globalResidual.data()[offset_u + stride_u * fi] += bc_mask.data()[fi] * elementResidual_u[i];
      }//i
    } //ebNE
    /////////////////////////////////////////////////////////////////
    // COMPUTE SMOOTHNESS INDICATOR and NORMALIZE ENTROPY RESIDUAL //
    /////////////////////////////////////////////////////////////////
    // NOTE: see NCLS.h for a different but equivalent implementation of this.
    for (int i = 0; i < numDOFs_u; i++) {
      double gi[nSpace], Cij[nSpace], xi[nSpace], etaMaxi, etaMini;
      const int node_i = freeDOFToNode_u.data()[i];
      double solni = u_free_dof_old[i];
      for (int I = 0; I < nSpace; I++) {
        solni -= rho_dof[i] * gravity.data()[I] * mesh_dof.data()[node_i * 3 + I];
      }
      if (STABILIZATION_TYPE == STABILIZATION::EV_Stab) //EV Stabilization
      {
        // For eta min and max
        etaMaxi = fabs(eta[i]);
        etaMini = fabs(eta[i]);
      }
      // initialize gi and compute xi
      for (int I = 0; I < nSpace; I++) {
        gi[I] = 0.;
        xi[I] = mesh_dof.data()[node_i * 3 + I];
      }
      // for smoothness indicator //
      double alpha_numerator_pos = 0., alpha_numerator_neg = 0., alpha_denominator_pos = 0., alpha_denominator_neg = 0.;
      for (proteus_csr_index_t offset = csrRowIndeces_DofLoops.data()[i]; offset < csrRowIndeces_DofLoops.data()[i + 1]; offset++) { // First loop in j (sparsity pattern)
        proteus_csr_index_t j = csrColumnOffsets_DofLoops.data()[offset];
        const proteus_csr_index_t full_offset = full_offset_from_compact(i, j);
        assert(full_offset >= 0);
        const int node_j = freeDOFToNode_u.data()[j];
        if (STABILIZATION_TYPE == STABILIZATION::EV_Stab) //EV Stabilization
        {
          // COMPUTE ETA MIN AND ETA MAX //
          etaMaxi = fmax(etaMaxi, fabs(eta[j]));
          etaMini = fmin(etaMini, fabs(eta[j]));
        }
        double solnj = u_free_dof_old[j];
        for (int I = 0; I < nSpace; I++) {
          solnj -= rho_dof[j] * gravity.data()[I] * mesh_dof.data()[node_j * 3 + I];
        }
        // Update Cij matrices
        Cij[0] = Cx[full_offset];
#if nSpace == 2
        Cij[1] = Cy[full_offset];
#endif
#if nSpace == 3
        Cij[2] = Cz[full_offset];
#endif
        // COMPUTE gi VECTOR. gi=1/mi*sum_j(Cij*solj)
        for (int I = 0; I < nSpace; I++) gi[I] += Cij[I] * solnj;

        // COMPUTE numerator and denominator of smoothness indicator
        double alpha_num = solni - solnj;
        if (alpha_num >= 0.) {
          alpha_numerator_pos += alpha_num;
          alpha_denominator_pos += alpha_num;
        } else {
          alpha_numerator_neg += alpha_num;
          alpha_denominator_neg += fabs(alpha_num);
        }
      }
      // scale g vector by lumped mass matrix
      //double mass_matrix_error = abs(ML.data()[i] - ML2[i]);
      //if (mass_matrix_error > 1.0e-16) std::cout << mass_matrix_error<<" ML " << ML.data()[i] << '\t' << ML2[i] << std::endl;
      for (int I = 0; I < nSpace; I++) gi[I] /= ML.data()[i];
      if (STABILIZATION_TYPE == STABILIZATION::EV_Stab) //EV Stab
      {
        // Normalizae entropy residual
        global_entropy_residual[i] *= etaMini == etaMaxi ? 0. : 2 * cE / (etaMaxi - etaMini);
        quantDOFs.data()[i] = fabs(global_entropy_residual[i]);
      }

      // Now that I have the gi vectors, I can use them for the current i-th DOF
      double SumPos = 0., SumNeg = 0.;
      for (proteus_csr_index_t offset = csrRowIndeces_DofLoops.data()[i]; offset < csrRowIndeces_DofLoops.data()[i + 1]; offset++) { // second loop in j (sparsity pattern)
        proteus_csr_index_t j = csrColumnOffsets_DofLoops.data()[offset];
        const proteus_csr_index_t full_offset = full_offset_from_compact(i, j);
        assert(full_offset >= 0);
        // compute gi*(xi-xj)
        double gi_times_x = 0.;
        for (int I = 0; I < nSpace; I++) {
          gi_times_x += gi[I] * delta_x_ij.data()[full_offset * 3 + I];
        }
        // compute the positive and negative part of gi*(xi-xj)
        SumPos += gi_times_x > 0 ? gi_times_x : 0;
        SumNeg += gi_times_x < 0 ? gi_times_x : 0;
      }
      double sigmaPosi  = fmin(1., (fabs(SumNeg) + 1E-15) / (SumPos + 1E-15));
      double sigmaNegi  = fmin(1., (SumPos + 1E-15) / (fabs(SumNeg) + 1E-15));
      double alpha_numi = fabs(sigmaPosi * alpha_numerator_pos + sigmaNegi * alpha_numerator_neg);
      double alpha_deni = sigmaPosi * alpha_denominator_pos + sigmaNegi * alpha_denominator_neg;
      if (IS_BETAij_ONE == 1) {
        alpha_numi = fabs(alpha_numerator_pos + alpha_numerator_neg);
        alpha_deni = alpha_denominator_pos + alpha_denominator_neg;
      }
      double alphai       = alpha_numi / (alpha_deni + 1E-15);
      quantDOFs.data()[i] = alphai;

      if (POWER_SMOOTHNESS_INDICATOR == 0) psi[i] = 1.0;
      else psi[i] = std::pow(alphai, POWER_SMOOTHNESS_INDICATOR); //NOTE: they use alpha^2 in the paper
    }
    // FCT (FCT_n == 1, FCT_COMPOSITION.md): Newton solves the low-order (upwind)
    // residual; nothing FCT enters globalResidual.  This routine leaves the
    // limiter's inputs from the current iterate: mLow_n / mLow (nodal CO2 / H2O
    // masses) and dt_times_fH_minus_fL_n (dt x the antidiffusive aqueous-composition
    // flux per edge, DOF-graph loop).  After Newton converges it calls
    // LevelModel.FCTStep (the proteus FCT hook, as Richards' semi-implicit FCT):
    // FCTStep pass 1 -> ghost-scatter Rpos_n/Rneg_n -> pass 2, which corrects the
    // masses and inverts them to (p, z).
    if (STABILIZATION_TYPE == STABILIZATION::Implicit_FCT) {
      // Legacy in-Newton injection (kept for STAB=Implicit_FCT only; the
      // Python Coefficients class rejects Implicit_FCT, so this is dead).
      for (proteus_index_t i=0; i<numDOFs; i++) {
        globalResidual.data()[offset_u + stride_u * i] += fluxCorrection.data()[i];
      }
      for (int i_n = 0; i_n < numDOFs_n; i_n++) {
        globalResidual.data()[offset_n + stride_n * i_n] += fluxCorrection_n.data()[i_n];
      }
    }

    // ============================================================================
    // Component-1 (S_n) -- upwind gas-potential flux on the conserved m_n.
    //
    // The gas equation is recast in potential form:
    //   d(phi*rho_n*S_n)/dt + div F_n = source/sink
    //   F_n = -lambda_n K grad(Phi_n)
    //   Phi_n   = u_w + p_c(S_n) - rho_n g . x
    //   lambda_n(S_n,p_n) = rho_n(p_n) * k_rn(S_n) / mu_n
    // Darcy, capillary, and buoyancy collapse into the single edge flux.
    // ============================================================================

    // -------- Per-DOF nodal CO2 mass (m_c, mc_old for the lumped mass). --------
    // rho_n_phi_dof (= lumped phi*N) and ML_n were projected above for the
    // invert(COMPONENT=1) path; reuse them here.  Compositional (p,z):
    //   m_c = (phi*N) * z (= u_n).  invert: z = m_c / (phi*N).
    std::vector<double> m_n_DOF(numDOFs_n, 0.0);
    std::vector<double> mn_n_DOF(numDOFs_n, 0.0);
    for (int i_n = 0; i_n < numDOFs_n; i_n++) {
      const double sat     = u_dof_n.data()[i_n];      // z at DOF i (current)
      const double sat_old = u_dof_n_old.data()[i_n];  // z at DOF i (t^n)
      m_n_DOF[i_n]  = rho_n_phi_dof[i_n] * sat;
      mn_n_DOF[i_n] = rho_n_phi_dof_old[i_n] * sat_old;   // old mass uses OLD phi*N
      mn_n.data()[i_n]        = mn_n_DOF[i_n];     // diagnostic
      quantDOFs_n.data()[i_n] = 0.0;                // reset
    }

    double diag_sumF = 0.0, diag_absF = 0.0;

    // Zero the per-node gas-residual budget (6 slots, term-major over numDOFs_n).
    const bool have_gas_budget = (gas_budget_node.size() >= (size_t)(6 * numDOFs_n));
    if (have_gas_budget)
      for (int s = 0; s < 6 * numDOFs_n; ++s) gas_budget_node.data()[s] = 0.0;

    // z smoothness indicator psi_n = alpha^2 at z^n for the cE z graph viscosity
    // below (STAB 1 and 2), computed by m_comp_co2.py (LevelModel.getResidual) and
    // ghost-synced there: a ghost node's local stencil is incomplete, and both
    // ranks of a partition edge must use the same max(psi_i, psi_j) or the
    // viscous CO2 flux does not cancel.  1.0 when cE = 0 or STAB 0.
    proteus::pyarray<double> &psi_n = args.array<double>("psi_n");
    std::vector<int> node_iface(numDOFs_n, 0);
    {
      std::vector<int> node_mat0(numDOFs_n, -1);
      // Slab samples of the per-rock closure, gathered once (node_ve_ready = 0;
      // m_comp_co2.py then copies the owners' rows onto ghost nodes, whose
      // element star is incomplete).  Rock r's part of element e at vertex a is
      // the barycentric dual {lambda_a >= lambda_b}, measure |e| / (d + 1) = the
      // lumped weight of node_rock_W in any dimension: the union of the d! flag
      // sub-simplices (x_a, midpoint of a b_1, centroid of a b_1 b_2, ...,
      // centroid of e), each |e| / (d + 1)!.  Each flag is sampled at the
      // centroids of its L-fold barycentric subdivision ((d + 1)!^L
      // equal-volume pieces), L the smallest with d! (d + 1)!^L >= nVE samples
      // per element vertex: 1D L = 6 (the 64 midpoints of the half element =
      // column_1d.py), 2D L = 2 (72), 3D L = 1 (144).  zeta is affine on a flag,
      // so a sample is the barycentric combination of the flag vertices' zeta.
      const bool ve_fill = per_rock && !node_ve_ready;
      const int  nV = nSpace + 1;
      int fact_v = 1, nRef = 0;
      std::vector<double> ve_ref;                       // [sample][barycentric]
      std::vector<std::vector<std::pair<double, double> > > ve_samp;   // (zeta, weight) per (node, rock)
      double vol_ref = 0.0;
      if (ve_fill) {
        if (nDOF_mesh_trial_element != nV || nDOF_trial_element != nV)
          throw std::runtime_error("m_comp_co2: per_rock_closure slab samples need P1 on affine simplices");
        int fact_d = 1;
        for (int k = 2; k <= nSpace; k++) fact_d *= k;
        for (int k = 2; k <= nV; k++)     fact_v *= k;
        int ve_L = 0;
        for (long cnt = fact_d; cnt < nVE; cnt *= fact_v) ve_L++;
        std::vector<double> sub(nV * nV, 0.0);          // [simplex][vertex][barycentric]
        for (int k = 0; k < nV; k++) sub[k * nV + k] = 1.0;
        for (int lev = 0; lev < ve_L; lev++) {
          std::vector<double> nsub;
          for (size_t s = 0; s < sub.size() / (nV * nV); s++) {
            int perm[nSpace + 1];
            for (int k = 0; k < nV; k++) perm[k] = k;
            do {                                        // vertex k = mean of perm[0..k]
              for (int k = 0; k < nV; k++)
                for (int c = 0; c < nV; c++) {
                  double v = 0.0;
                  for (int m = 0; m <= k; m++) v += sub[(s * nV + perm[m]) * nV + c];
                  nsub.push_back(v / (k + 1));
                }
            } while (std::next_permutation(perm, perm + nV));
          }
          sub.swap(nsub);
        }
        nRef = static_cast<int>(sub.size()) / (nV * nV);
        ve_ref.assign(nRef * nV, 0.0);
        for (int s = 0; s < nRef; s++)
          for (int c = 0; c < nV; c++)
            for (int k = 0; k < nV; k++) ve_ref[s * nV + c] += sub[(s * nV + k) * nV + c] / nV;
        ve_samp.resize(static_cast<size_t>(numDOFs_n) * nRock);
        for (int k = 0; k < nQuadraturePoints_element; k++) vol_ref += dV_ref.data()[k];
      }
      for (proteus_index_t eN = 0; eN < nElements_global; eN++) {
        const int mat_eN_if = elementMaterialTypes.data()[eN];
        double w_s = 0.0, elev[nSpace + 1];
        if (ve_fill) {
          double jac_v[nSpace * nSpace], jacDet_v, jacInv_v[nSpace * nSpace], x_v, y_v, z_v;
          ck.calculateMapping_element(eN, 0, mesh_dof.data(), mesh_l2g.data(), mesh_trial_ref.data(), mesh_grad_trial_ref.data(),
                                      jac_v, jacDet_v, jacInv_v, x_v, y_v, z_v);
          w_s = std::fabs(jacDet_v) * vol_ref / (fact_v * nRef);   // one sample of one flag
          for (int b = 0; b < nV; b++) {                // height -g.x / |g| (0 without gravity)
            const proteus_index_t nb = mesh_l2g.data()[eN * nDOF_mesh_trial_element + b];
            elev[b] = 0.0;
            for (int I = 0; I < nSpace; I++)
              if (g_mag > 0.0) elev[b] -= gravity.data()[I] * mesh_dof.data()[nb * 3 + I] / g_mag;
          }
        }
        for (int a = 0; a < nDOF_trial_element; a++) {
          const proteus_index_t gN = u_l2g.data()[eN * nDOF_trial_element + a];
          if (node_mat0[gN] < 0)            node_mat0[gN] = mat_eN_if;
          else if (node_mat0[gN] != mat_eN_if) node_iface[gN] = 1;
          if (ve_fill && node_multi[gN]) {
            std::vector<std::pair<double, double> > &S = ve_samp[static_cast<size_t>(gN) * nRock + mat_eN_if];
            int oth[nSpace + 1], no = 0;
            for (int b = 0; b < nV; b++) if (b != a) oth[no++] = b;
            do {
              double zf[nSpace + 1], acc = 0.0;         // zeta at the flag vertices
              zf[0] = 0.0;
              for (int k = 1; k < nV; k++) {
                acc += elev[oth[k - 1]] - elev[a];
                zf[k] = acc / (k + 1);
              }
              for (int s = 0; s < nRef; s++) {
                double zs = 0.0;
                for (int k = 0; k < nV; k++) zs += ve_ref[s * nV + k] * zf[k];
                S.push_back(std::make_pair(fmin(zs, 0.0), w_s));
              }
            } while (std::next_permutation(oth, oth + nSpace));
          }
        }
      }
      if (ve_fill) {
        // nVE midpoint quantiles of each (node, rock) area distribution, from the
        // top: zeta_q = the height above which a fraction (q + 1/2) / nVE of the
        // area lies, linear between samples' midpoint cumulative areas.
        for (int i = 0; i < numDOFs_n; i++) {
          if (!node_multi[i]) continue;
          for (int r = 0; r < nRock; r++) {
            std::vector<std::pair<double, double> > &S = ve_samp[static_cast<size_t>(i) * nRock + r];
            if (S.empty()) continue;
            std::sort(S.begin(), S.end(), [](const std::pair<double, double> &x, const std::pair<double, double> &y) { return x.first > y.first; });
            double Wt = 0.0;
            for (size_t t = 0; t < S.size(); t++) Wt += S[t].second;
            double cum = 0.0, c_prev = 0.0, z_prev = S[0].first;
            size_t t = 0;
            for (int q = 0; q < nVE; q++) {
              const double target = (q + 0.5) / nVE;
              while (t < S.size() && (cum + 0.5 * S[t].second) / Wt < target) {
                c_prev = (cum + 0.5 * S[t].second) / Wt;  z_prev = S[t].first;
                cum += S[t].second;
                t++;
              }
              double zeta_q = S.back().first;
              if (t < S.size()) {
                const double c_t = (cum + 0.5 * S[t].second) / Wt;
                zeta_q = (t == 0 || c_t <= c_prev) ? S[t].first
                       : z_prev + (S[t].first - z_prev) * (target - c_prev) / (c_t - c_prev);
              }
              node_ve_zeta.data()[i * ncol_ve + r * nVE + q] = zeta_q;
            }
          }
          node_ve_zeta.data()[i * ncol_ve + nRock * nVE] = ve_dir[i] ? 0.0 : 1.0;
        }
      }
    }
    auto comp1_offset = [&](proteus_index_t i_n, proteus_index_t j_n) -> proteus_csr_index_t {
      for (proteus_csr_index_t off = csrRowIndeces_n_DofLoops.data()[i_n];
           off < csrRowIndeces_n_DofLoops.data()[i_n + 1]; ++off)
        if (csrColumnOffsets_n_DofLoops.data()[off] == j_n) return off;
      return -1;
    };
    for (int off = 0; off < NNZ_n; ++off) {
      dLow_n.data()[off]                 = 0.0;
      dEV_n.data()[off]                  = 0.0;
      dt_times_fH_minus_fL_n.data()[off] = 0.0;
    }
    std::vector<double> node_Kdiag(numDOFs_n, 0.0);
    // Richards-style STAB=2 layout: the element loop below only builds the bare
    // transmissibility per rock and the rocks incident to each node; the nodal
    // closure pass and the DOF-graph loop after it assemble storage and flux.
    //   edge_rock/edge_tau: on the comp-1 compact graph, one slot per rock that
    //     touches edge ij, tau^r_ij = max(0, -sum over rock r's elements of T^e_ij):
    //     summed, then clipped once (after the element loop).  Clipping each
    //     element first would add transmissibility wherever an obtuse triangle
    //     gives T^e_ij > 0 and lose linear consistency there; the sum is exact
    //     on a Delaunay mesh.  At a rock interface each rock's slot has only its
    //     own elements (2D: one), so there the clip is still per element.
    //     2D: an edge has <= 2 elements.
    //   node_rock_mat/cnt: the rocks of the elements incident to each node.
    const int MAX_EDGE_ROCKS = (nSpace == 2) ? 2 : ((nSpace == 1) ? 1 : 8);
    const int MAX_NODE_ROCKS = 16;
    std::vector<int>    edge_rock(static_cast<size_t>(NNZ_n) * MAX_EDGE_ROCKS, -1);
    std::vector<double> edge_tau(static_cast<size_t>(NNZ_n) * MAX_EDGE_ROCKS, 0.0);
    // Geometric transmissibility for the diffusion (Dm > 0 or Dm_g > 0), per rock slot
    // like edge_tau: G^r_ij = max(0, -sum over rock r's elements of
    // int grad N_j . grad N_i dV) -- the stiffness without K/mu_w.
    const bool diffusion = (Dm > 0.0 || Dm_g > 0.0);
    std::vector<double> edge_G(diffusion ? static_cast<size_t>(NNZ_n) * MAX_EDGE_ROCKS : 0, 0.0);
    std::vector<int>    node_rock_mat(static_cast<size_t>(numDOFs_n) * MAX_NODE_ROCKS, -1);
    std::vector<int>    node_rock_cnt(numDOFs_n, 0);

    for (proteus_index_t eN = 0; eN < nElements_global; eN++) {
      const int    mat_eN    = elementMaterialTypes.data()[eN];
      const double *KWs_eN   = &KWs.data()[mat_eN * nnz];
      double elementResidual_n[nDOF_test_element];   // injection source only
      double elementMass_n[nDOF_test_element];
      // elementTransport_n collects the bare transmissibility
      //   T^e_ij = int K . grad N_j . grad N_i dV
      // (no density, mobility or p_c: those enter at the edge in the DOF-graph loop).
      double elementTransport_n[nDOF_test_element][nDOF_trial_element];
      // elementStiffness_n: int grad N_j . grad N_i dV (no K), for edge_G.
      double elementStiffness_n[nDOF_test_element][nDOF_trial_element];
      const proteus_index_t eN_nDOF_trial_element = eN * nDOF_trial_element;
      for (int i = 0; i < nDOF_test_element; i++) {
        elementResidual_n[i] = 0.0;
        elementMass_n[i]     = 0.0;
        for (int j = 0; j < nDOF_trial_element; j++) {
          elementTransport_n[i][j] = 0.0;
          elementStiffness_n[i][j] = 0.0;
        }
      }
      for (int k = 0; k < nQuadraturePoints_element; k++) {
        double jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], x_q, y_q, z_q;
        ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(),
                                    mesh_trial_ref.data(), mesh_grad_trial_ref.data(),
                                    jac, jacDet, jacInv, x_q, y_q, z_q);
        const double dV = std::fabs(jacDet) * dV_ref.data()[k];
        double u_grad_trial_qp[nDOF_trial_element * nSpace];
        ck.gradTrialFromRef(&u_grad_trial_ref.data()[k * nDOF_trial_element * nSpace],
                            jacInv, u_grad_trial_qp);
        // Cell loop only accumulates:
        //   elementMass_n[i] = int N_i dV         (lumped row volume, consumed
        //                                          below by time-derivative,
        //                                          R_diss, Q_inj at element scope)
        //   elementTransport_n[i][j] = int K . grad N_j . grad N_i dV
        //                                          (tau_ij used by the
        //                                          post-element-loop upwind
        //                                          potential-flux edge pass)
        // No closure evaluation, no flux residual, no coefficient sensitivities:
        // those collapse into the edge flux F_ij = tau_ij * lambda_up * delta_Phi.
        for (int i = 0; i < nDOF_test_element; i++) {
          const double test_i = u_test_ref.data()[k * nDOF_test_element + i];
          elementMass_n[i] += test_i * dV;
          for (int j = 0; j < nDOF_trial_element; j++) {
            double K_trial_ij = 0.0, G_trial_ij = 0.0;
            for (int I = 0; I < nSpace; I++) {
              const double grad_Ni_I = u_grad_trial_qp[i * nSpace + I];
              G_trial_ij += u_grad_trial_qp[j * nSpace + I] * grad_Ni_I;
              for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
                const proteus_csr_index_t J = a_colind.data()[ii];
                K_trial_ij += KWs_eN[ii] * u_grad_trial_qp[j * nSpace + J] * grad_Ni_I;
              }
            }
            elementTransport_n[i][j] += K_trial_ij * dV;
            elementStiffness_n[i][j] += G_trial_ij * dV;
          }
        }
      } // end QP loop

      // -------- Injection source (CO2 row only). --------
      for (int i = 0; i < nDOF_test_element; i++) {
        const proteus_index_t gi = u_l2g_n.data()[eN * nDOF_test_element + i];   // comp-1 DOF
        node_Kdiag[gi] += fmax(0.0, elementTransport_n[i][i]);          // K-weighted nodal conductance
        if (inj_point_mode == 0) {
          const double Q_inj_n  = injection_dof.data()[gi];
          elementResidual_n[i] -= elementMass_n[i] * Q_inj_n;
          if (fct_mcl == 2 && Q_inj_n > 0.0) mcl_zbar_max.data()[gi] = 1.0;   // injected bar state: pure CO2
          if (have_gas_budget)
            gas_budget_node.data()[3 * numDOFs_n + gi] -= elementMass_n[i] * Q_inj_n;
        }
      }
      if (inj_point_mode == 1) {
        for (int p = 0; p < inj_n_ports; p++) {
          if (inj_element.data()[p] == eN && inj_rate.data()[p] != 0.0) {
            const double qp = inj_rate.data()[p];
            for (int i = 0; i < nDOF_test_element; i++) {
              const double w = inj_weight.data()[p * nDOF_test_element + i];
              elementResidual_n[i] -= qp * w;
              if (fct_mcl == 2 && qp * w > 0.0)
                mcl_zbar_max.data()[u_l2g_n.data()[eN * nDOF_test_element + i]] = 1.0;
              if (have_gas_budget) {
                const proteus_index_t gii = u_l2g_n.data()[eN * nDOF_test_element + i];   // comp-1 DOF
                gas_budget_node.data()[3 * numDOFs_n + gii] -= qp * w;
              }
            }
          }
        }
      }

      // -------- Per-rock transmissibility and node-rock incidence. --------
      for (int i = 0; i < nDOF_test_element; i++) {
        const proteus_index_t zi = u_l2g_n.data()[eN_nDOF_trial_element + i];
        int k = 0;
        while (k < node_rock_cnt[zi] && node_rock_mat[zi * MAX_NODE_ROCKS + k] != mat_eN) k++;
        if (k == node_rock_cnt[zi]) {
          if (k == MAX_NODE_ROCKS)
            throw std::runtime_error("m_comp_co2: more rocks at a node than MAX_NODE_ROCKS");
          node_rock_mat[zi * MAX_NODE_ROCKS + k] = mat_eN;
          node_rock_cnt[zi]++;
        }
        for (int j = 0; j < nDOF_trial_element; j++) {
          if (i == j) continue;
          const double tau_e = -elementTransport_n[i][j];   // signed; clipped after the loop
          const double G_e   = diffusion ? -elementStiffness_n[i][j] : 0.0;
          if (tau_e == 0.0 && G_e == 0.0) continue;
          const proteus_index_t zj = u_l2g_n.data()[eN_nDOF_trial_element + j];
          const proteus_csr_index_t off = comp1_offset(zi, zj);
          if (off < 0)
            throw std::runtime_error("m_comp_co2: element edge missing from the comp-1 DOF graph");
          int s = 0;
          while (s < MAX_EDGE_ROCKS && edge_rock[off * MAX_EDGE_ROCKS + s] != -1
                 && edge_rock[off * MAX_EDGE_ROCKS + s] != mat_eN) s++;
          if (s == MAX_EDGE_ROCKS)
            throw std::runtime_error("m_comp_co2: more rocks on an edge than MAX_EDGE_ROCKS");
          edge_rock[off * MAX_EDGE_ROCKS + s] = mat_eN;
          edge_tau[off * MAX_EDGE_ROCKS + s] += tau_e;
          if (diffusion) edge_G[off * MAX_EDGE_ROCKS + s] += G_e;
        }
      }

      // -------- Distribute the element residual (injection only). --------
      for (int i = 0; i < nDOF_test_element; i++) {
        const proteus_index_t gi = u_l2g_n.data()[eN * nDOF_test_element + i];   // comp-1 DOF
        globalResidual.data()[offset_n + stride_n * gi] += elementResidual_n[i];
        if (have_gas_budget)
          gas_budget_node.data()[5 * numDOFs_n + gi] += elementResidual_n[i];
      }
    } // element loop
    // Clip the summed per-rock transmissibilities (a slot left at 0 carries no flux).
    for (size_t s = 0; s < edge_tau.size(); ++s) edge_tau[s] = fmax(0.0, edge_tau[s]);
    for (size_t s = 0; s < edge_G.size(); ++s)   edge_G[s]   = fmax(0.0, edge_G[s]);

    // ============================================================================
    // Nodal closure pass: evaluateNodeClosure once per (node, incident rock),
    // current iterate and old time level.  At a multi-rock node the per-rock
    // closure's S_r (and, with ve, its slab-averaged k_rn, k_rw, p_c) replace
    // the flash values.  The old level has no p-derivatives cached.
    // ============================================================================
    std::vector<proteus_index_t> node_rock_ptr(numDOFs_n + 1, 0);
    for (int i = 0; i < numDOFs_n; i++) node_rock_ptr[i + 1] = node_rock_ptr[i] + node_rock_cnt[i];
    std::vector<NodeClosure> cl(node_rock_ptr[numDOFs_n]), cl_o(node_rock_ptr[numDOFs_n]);
    for (int i = 0; i < numDOFs_n; i++) {
      const bool multi_i = per_rock && node_multi[i];
      const bool ve_i    = multi_i && node_ve[i];
      for (int k = 0; k < node_rock_cnt[i]; k++) {
        const int    r         = node_rock_mat[i * MAX_NODE_ROCKS + k];
        const double phi_r     = thetaR.data()[r] + thetaSR.data()[r];
        const double S_wr_r    = thetaR.data()[r] / phi_r;
        const double one_m_Sr  = 1.0 - S_wr_r;
        const double Se_trap_r = 1.0 - S_gr.data()[r] / one_m_Sr;     // gas-only residual trapping
        const double cg_r      = krn_end.data()[r] / mu_n;
        const proteus_index_t o = multi_i ? static_cast<proteus_index_t>(i) * nRock + r : 0;
        cl[node_rock_ptr[i] + k] = evaluateNodeClosure(
            alpha.data()[r], n.data()[r], thetaR.data()[r], thetaSR.data()[r], bc_Se_min.data()[r],
            Se_trap_r, cg_r, u_dof.data()[i], u_dof_n.data()[i],
            multi_i, multi_i ? rS[o] : 0.0, multi_i ? rS_dp[o] : 0.0, multi_i ? rS_dz[o] : 0.0,
            ve_i,
            ve_i ? rKn[o] : 0.0, ve_i ? rKn_dp[o] : 0.0, ve_i ? rKn_dz[o] : 0.0,
            ve_i ? rKw[o] : 0.0, ve_i ? rKw_dp[o] : 0.0, ve_i ? rKw_dz[o] : 0.0,
            ve_i ? rPc[o] : 0.0, ve_i ? rPc_dp[o] : 0.0, ve_i ? rPc_dz[o] : 0.0);
        cl_o[node_rock_ptr[i] + k] = evaluateNodeClosure(
            alpha.data()[r], n.data()[r], thetaR.data()[r], thetaSR.data()[r], bc_Se_min.data()[r],
            Se_trap_r, cg_r, u_dof_old.data()[i], u_dof_n_old.data()[i],
            multi_i, multi_i ? rS_o[o] : 0.0, 0.0, multi_i ? rS_dz_o[o] : 0.0,
            ve_i,
            ve_i ? rKn_o[o] : 0.0, 0.0, ve_i ? rKn_dz_o[o] : 0.0,
            ve_i ? rKw_o[o] : 0.0, 0.0, ve_i ? rKw_dz_o[o] : 0.0,
            ve_i ? rPc_o[o] : 0.0, 0.0, ve_i ? rPc_dz_o[o] : 0.0);
      }
    }

    // ============================================================================
    // DOF-graph loop (Richards style): storage and edge flux of BOTH components.
    // For node i, each neighbour j and each rock r on edge ij (two-sided at a
    // rock interface: each side uses its own rock's closure):
    //   F^r_ij = tau^r_ij ( lam_g,up dPhi_g + lam_a,up dPhi_a )
    //   dPhi_g = d(p + p_c) - rho_g,mass,edge g.dx,   dPhi_a = dp - rho_a,mass,edge g.dx
    // CO2 mobilities carry the weights (Y, X), H2O mobilities (1-Y, 1-X); both
    // components share tau, the potentials and the upwind switches, so
    // F_ji = -F_ij edge by edge.  Exact Jacobian w.r.t. (p_i, z_i, p_j, z_j),
    // FD-verified in its element-loop form (edge_flux_test, c0etest).
    // Storage of both components is assembled here too (nodal, one flash).
    // ============================================================================
    for (proteus_index_t i = 0; i < numDOFs_n; i++) {
      const proteus_csr_index_t row_begin = csrRowIndeces_n_DofLoops.data()[i];
      const proteus_csr_index_t row_end   = csrRowIndeces_n_DofLoops.data()[i + 1];
      proteus_csr_index_t off_ii = -1;
      for (proteus_csr_index_t off = row_begin; off < row_end; off++)
        if (csrColumnOffsets_n_DofLoops.data()[off] == i) { off_ii = off; break; }
      if (off_ii < 0)
        throw std::runtime_error("m_comp_co2: diagonal missing from the comp-1 DOF graph");
      const double mwi = bc_mask.data()[i];   // comp-0 Dirichlet mask (free DOF i = node i)
      double R_n_i = 0.0, R_w_i = 0.0;
      // H2O row of a strong-Dirichlet p node (bc_mask = 0): identity; every H2O
      // storage and flux term below is masked by mwi.  The comp-0 FCT
      // predictor arrays (dt_times_fH_minus_fL, mDotLow) stay zero.
      globalJacobian.data()[csrFull_w_w_DofLoops.data()[off_ii]] += (1.0 - mwi);
      mDotLow.data()[i] = 0.0;
      for (proteus_csr_index_t off = row_begin; off < row_end; off++)
        dt_times_fH_minus_fL.data()[csrFull_w_w_DofLoops.data()[off]] = 0.0;
      // CO2 storage ML_i (m_c - m_c^n)/dt, m_c = (phi N)_i z_i (nodal).
      {
        const double z_i     = u_dof_n.data()[i];
        const double m_c     = rho_n_phi_dof[i] * z_i;
        const double m_c_old = rho_n_phi_dof_old[i] * u_dof_n_old.data()[i];
        R_n_i += ML_n[i] * (m_c - m_c_old) / dt;
        if (have_gas_budget)
          gas_budget_node.data()[0 * numDOFs_n + i] += ML_n[i] * (m_c - m_c_old) / dt;
        // (1,1): dm_c/dz = phi N + z phi dN/dz;  (1,0): dm_c/dp = z phi dN/dp.
        globalJacobian.data()[csrFull_n_n_DofLoops.data()[off_ii]] += ML_n[i] * (rho_n_phi_dof[i] + z_i * dphiN_dz_dof[i]) / dt;
        globalJacobian.data()[csrFull_n_w_DofLoops.data()[off_ii]] += ML_n[i] * (z_i * dphiN_dp_dof[i]) / dt;
      }
      // H2O storage ML_i (m_w - m_w^n)/dt, m_w = phi_i N_i (1-z_i): the same nodal
      // flash and pore volume as the CO2 storage.  Dirichlet-masked row.
      {
        const double phi_i   = (ML_n[i] > 0.0) ? PV_n[i] / ML_n[i] : 0.0;
        const double z_i     = u_dof_n.data()[i];
        const double m_w     = phi_i * N_dof[i] * (1.0 - z_i);
        const double m_w_old = phi_i * N_old_dof[i] * (1.0 - u_dof_n_old.data()[i]);
        mLow.data()[i] = m_w;
        mn.data()[i]   = m_w_old;
        R_w_i += ML_n[i] * (m_w - m_w_old) / dt;
        // (0,0): dm_w/dp = phi dN/dp (1-z);  (0,1): dm_w/dz = phi (dN/dz (1-z) - N).
        globalJacobian.data()[csrFull_w_w_DofLoops.data()[off_ii]] += mwi * ML_n[i] * phi_i * dN_dp_dof[i] * (1.0 - z_i) / dt;
        globalJacobian.data()[csrFull_w_n_DofLoops.data()[off_ii]] += mwi * ML_n[i] * phi_i * (dN_dz_dof[i] * (1.0 - z_i) - N_dof[i]) / dt;
      }
      for (proteus_csr_index_t off = row_begin; off < row_end; off++) {
        const proteus_index_t j = csrColumnOffsets_n_DofLoops.data()[off];
        if (j == i) continue;
        double g_dot_dx = 0.0;
        for (int I = 0; I < nSpace; I++)
          g_dot_dx += gravity.data()[I] * (mesh_dof.data()[j * 3 + I] - mesh_dof.data()[i * 3 + I]);
        const double uw_i = u_dof.data()[i],     uw_j = u_dof.data()[j];
        const double uo_i = u_dof_old.data()[i], uo_j = u_dof_old.data()[j];
        for (int s = 0; s < MAX_EDGE_ROCKS; s++) {
          const int r = edge_rock[off * MAX_EDGE_ROCKS + s];
          if (r < 0) break;
          const double tau = edge_tau[off * MAX_EDGE_ROCKS + s];
          int ki = 0, kj = 0;
          while (ki < node_rock_cnt[i] && node_rock_mat[i * MAX_NODE_ROCKS + ki] != r) ki++;
          while (kj < node_rock_cnt[j] && node_rock_mat[j * MAX_NODE_ROCKS + kj] != r) kj++;
          if (ki == node_rock_cnt[i] || kj == node_rock_cnt[j])
            throw std::runtime_error("m_comp_co2: edge rock missing from a node's rock list");
          const NodeClosure &Ci = cl[node_rock_ptr[i] + ki],   &Cj = cl[node_rock_ptr[j] + kj];
          const NodeClosure &Oi = cl_o[node_rock_ptr[i] + ki], &Oj = cl_o[node_rock_ptr[j] + kj];
          // ===================== GAS branch ================
          const double rgm_edge     = 0.5 * (Ci.rgm + Cj.rgm);
          const double rgm_edge_old = 0.5 * (Oi.rgm + Oj.rgm);
          const double dPhi_g     = (uw_j + Cj.pc) - (uw_i + Ci.pc) - rgm_edge     * g_dot_dx;
          const double dPhi_g_old = (uo_j + Oj.pc) - (uo_i + Oi.pc) - rgm_edge_old * g_dot_dx;
          const bool   up_i_g     = (dPhi_g     <= 0.0);
          const bool   up_i_g_old = (dPhi_g_old <= 0.0);
          const double lam_g_up     = up_i_g     ? Ci.lam_g : Cj.lam_g;
          const double lam_g_up_old = up_i_g_old ? Oi.lam_g : Oj.lam_g;
          const double Fg = Theta         * tau * lam_g_up     * dPhi_g
                          + (1.0 - Theta) * tau * lam_g_up_old * dPhi_g_old;
          // ================= AQUEOUS branch =========
          const double ram_edge     = 0.5 * (Ci.ram + Cj.ram);
          const double ram_edge_old = 0.5 * (Oi.ram + Oj.ram);
          const double dPhi_a     = uw_j - uw_i - ram_edge     * g_dot_dx;
          const double dPhi_a_old = uo_j - uo_i - ram_edge_old * g_dot_dx;
          const bool   up_i_a     = (dPhi_a     <= 0.0);
          const bool   up_i_a_old = (dPhi_a_old <= 0.0);
          const double lam_a_up     = up_i_a     ? Ci.lam_a : Cj.lam_a;
          const double lam_a_up_old = up_i_a_old ? Oi.lam_a : Oj.lam_a;
          const double Fa = Theta         * tau * lam_a_up     * dPhi_a
                          + (1.0 - Theta) * tau * lam_a_up_old * dPhi_a_old;
          // R_n[i] -= F_g + F_a.
          R_n_i -= Fg + Fa;
          if (have_gas_budget)
            gas_budget_node.data()[1 * numDOFs_n + i] -= Fg + Fa;
          diag_sumF += Fg + Fa;
          diag_absF += std::fabs(Fg + Fa);
          // ===== Theta-part Jacobian wrt (p_i,z_i,p_j,z_j). =====
          const double ddPhig_dpi = -1.0 - Ci.dpc_dp - 0.5 * Ci.drgm_dp * g_dot_dx;
          const double ddPhig_dzi =      - Ci.dpc_dz - 0.5 * Ci.drgm_dz * g_dot_dx;
          const double ddPhig_dpj = +1.0 + Cj.dpc_dp - 0.5 * Cj.drgm_dp * g_dot_dx;
          const double ddPhig_dzj =      + Cj.dpc_dz - 0.5 * Cj.drgm_dz * g_dot_dx;
          const double ddPhia_dpi = -1.0 - 0.5 * Ci.dram_dp * g_dot_dx;
          const double ddPhia_dzi =      - 0.5 * Ci.dram_dz * g_dot_dx;
          const double ddPhia_dpj = +1.0 - 0.5 * Cj.dram_dp * g_dot_dx;
          const double ddPhia_dzj =      - 0.5 * Cj.dram_dz * g_dot_dx;
          const double Tt = Theta * tau;
          double dF_dpi = 0.0, dF_dzi = 0.0, dF_dpj = 0.0, dF_dzj = 0.0;
          // gas potential part (all four DOFs)
          dF_dpi += Tt*lam_g_up*ddPhig_dpi; dF_dzi += Tt*lam_g_up*ddPhig_dzi;
          dF_dpj += Tt*lam_g_up*ddPhig_dpj; dF_dzj += Tt*lam_g_up*ddPhig_dzj;
          // gas mobility part (upstream node only)
          if (up_i_g) { dF_dpi += Tt*Ci.dlam_g_dp*dPhi_g; dF_dzi += Tt*Ci.dlam_g_dz*dPhi_g; }
          else        { dF_dpj += Tt*Cj.dlam_g_dp*dPhi_g; dF_dzj += Tt*Cj.dlam_g_dz*dPhi_g; }
          // aqueous potential part (all four DOFs)
          dF_dpi += Tt*lam_a_up*ddPhia_dpi; dF_dzi += Tt*lam_a_up*ddPhia_dzi;
          dF_dpj += Tt*lam_a_up*ddPhia_dpj; dF_dzj += Tt*lam_a_up*ddPhia_dzj;
          // aqueous mobility part (upstream node only)
          if (up_i_a) { dF_dpi += Tt*Ci.dlam_a_dp*dPhi_a; dF_dzi += Tt*Ci.dlam_a_dz*dPhi_a; }
          else        { dF_dpj += Tt*Cj.dlam_a_dp*dPhi_a; dF_dzj += Tt*Cj.dlam_a_dz*dPhi_a; }
          // dR_n[i]/dx = -dF/dx.  (1,1) = z columns, (1,0) = p columns.
          globalJacobian.data()[csrFull_n_n_DofLoops.data()[off_ii]] += -dF_dzi;
          globalJacobian.data()[csrFull_n_n_DofLoops.data()[off]]    += -dF_dzj;
          globalJacobian.data()[csrFull_n_w_DofLoops.data()[off_ii]] += -dF_dpi;
          globalJacobian.data()[csrFull_n_w_DofLoops.data()[off]]    += -dF_dpj;
          // ===== H2O flux F_0 = F_g^w + F_a^w: same tau, potentials, upwind. =====
          // (Fwg, Fwa and dFw_* outlive the block: the general MCL below uses them.)
          double Fwg = 0.0, Fwa = 0.0, dFw_dpi = 0.0, dFw_dzi = 0.0, dFw_dpj = 0.0, dFw_dzj = 0.0;
          {
            const double lwg_up     = up_i_g     ? Ci.lwg : Cj.lwg;
            const double lwg_up_old = up_i_g_old ? Oi.lwg : Oj.lwg;
            const double lwa_up     = up_i_a     ? Ci.lwa : Cj.lwa;
            const double lwa_up_old = up_i_a_old ? Oi.lwa : Oj.lwa;
            Fwg = Theta         * tau * lwg_up     * dPhi_g
                + (1.0 - Theta) * tau * lwg_up_old * dPhi_g_old;
            Fwa = Theta         * tau * lwa_up     * dPhi_a
                + (1.0 - Theta) * tau * lwa_up_old * dPhi_a_old;
            R_w_i -= Fwg + Fwa;
            dFw_dpi += Tt*lwg_up*ddPhig_dpi; dFw_dzi += Tt*lwg_up*ddPhig_dzi;
            dFw_dpj += Tt*lwg_up*ddPhig_dpj; dFw_dzj += Tt*lwg_up*ddPhig_dzj;
            if (up_i_g) { dFw_dpi += Tt*Ci.dlwg_dp*dPhi_g; dFw_dzi += Tt*Ci.dlwg_dz*dPhi_g; }
            else        { dFw_dpj += Tt*Cj.dlwg_dp*dPhi_g; dFw_dzj += Tt*Cj.dlwg_dz*dPhi_g; }
            dFw_dpi += Tt*lwa_up*ddPhia_dpi; dFw_dzi += Tt*lwa_up*ddPhia_dzi;
            dFw_dpj += Tt*lwa_up*ddPhia_dpj; dFw_dzj += Tt*lwa_up*ddPhia_dzj;
            if (up_i_a) { dFw_dpi += Tt*Ci.dlwa_dp*dPhi_a; dFw_dzi += Tt*Ci.dlwa_dz*dPhi_a; }
            else        { dFw_dpj += Tt*Cj.dlwa_dp*dPhi_a; dFw_dzj += Tt*Cj.dlwa_dz*dPhi_a; }
            // (0,0) = p columns, (0,1) = z columns; Dirichlet-masked rows.
            globalJacobian.data()[csrFull_w_w_DofLoops.data()[off_ii]] += mwi * (-dFw_dpi);
            globalJacobian.data()[csrFull_w_w_DofLoops.data()[off]]    += mwi * (-dFw_dpj);
            globalJacobian.data()[csrFull_w_n_DofLoops.data()[off_ii]] += mwi * (-dFw_dzi);
            globalJacobian.data()[csrFull_w_n_DofLoops.data()[off]]    += mwi * (-dFw_dzj);
          }
          // ===== Aqueous molecular diffusion (Dm > 0): CO2 into i, H2O out of i. =====
          //   F^D = G^r_ij Dbar (X_j - X_i),  D = phi_r S_a rho_a >= 0
          // (this rock's S_a at a multi-rock node, nodal X).  Dbar is WATER-UPWIND
          // by default (Coefficients.Dm_mean; 'arithmetic' = (D_i+D_j)/2 for comparison):
          // Dm D of the node with the smaller X, which water diffuses out of.  So no
          // water leaves a node without brine (z <= 1 for any dt), and at a
          // dissolving gas-brine contact Dbar is the brine side's D.  The choice is
          // symmetric in (i, j), so F^D_ji = -F^D_ij; F^D is continuous at the
          // switch X_i = X_j, where it vanishes.  Theta-weighted like the Darcy flux,
          // the old term with the old upwind node.
          // ===== Gas molecular diffusion (Dm_g > 0), added to F^D: the same form with =====
          //   D = phi_r S_g rho_g and Y.  Its Dbar is CO2-UPWIND: D of the node with the
          // larger Y, which CO2 diffuses out of.  So no CO2 leaves a node without gas
          // (z >= 0), and at z = 1 (Y = 1, the largest) no water leaves (z <= 1).
          // (FD and dFD_* outlive the block: the general MCL below uses them.)
          double FD = 0.0, dFD_dpi = 0.0, dFD_dzi = 0.0, dFD_dpj = 0.0, dFD_dzj = 0.0;
          if (diffusion) {
            const double G = edge_G[off * MAX_EDGE_ROCKS + s];
            if (G > 0.0) {
              const double TG = Theta * G;
              // theta_i = weight of node i in Dbar = Dm (theta_i D_i + theta_j D_j):
              // upwind 1/0, arithmetic 1/2 (Coefficients.Dm_mean).
              if (Dm > 0.0) {
                const bool   wup_i    = (Ci.X < Cj.X);
                const double th_i     = Dm_upwind ? (wup_i ? 1.0 : 0.0) : 0.5;
                const double th_i_old = Dm_upwind ? ((Oi.X < Oj.X) ? 1.0 : 0.0) : 0.5;
                const double Dbar     = Dm * (th_i     * Ci.phiSa_rho_a + (1.0 - th_i)     * Cj.phiSa_rho_a);
                const double Dbar_old = Dm * (th_i_old * Oi.phiSa_rho_a + (1.0 - th_i_old) * Oj.phiSa_rho_a);
                const double dX       = Cj.X - Ci.X;
                FD = Theta         * G * Dbar     * dX
                   + (1.0 - Theta) * G * Dbar_old * (Oj.X - Oi.X);
                const double wi = Dm * th_i, wj = Dm * (1.0 - th_i);
                dFD_dpi = TG * (wi * Ci.dphiSa_rho_a_dp * dX - Dbar * Ci.dX_dp);
                dFD_dzi = TG * (wi * Ci.dphiSa_rho_a_dz * dX - Dbar * Ci.dX_dz);
                dFD_dpj = TG * (wj * Cj.dphiSa_rho_a_dp * dX + Dbar * Cj.dX_dp);
                dFD_dzj = TG * (wj * Cj.dphiSa_rho_a_dz * dX + Dbar * Cj.dX_dz);
              }
              if (Dm_g > 0.0) {
                const double th_i     = Dm_upwind ? ((Ci.Y > Cj.Y) ? 1.0 : 0.0) : 0.5;
                const double th_i_old = Dm_upwind ? ((Oi.Y > Oj.Y) ? 1.0 : 0.0) : 0.5;
                const double Dbar     = Dm_g * (th_i     * Ci.phiSg_rho_g + (1.0 - th_i)     * Cj.phiSg_rho_g);
                const double Dbar_old = Dm_g * (th_i_old * Oi.phiSg_rho_g + (1.0 - th_i_old) * Oj.phiSg_rho_g);
                const double dY       = Cj.Y - Ci.Y;
                FD += Theta         * G * Dbar     * dY
                    + (1.0 - Theta) * G * Dbar_old * (Oj.Y - Oi.Y);
                const double wi = Dm_g * th_i, wj = Dm_g * (1.0 - th_i);
                dFD_dpi += TG * (wi * Ci.dphiSg_rho_g_dp * dY - Dbar * Ci.dY_dp);
                dFD_dzi += TG * (wi * Ci.dphiSg_rho_g_dz * dY - Dbar * Ci.dY_dz);
                dFD_dpj += TG * (wj * Cj.dphiSg_rho_g_dp * dY + Dbar * Cj.dY_dp);
                dFD_dzj += TG * (wj * Cj.dphiSg_rho_g_dz * dY + Dbar * Cj.dY_dz);
              }
              R_n_i -= FD;
              R_w_i += FD;
              if (have_gas_budget)
                gas_budget_node.data()[1 * numDOFs_n + i] -= FD;
              // CO2 row: -F^D;  H2O row: +F^D (Dirichlet-masked)
              globalJacobian.data()[csrFull_n_w_DofLoops.data()[off_ii]] -= dFD_dpi;
              globalJacobian.data()[csrFull_n_n_DofLoops.data()[off_ii]] -= dFD_dzi;
              globalJacobian.data()[csrFull_n_w_DofLoops.data()[off]]    -= dFD_dpj;
              globalJacobian.data()[csrFull_n_n_DofLoops.data()[off]]    -= dFD_dzj;
              globalJacobian.data()[csrFull_w_w_DofLoops.data()[off_ii]] += mwi * dFD_dpi;
              globalJacobian.data()[csrFull_w_n_DofLoops.data()[off_ii]] += mwi * dFD_dzi;
              globalJacobian.data()[csrFull_w_w_DofLoops.data()[off]]    += mwi * dFD_dpj;
              globalJacobian.data()[csrFull_w_n_DofLoops.data()[off]]    += mwi * dFD_dzj;
            }
          }
          // Lagged, phase-split graph viscosity on z (cE > 0 only; old-time
          // coefficients, so constant in Newton and its +d/-d Jacobian is exact;
          // antisymmetric, so CO2 and H2O are conserved).  FCT requires cE = 0.
          // Equal and opposite on the H2O row (like the Dm flux): the total moles
          // see no viscosity, so the composition update gets dEV (z_j - z_i), a
          // w (c - z_i) term with c = z_j in [0, 1].  On the CO2 row alone it was
          // dEV (1 - z_i)(z_j - z_i), which at z_i > 1 pushes z_i further up
          // (z <= 1 lost when dt dEV > M_i^n; dEV > 0 at gas-only nodes).
          // Advective part only: |dlam/dz| |dPhi| carries the edge potential
          // difference, so it is O(h) and the viscosity is consistent.  The
          // capillary term |lam_g| |dpc/dz| was removed: it has no difference factor,
          // so it added an O(1) copy of the capillary diffusion (no convergence in
          // the Cappanera-Riviere MMS); capillarity is already a physical diffusion.
          if (cE > 0.0) {
            const double si_g = std::fabs(Oi.dlam_g_dz)*std::fabs(dPhi_g_old);
            const double si_a = std::fabs(Oi.dlam_a_dz)*std::fabs(dPhi_a_old);
            const double sj_g = std::fabs(Oj.dlam_g_dz)*std::fabs(dPhi_g_old);
            const double sj_a = std::fabs(Oj.dlam_a_dz)*std::fabs(dPhi_a_old);
            const double psi_edge = fmax(psi_n.data()[i], psi_n.data()[j]);
            const double dEV = tau * ( cE*psi_edge*fmax(si_g,sj_g)
                                     + cE*psi_edge*fmax(si_a,sj_a) );
            if (dEV > 0.0) {
              const double Fv = dEV*(u_dof_n.data()[j] - u_dof_n.data()[i]);
              R_n_i -= Fv;
              R_w_i += Fv;
              if (have_gas_budget)
                gas_budget_node.data()[1 * numDOFs_n + i] -= Fv;
              // CO2 row: -Fv;  H2O row: +Fv (Dirichlet-masked)
              globalJacobian.data()[csrFull_n_n_DofLoops.data()[off_ii]] += dEV;
              globalJacobian.data()[csrFull_n_n_DofLoops.data()[off]]    -= dEV;
              globalJacobian.data()[csrFull_w_n_DofLoops.data()[off_ii]] -= mwi * dEV;
              globalJacobian.data()[csrFull_w_n_DofLoops.data()[off]]    += mwi * dEV;
            }
          }
          // General MCL (fct_mcl = 2, FCT_TYPE='monolithic-full'; GENERAL_MCL_IMPLEMENTATION.md
          // A.2-A.6).  On every edge slot, in any phase state:
          //   G^c = Fg + Fa + FD, G^w = Fwg + Fwa - FD: the low-order slot flux into i.
          //   Bar states W_ij = D_ij m_i + G_ij (end i) and W_ji = D_ji m_j - G_ij (end j),
          //   with the secant D_ij = 2 max_k (-G^k_ij)^+ / m^k_i over the components with
          //   m^k_i > eps_m m^T_i, so W^k >= 0 for both.  End i exports zbar = W^c / W^T.
          //   Raw flux into i (mcl_part = 0): central minus upwind relative permeability
          //   and phase composition, rho/mu upwind:
          //     f^c = tau sum_alpha dPhi_alpha m_alpha,up (kbar cbar - k_up c_up),
          //     f^T = tau sum_alpha dPhi_alpha m_alpha,up (kbar - k_up),  f^w = f^T - f^c,
          //   with kbar = min((k_i + k_j)/2, 2 k_up) in each phase, so no correction moves
          //   a phase out of a node where it is immobile (S_g <= S_gr, S_l <= S_wr), which
          //   the z bounds cannot see;
          //   or with mcl_part = 1 today's f^c = tau/2 Lam_a,up |dPhi_a| (X_i - X_j), f^w = -f^c.
          //   One alpha per slot, the largest in [0, 1] with W^T* >= 0 and
          //   L <= W^c* / W^T* <= U at both ends.  [L, U] is the nodal interval (lagged
          //   bounds) extended per end to contain the current low-order zbar, so alpha = 0
          //   is feasible and a bar state outside the nodal interval is not pushed further
          //   out.  Both rows evaluate the same six constraints, so F*_ji = -F*_ij.
          //   Jacobian: the active constraint, bounds frozen.
          if (fct_mcl == 2) {
            const double Gc = Fg + Fa + FD, Gw = Fwg + Fwa - FD;
            const double dGc[4] = {dF_dpi + dFD_dpi, dF_dzi + dFD_dzi, dF_dpj + dFD_dpj, dF_dzj + dFD_dzj};
            const double dGw[4] = {dFw_dpi - dFD_dpi, dFw_dzi - dFD_dzi, dFw_dpj - dFD_dpj, dFw_dzj - dFD_dzj};
            const double mc_i = mcl_mc[i], mw_i = mcl_mw[i], mc_j = mcl_mc[j], mw_j = mcl_mw[j];
            // secant speeds: the flux into end i is G, into end j it is -G
            double Di = 0.0, Dj = 0.0;
            int    kDi = -1, kDj = -1;
            if (mc_i > mcl_eps_m * (mc_i + mw_i) && Gc < 0.0 && -2.0 * Gc / mc_i > Di) { Di = -2.0 * Gc / mc_i; kDi = 0; }
            if (mw_i > mcl_eps_m * (mc_i + mw_i) && Gw < 0.0 && -2.0 * Gw / mw_i > Di) { Di = -2.0 * Gw / mw_i; kDi = 1; }
            if (mc_j > mcl_eps_m * (mc_j + mw_j) && Gc > 0.0 &&  2.0 * Gc / mc_j > Dj) { Dj =  2.0 * Gc / mc_j; kDj = 0; }
            if (mw_j > mcl_eps_m * (mc_j + mw_j) && Gw > 0.0 &&  2.0 * Gw / mw_j > Dj) { Dj =  2.0 * Gw / mw_j; kDj = 1; }
            const double Wci = Di * mc_i + Gc, Wwi = Di * mw_i + Gw, WTi = Wci + Wwi;
            const double Wcj = Dj * mc_j - Gc, Wwj = Dj * mw_j - Gw, WTj = Wcj + Wwj;
            if (WTi > 0.0) {
              const double zb = Wci / WTi;
              mcl_zbar_min.data()[i] = fmin(mcl_zbar_min.data()[i], zb);
              mcl_zbar_max.data()[i] = fmax(mcl_zbar_max.data()[i], zb);
            }
            if (mcl_have_bounds && mwi > 0.0 && bc_mask.data()[j] > 0.0) {
              const double dPg[4] = {ddPhig_dpi, ddPhig_dzi, ddPhig_dpj, ddPhig_dzj};
              const double dPa[4] = {ddPhia_dpi, ddPhia_dzi, ddPhia_dpj, ddPhia_dzj};
              const double sgn_a = (dPhi_a > 0.0) ? 1.0 : ((dPhi_a < 0.0) ? -1.0 : 0.0);
              double fc, fw, dfc[4], dfw[4];
              if (mcl_part == 0) {
                // f = H - L per phase alpha: H has the central relative permeability
                // and phase composition, rho/mu at the upwind node as in L, so the
                // correction removes only the smearing of k_r and of the composition:
                //   T_alpha = tau dPhi m_up (kbar - k_up)              (total moles)
                //   C_alpha = tau dPhi m_up (kbar cbar - k_up c_up)    (CO2)
                //   fc = sum C,  fT = sum T,  fw = fT - fc.
                // In brine k_rw = 1 at both ends: fT = 0 exactly and fc is today's
                // aqueous composition flux.  m = mg (gas) or ma, k = kn or kw, c = Y or X.
                double fTs = 0.0, dfTs[4] = {0.0, 0.0, 0.0, 0.0};
                fc = 0.0;
                for (int c = 0; c < 4; c++) dfc[c] = 0.0;
                for (int ph = 0; ph < 2; ph++) {
                  const bool    g   = (ph == 0);
                  const double  dP  = g ? dPhi_g : dPhi_a;
                  const bool    upi = g ? up_i_g : up_i_a;
                  const double *dPv = g ? dPg : dPa;
                  const double m_i = g ? Ci.mg : Ci.ma, m_j = g ? Cj.mg : Cj.ma;
                  const double k_i = g ? Ci.kn : Ci.kw, k_j = g ? Cj.kn : Cj.kw;
                  const double c_i = g ? Ci.Y  : Ci.X,  c_j = g ? Cj.Y  : Cj.X;
                  const double dm_i[4] = {g ? Ci.dmg_dp : Ci.dma_dp, g ? Ci.dmg_dz : Ci.dma_dz, 0.0, 0.0};
                  const double dm_j[4] = {0.0, 0.0, g ? Cj.dmg_dp : Cj.dma_dp, g ? Cj.dmg_dz : Cj.dma_dz};
                  const double dk_i[4] = {g ? Ci.dkn_dp : Ci.dkw_dp, g ? Ci.dkn_dz : Ci.dkw_dz, 0.0, 0.0};
                  const double dk_j[4] = {0.0, 0.0, g ? Cj.dkn_dp : Cj.dkw_dp, g ? Cj.dkn_dz : Cj.dkw_dz};
                  const double dc_i[4] = {g ? Ci.dY_dp : Ci.dX_dp, g ? Ci.dY_dz : Ci.dX_dz, 0.0, 0.0};
                  const double dc_j[4] = {0.0, 0.0, g ? Cj.dY_dp : Cj.dX_dp, g ? Cj.dY_dz : Cj.dX_dz};
                  const double m_u = upi ? m_i : m_j, k_u = upi ? k_i : k_j, c_u = upi ? c_i : c_j;
                  // kbar capped at 2 k_up (active where k_down > 3 k_up), so the correction
                  // vanishes with the upwind mobility; continuous at the switch
                  const bool   cap = 0.5 * (k_i + k_j) > 2.0 * k_u;
                  const double kb = cap ? 2.0 * k_u : 0.5 * (k_i + k_j), cb = 0.5 * (c_i + c_j);
                  const double BT = kb - k_u, BC = kb * cb - k_u * c_u;
                  const double tq = tau * dP * m_u;
                  fTs += tq * BT;
                  fc  += tq * BC;
                  for (int c = 0; c < 4; c++) {
                    const double dm_u = upi ? dm_i[c] : dm_j[c];
                    const double dk_u = upi ? dk_i[c] : dk_j[c];
                    const double dc_u = upi ? dc_i[c] : dc_j[c];
                    const double dkb  = cap ? 2.0 * dk_u : 0.5 * (dk_i[c] + dk_j[c]);
                    const double dcb  = 0.5 * (dc_i[c] + dc_j[c]);
                    const double dtq  = tau * (dPv[c] * m_u + dP * dm_u);
                    dfTs[c] += dtq * BT + tq * (dkb - dk_u);
                    dfc[c]  += dtq * BC + tq * (dkb * cb + kb * dcb - dk_u * c_u - k_u * dc_u);
                  }
                }
                fw = fTs - fc;
                for (int c = 0; c < 4; c++) dfw[c] = dfTs[c] - dfc[c];
              } else {
                const double Lam_up = up_i_a ? (Ci.lam_a + Ci.lwa) : (Cj.lam_a + Cj.lwa);
                const double adP = std::fabs(dPhi_a), dX = Ci.X - Cj.X;
                fc = 0.5 * tau * Lam_up * adP * dX;
                fw = -fc;
                double dLam[4] = {0.0, 0.0, 0.0, 0.0};
                if (up_i_a) { dLam[0] = Ci.dlam_a_dp + Ci.dlwa_dp;  dLam[1] = Ci.dlam_a_dz + Ci.dlwa_dz; }
                else        { dLam[2] = Cj.dlam_a_dp + Cj.dlwa_dp;  dLam[3] = Cj.dlam_a_dz + Cj.dlwa_dz; }
                const double d_X[4] = {Ci.dX_dp, Ci.dX_dz, -Cj.dX_dp, -Cj.dX_dz};
                for (int c = 0; c < 4; c++) {
                  dfc[c] = 0.5 * tau * (dLam[c] * adP * dX + Lam_up * sgn_a * dPa[c] * dX + Lam_up * adP * d_X[c]);
                  dfw[c] = -dfc[c];
                }
              }
              // six constraints a alpha <= b: end i (g = f), end j (g = -f)
              // The interval of each end is [min(zmin, zbar), max(zmax, zbar)] with the
              // current low-order zbar = W^c / W^T.  A negative W^k (trial z outside
              // [0, 1]) gives the physical bound instead: its b is 0, so the correction
              // cannot remove component k there and 0 <= z <= 1 holds at convergence.
              // (b = 0 on an extended side, so its alpha is 0 and bounds stay frozen.)
              double zxi = fct_bmax.data()[i], zni = fct_bmin.data()[i];
              double zxj = fct_bmax.data()[j], znj = fct_bmin.data()[j];
              bool ext[6] = {false, false, false, false, false, false};
              if (Wwi < 0.0)                                             { zxi = 1.0;       ext[1] = true; }
              else if (Wci >= 0.0 && WTi > 0.0 && Wci > zxi * WTi)       { zxi = Wci / WTi; ext[1] = true; }
              if (Wci < 0.0)                                             { zni = 0.0;       ext[2] = true; }
              else if (Wwi >= 0.0 && WTi > 0.0 && Wci < zni * WTi)       { zni = Wci / WTi; ext[2] = true; }
              if (Wwj < 0.0)                                             { zxj = 1.0;       ext[4] = true; }
              else if (Wcj >= 0.0 && WTj > 0.0 && Wcj > zxj * WTj)       { zxj = Wcj / WTj; ext[4] = true; }
              if (Wcj < 0.0)                                             { znj = 0.0;       ext[5] = true; }
              else if (Wwj >= 0.0 && WTj > 0.0 && Wcj < znj * WTj)       { znj = Wcj / WTj; ext[5] = true; }
              const double fT  = fc + fw;
              const double ak[6] = {-fT, fc - zxi * fT, zni * fT - fc,
                                     fT, -fc + zxj * fT, fc - znj * fT};
              const double bk[6] = {WTi, zxi * WTi - Wci, Wci - zni * WTi,
                                    WTj, zxj * WTj - Wcj, Wcj - znj * WTj};
              // A constraint binds only if its slope a is above round-off of its own
              // terms.  In uniform brine fc - z fT cancels exactly (X = z) while fT != 0
              // (rho_a, mu vary with p): a round-off a would make alpha = b/a arbitrary
              // and dalpha ~ 1/a huge (Newton stalls).  The scales are the same set at
              // both rows, so alpha stays antisymmetric.
              const double afc = std::fabs(fc), afT = std::fabs(fT);
              const double sk[6] = {afT, afc + zxi * afT, afc + zni * afT,
                                    afT, afc + zxj * afT, afc + znj * afT};
              double alpha = 1.0;
              int    act   = -1;      // active constraint; -2: clipped to 0 by b <= 0
              for (int k = 0; k < 6; k++)
                if (ak[k] > 1.0e-12 * sk[k]) {
                  const double b = ext[k] ? 0.0 : fmax(bk[k], 0.0);
                  const double r = b / ak[k];
                  if (r < alpha) { alpha = r; act = (b > 0.0) ? k : -2; }
                }
              const double Fc = alpha * fc, Fw = alpha * fw;
              R_n_i -= Fc;
              R_w_i -= Fw;
              if (have_gas_budget)
                gas_budget_node.data()[1 * numDOFs_n + i] -= Fc;
              // d(alpha f) = alpha df + f dalpha;  dalpha = (db - alpha da) / a of the
              // active constraint, with dW = dD m + D dm + dG and
              // dD = (-+2 dG^k - D dm^k) / m^k of the active component k.
              double dal[4] = {0.0, 0.0, 0.0, 0.0};
              if (act >= 0) {
                const double dmci[4] = {mcl_dmc_dp[i], mcl_dmc_dz[i], 0.0, 0.0};
                const double dmwi[4] = {mcl_dmw_dp[i], mcl_dmw_dz[i], 0.0, 0.0};
                const double dmcj[4] = {0.0, 0.0, mcl_dmc_dp[j], mcl_dmc_dz[j]};
                const double dmwj[4] = {0.0, 0.0, mcl_dmw_dp[j], mcl_dmw_dz[j]};
                for (int c = 0; c < 4; c++) {
                  double dDi = 0.0, dDj = 0.0;
                  if (kDi == 0)      dDi = (-2.0 * dGc[c] - Di * dmci[c]) / mc_i;
                  else if (kDi == 1) dDi = (-2.0 * dGw[c] - Di * dmwi[c]) / mw_i;
                  if (kDj == 0)      dDj = ( 2.0 * dGc[c] - Dj * dmcj[c]) / mc_j;
                  else if (kDj == 1) dDj = ( 2.0 * dGw[c] - Dj * dmwj[c]) / mw_j;
                  const double dWci = dDi * mc_i + Di * dmci[c] + dGc[c];
                  const double dWwi = dDi * mw_i + Di * dmwi[c] + dGw[c];
                  const double dWcj = dDj * mc_j + Dj * dmcj[c] - dGc[c];
                  const double dWwj = dDj * mw_j + Dj * dmwj[c] - dGw[c];
                  const double dWTi = dWci + dWwi, dWTj = dWcj + dWwj;
                  const double dfT  = dfc[c] + dfw[c];
                  double da = 0.0, db = 0.0;
                  switch (act) {
                    case 0: da = -dfT;                   db = dWTi;                    break;
                    case 1: da = dfc[c] - zxi * dfT;     db = zxi * dWTi - dWci;       break;
                    case 2: da = zni * dfT - dfc[c];     db = dWci - zni * dWTi;       break;
                    case 3: da = dfT;                    db = dWTj;                    break;
                    case 4: da = -dfc[c] + zxj * dfT;    db = zxj * dWTj - dWcj;       break;
                    case 5: da = dfc[c] - znj * dfT;     db = dWcj - znj * dWTj;       break;
                  }
                  dal[c] = (db - alpha * da) / ak[act];
                }
              }
              double dFc[4], dFw[4];
              for (int c = 0; c < 4; c++) {
                dFc[c] = alpha * dfc[c] + fc * dal[c];
                dFw[c] = alpha * dfw[c] + fw * dal[c];
              }
              // CO2 row: -Fc;  H2O row: -Fw (Dirichlet-masked)
              globalJacobian.data()[csrFull_n_w_DofLoops.data()[off_ii]] -= dFc[0];
              globalJacobian.data()[csrFull_n_n_DofLoops.data()[off_ii]] -= dFc[1];
              globalJacobian.data()[csrFull_n_w_DofLoops.data()[off]]    -= dFc[2];
              globalJacobian.data()[csrFull_n_n_DofLoops.data()[off]]    -= dFc[3];
              globalJacobian.data()[csrFull_w_w_DofLoops.data()[off_ii]] -= mwi * dFw[0];
              globalJacobian.data()[csrFull_w_n_DofLoops.data()[off_ii]] -= mwi * dFw[1];
              globalJacobian.data()[csrFull_w_w_DofLoops.data()[off]]    -= mwi * dFw[2];
              globalJacobian.data()[csrFull_w_n_DofLoops.data()[off]]    -= mwi * dFw[3];
            }
          }
          // FCT (FCT_COMPOSITION.md): antidiffusive aqueous-composition flux into i,
          //   f_ij = Q^r_ij (Xbar - X_up),  Q^r_ij = tau^r Lam_up dPhi_a,  Lam = lam_a + lwa,
          // between single-phase brine nodes only.  Not in the residual: the
          // limiter (FCTStep) corrects the converged low-order masses with it.
          if (FCT_n == 1 && fct_aq[i] && fct_aq[j]) {
            const double Lam_up = up_i_a ? (Ci.lam_a + Ci.lwa) : (Cj.lam_a + Cj.lwa);
            const double Q_a    = tau * Lam_up * dPhi_a;
            const double X_up   = up_i_a ? fct_X[i] : fct_X[j];
            dt_times_fH_minus_fL_n.data()[off] += dt * Q_a * (0.5 * (fct_X[i] + fct_X[j]) - X_up);
          }
          // Implicit FCT, second solve: alpha_ij f_ij(u) with alpha frozen (the same
          // alpha at (i,j) and (j,i), so both components stay conserved), exact Jacobian:
          //   f = Q s,  Q = tau Lam_up dPhi_a,  s = (X_i + X_j)/2 - X_up.
          if (fct_stage == 2 && alpha_n.data()[off] > 0.0) {
            const double a      = alpha_n.data()[off];
            const double Lam_up = up_i_a ? (Ci.lam_a + Ci.lwa) : (Cj.lam_a + Cj.lwa);
            const double Q_a    = tau * Lam_up * dPhi_a;
            const double s_X    = 0.5 * (fct_X[i] + fct_X[j]) - (up_i_a ? fct_X[i] : fct_X[j]);
            const double af     = a * Q_a * s_X;
            R_n_i -= af;
            R_w_i += af;
            if (have_gas_budget)
              gas_budget_node.data()[1 * numDOFs_n + i] -= af;
            double dQ_dpi = tau * Lam_up * ddPhia_dpi, dQ_dzi = tau * Lam_up * ddPhia_dzi;
            double dQ_dpj = tau * Lam_up * ddPhia_dpj, dQ_dzj = tau * Lam_up * ddPhia_dzj;
            if (up_i_a) { dQ_dpi += tau * (Ci.dlam_a_dp + Ci.dlwa_dp) * dPhi_a;  dQ_dzi += tau * (Ci.dlam_a_dz + Ci.dlwa_dz) * dPhi_a; }
            else        { dQ_dpj += tau * (Cj.dlam_a_dp + Cj.dlwa_dp) * dPhi_a;  dQ_dzj += tau * (Cj.dlam_a_dz + Cj.dlwa_dz) * dPhi_a; }
            const double ds_dXi = up_i_a ? -0.5 : 0.5, ds_dXj = -ds_dXi;
            const double dF_pi = a * (s_X * dQ_dpi + Q_a * ds_dXi * fct_dX_dp[i]);
            const double dF_zi = a * (s_X * dQ_dzi + Q_a * ds_dXi * fct_dX_dz[i]);
            const double dF_pj = a * (s_X * dQ_dpj + Q_a * ds_dXj * fct_dX_dp[j]);
            const double dF_zj = a * (s_X * dQ_dzj + Q_a * ds_dXj * fct_dX_dz[j]);
            // CO2 row: -af;  H2O row: +af (Dirichlet-masked)
            globalJacobian.data()[csrFull_n_n_DofLoops.data()[off_ii]] -= dF_zi;
            globalJacobian.data()[csrFull_n_n_DofLoops.data()[off]]    -= dF_zj;
            globalJacobian.data()[csrFull_n_w_DofLoops.data()[off_ii]] -= dF_pi;
            globalJacobian.data()[csrFull_n_w_DofLoops.data()[off]]    -= dF_pj;
            globalJacobian.data()[csrFull_w_w_DofLoops.data()[off_ii]] += mwi * dF_pi;
            globalJacobian.data()[csrFull_w_w_DofLoops.data()[off]]    += mwi * dF_pj;
            globalJacobian.data()[csrFull_w_n_DofLoops.data()[off_ii]] += mwi * dF_zi;
            globalJacobian.data()[csrFull_w_n_DofLoops.data()[off]]    += mwi * dF_zj;
          }
          // Monolithic convex limiting (Kuzmin 2020) of the aqueous-composition flux,
          // in the residual.  With 2d = |Q| (Q = tau Lam_up dPhi_a into i) the raw
          // flux is f = Q (Xbar - X_up) = |Q|/2 (X_i - X_j), and the limited bar
          // states X_up + f*/|Q| (at i) and X_up - f*/|Q| (at j) stay in
          // [X^min, X^max] of their node:
          //   f >= 0: f* = min(f, [|Q|(X^max_i - X_up)]+, [|Q|(X_up - X^min_j)]+),
          //   f <  0: f* = max(f, [|Q|(X^min_i - X_up)]-, [|Q|(X_up - X^max_j)]-),
          // which is antisymmetric (both ends see the same Q, X_up and bounds).
          // F = w_i w_j f* (smooth gate) is added to CO2 and taken from H2O.
          // Jacobian: the active branch, bounds frozen.
          if (fct_mcl == 1 && mcl_w[i] > 0.0 && mcl_w[j] > 0.0) {
            const double Lam_up = up_i_a ? (Ci.lam_a + Ci.lwa) : (Cj.lam_a + Cj.lwa);
            const double Q_a    = tau * Lam_up * dPhi_a;
            const double aQ     = std::fabs(Q_a), sQ = (Q_a >= 0.0) ? 1.0 : -1.0;
            const double X_up   = up_i_a ? fct_X[i] : fct_X[j];
            const double f      = 0.5 * aQ * (fct_X[i] - fct_X[j]);
            // branch: 0 = raw flux, 1 = bound of i (b_i), 2 = bound of j (b_j), 3 = zero
            double fs, b_i, b_j;
            int    br;
            if (f >= 0.0) {
              b_i = fct_bmax.data()[i];  b_j = fct_bmin.data()[j];
              const double gi = aQ * (b_i - X_up), gj = aQ * (X_up - b_j);
              fs = f; br = 0;
              if (gi < fs) { fs = gi; br = 1; }
              if (gj < fs) { fs = gj; br = 2; }
              if (fs <= 0.0) { fs = 0.0; br = 3; }
            } else {
              b_i = fct_bmin.data()[i];  b_j = fct_bmax.data()[j];
              const double gi = aQ * (b_i - X_up), gj = aQ * (X_up - b_j);
              fs = f; br = 0;
              if (gi > fs) { fs = gi; br = 1; }
              if (gj > fs) { fs = gj; br = 2; }
              if (fs >= 0.0) { fs = 0.0; br = 3; }
            }
            const double w  = mcl_w[i] * mcl_w[j];
            const double Fm = w * fs;
            R_n_i -= Fm;
            R_w_i += Fm;
            if (have_gas_budget)
              gas_budget_node.data()[1 * numDOFs_n + i] -= Fm;
            // derivatives w.r.t. (p_i, z_i, p_j, z_j)
            double dQ[4] = {tau * Lam_up * ddPhia_dpi, tau * Lam_up * ddPhia_dzi,
                            tau * Lam_up * ddPhia_dpj, tau * Lam_up * ddPhia_dzj};
            if (up_i_a) { dQ[0] += tau * (Ci.dlam_a_dp + Ci.dlwa_dp) * dPhi_a;  dQ[1] += tau * (Ci.dlam_a_dz + Ci.dlwa_dz) * dPhi_a; }
            else        { dQ[2] += tau * (Cj.dlam_a_dp + Cj.dlwa_dp) * dPhi_a;  dQ[3] += tau * (Cj.dlam_a_dz + Cj.dlwa_dz) * dPhi_a; }
            const double dXi[4] = {fct_dX_dp[i], fct_dX_dz[i], 0.0, 0.0};
            const double dXj[4] = {0.0, 0.0, fct_dX_dp[j], fct_dX_dz[j]};
            const double dw[4]  = {mcl_dw_dp[i] * mcl_w[j], mcl_dw_dz[i] * mcl_w[j],
                                   mcl_w[i] * mcl_dw_dp[j], mcl_w[i] * mcl_dw_dz[j]};
            double dFm[4];
            for (int c = 0; c < 4; c++) {
              const double daQ  = sQ * dQ[c];
              const double dXup = up_i_a ? dXi[c] : dXj[c];
              double dfs = 0.0;
              if (br == 0)      dfs = 0.5 * daQ * (fct_X[i] - fct_X[j]) + 0.5 * aQ * (dXi[c] - dXj[c]);
              else if (br == 1) dfs = daQ * (b_i - X_up) - aQ * dXup;
              else if (br == 2) dfs = daQ * (X_up - b_j) + aQ * dXup;
              dFm[c] = w * dfs + fs * dw[c];
            }
            // CO2 row: -F;  H2O row: +F (Dirichlet-masked)
            globalJacobian.data()[csrFull_n_w_DofLoops.data()[off_ii]] -= dFm[0];
            globalJacobian.data()[csrFull_n_n_DofLoops.data()[off_ii]] -= dFm[1];
            globalJacobian.data()[csrFull_n_w_DofLoops.data()[off]]    -= dFm[2];
            globalJacobian.data()[csrFull_n_n_DofLoops.data()[off]]    -= dFm[3];
            globalJacobian.data()[csrFull_w_w_DofLoops.data()[off_ii]] += mwi * dFm[0];
            globalJacobian.data()[csrFull_w_n_DofLoops.data()[off_ii]] += mwi * dFm[1];
            globalJacobian.data()[csrFull_w_w_DofLoops.data()[off]]    += mwi * dFm[2];
            globalJacobian.data()[csrFull_w_n_DofLoops.data()[off]]    += mwi * dFm[3];
          }
        }
      }
      globalResidual.data()[offset_n + stride_n * i] += R_n_i;
      globalResidual.data()[offset_u + stride_u * i] += mwi * R_w_i;
      if (have_gas_budget)
        gas_budget_node.data()[5 * numDOFs_n + i] += R_n_i;
    }

    // ============================================================================
    // Open p-Dirichlet boundary (numericalFluxType = m_comp_co2.NumericalFlux):
    // per-phase two-point flux of BOTH components to the outside state, lumped
    // per face vertex and upwinded like the interior edge flux
    // (OPEN_TOP_BOUNDARY.md).  For face f (rock r of its element) and vertex i:
    //   T_b = w_i 2 K_n / h_perp (x L/h_perp if two_point_length L > 0),  w_i = int_f N_i dS,  h_perp = nSpace |e| / |f|
    //   dPhi_a = p_BC - p_i,  dPhi_g = (p_BC + p_c^E) - (p_i + p_c,i)   (no gravity:
    //   p_BC at the node's elevation)
    //   outflow (dPhi < 0): the node's closure of rock r; inflow: the exterior
    //   state E = flash of (p_BC, z_BC) with the uniform closure of rock r, both
    //   phases (TADR semantics of the comp-1 entries: getDBC_z = inflow
    //   composition; 'outFlow' without Dirichlet z: z_BC = 0).  p_c^E = p_c,r(S_g^E)
    //   if S_g^E > 0, else 0 (brine outside: k_rw^E = 1, k_rg^E = 0, no gas enters).
    //   B_w = T_b (lwg_up dPhi_g + lwa_up dPhi_a),  B_c = T_b (lam_g,up dPhi_g + lam_a,up dPhi_a)
    // A CO2 advective flux set on the face (advectiveFluxBoundaryConditions[1])
    // replaces B_c.  p_BC and z_BC at the vertices are the weighted averages of the
    // quadrature-point data over the node's open faces (TADR's cin).
    // boundary_flux_node: B_c then B_w per node, positive into the domain.
    // ============================================================================
    if (boundary_flux_node.size() >= (size_t)(2 * numDOFs_n))
      for (int s = 0; s < 2 * numDOFs_n; ++s) boundary_flux_node.data()[s] = 0.0;
    if (twoPointBoundaryFlux) {
      const bool have_bf = (boundary_flux_node.size() >= (size_t)(2 * numDOFs_n));
      // Open faces and nodal boundary data.
      std::vector<char>   face_open(nExteriorElementBoundaries_global, 0);
      std::vector<double> pbc_num(numDOFs_n, 0.0), pbc_den(numDOFs_n, 0.0);
      std::vector<double> zbc_num(numDOFs_n, 0.0), zbc_den(numDOFs_n, 0.0);
      for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
        bool open = !isSeepageFace.data()[ebNE];
        for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++)
          open = open && isDOFBoundary_u.data()[ebNE * nQuadraturePoints_elementBoundary + kb];
        if (!open) continue;
        face_open[ebNE] = 1;
        const proteus_index_t ebN = exteriorElementBoundariesArray.data()[ebNE];
        const proteus_index_t eN  = elementBoundaryElementsArray.data()[ebN * 2 + 0];
        const int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
        for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
          const proteus_index_t ebNE_kb = ebNE * nQuadraturePoints_elementBoundary + kb;
          const int ebN_local_kb = ebN_local * nQuadraturePoints_elementBoundary + kb;
          double jac_b[nSpace * nSpace], jacDet_b, jacInv_b[nSpace * nSpace];
          double boundaryJac_bb[nSpace * (nSpace - 1)], metricTensor_bb[(nSpace - 1) * (nSpace - 1)];
          double metricTensorDetSqrt_bb, normal_bb[3], x_bb, y_bb, z_bb;
          ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
              mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
              mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(),
              jac_b, jacDet_b, jacInv_b, boundaryJac_bb, metricTensor_bb,
              metricTensorDetSqrt_bb, normal_ref.data(), normal_bb, x_bb, y_bb, z_bb);
          const double dS_bb = metricTensorDetSqrt_bb * dS_ref.data()[kb];
          for (int a = 0; a < nDOF_trial_element; a++) {
            const double w = u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + a] * dS_bb;
            const proteus_index_t gv = u_l2g_n.data()[eN * nDOF_trial_element + a];
            pbc_num[gv] += ebqe_bc_u_ext.data()[ebNE_kb] * w;
            pbc_den[gv] += w;
            if (isDOFBoundary_n.data()[ebNE_kb]) {
              zbc_num[gv] += ebqe_bc_u_n_ext.data()[ebNE_kb] * w;
              zbc_den[gv] += w;
            }
          }
        }
      }
      for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
        if (!face_open[ebNE]) continue;
        const proteus_index_t ebN = exteriorElementBoundariesArray.data()[ebNE];
        const proteus_index_t eN  = elementBoundaryElementsArray.data()[ebN * 2 + 0];
        const int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
        const int mat_f = elementMaterialTypes.data()[eN];
        // element volume |e| (sum of the element quadrature weights: any rule)
        double vol_e = 0.0;
        for (int k = 0; k < nQuadraturePoints_element; k++) {
          double jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], x_e, y_e, z_e;
          ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(),
                                      mesh_trial_ref.data(), mesh_grad_trial_ref.data(),
                                      jac, jacDet, jacInv, x_e, y_e, z_e);
          vol_e += std::fabs(jacDet) * dV_ref.data()[k];
        }
        // face measure, normal, vertex weights w_a = int_f N_a dS, and whether the
        // CO2 advective flux is set on this face (and its integral per vertex)
        double area_f = 0.0, normal_f[3] = {0.0, 0.0, 0.0};
        double w_a[nDOF_trial_element], gset_a[nDOF_trial_element];
        for (int a = 0; a < nDOF_trial_element; a++) { w_a[a] = 0.0; gset_a[a] = 0.0; }
        bool co2_set = true;
        for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
          const proteus_index_t ebNE_kb = ebNE * nQuadraturePoints_elementBoundary + kb;
          const int ebN_local_kb = ebN_local * nQuadraturePoints_elementBoundary + kb;
          double jac_b[nSpace * nSpace], jacDet_b, jacInv_b[nSpace * nSpace];
          double boundaryJac_bb[nSpace * (nSpace - 1)], metricTensor_bb[(nSpace - 1) * (nSpace - 1)];
          double metricTensorDetSqrt_bb, normal_bb[3], x_bb, y_bb, z_bb;
          ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
              mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
              mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(),
              jac_b, jacDet_b, jacInv_b, boundaryJac_bb, metricTensor_bb,
              metricTensorDetSqrt_bb, normal_ref.data(), normal_bb, x_bb, y_bb, z_bb);
          const double dS_bb = metricTensorDetSqrt_bb * dS_ref.data()[kb];
          area_f += dS_bb;
          for (int I = 0; I < nSpace; I++) normal_f[I] = normal_bb[I];   // affine face: constant
          const bool set_kb = !isDOFBoundary_n.data()[ebNE_kb] && isAdvectiveFluxBoundary_n.data()[ebNE_kb];
          co2_set = co2_set && set_kb;
          for (int a = 0; a < nDOF_trial_element; a++) {
            const double N_dS = u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + a] * dS_bb;
            w_a[a] += N_dS;
            if (set_kb) gset_a[a] += ebqe_bc_advectiveFlux_n_ext.data()[ebNE_kb] * N_dS;
          }
        }
        const double h_perp = nSpace * vol_e / area_f;
        // K_n = n . (K/mu_w) . n of the face's rock
        double K_n = 0.0;
        for (int I = 0; I < nSpace; I++)
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++)
            K_n += normal_f[I] * KWs.data()[mat_f * nnz + ii] * normal_f[a_colind.data()[ii]];
        for (int a = 0; a < nDOF_trial_element; a++) {
          if (w_a[a] <= 0.0) continue;                    // the vertex not on this face
          const proteus_index_t i = u_l2g_n.data()[eN * nDOF_trial_element + a];
          // two_point_length L > 0: T_b = w 2 K_n L / h_perp^2 (O(h^2) gap to the outside state)
          const double T_b = w_a[a] * 2.0 * K_n / h_perp * (twoPointLength > 0.0 ? twoPointLength / h_perp : 1.0);
          int ki = 0;
          while (ki < node_rock_cnt[i] && node_rock_mat[i * MAX_NODE_ROCKS + ki] != mat_f) ki++;
          if (ki == node_rock_cnt[i])
            throw std::runtime_error("m_comp_co2: boundary rock missing from a node's rock list");
          const NodeClosure &Ci = cl[node_rock_ptr[i] + ki];
          proteus_csr_index_t off_ii = -1;
          for (proteus_csr_index_t off = csrRowIndeces_n_DofLoops.data()[i]; off < csrRowIndeces_n_DofLoops.data()[i + 1]; off++)
            if (csrColumnOffsets_n_DofLoops.data()[off] == i) { off_ii = off; break; }
          if (off_ii < 0)
            throw std::runtime_error("m_comp_co2: diagonal missing from the comp-1 DOF graph");
          const double mwi  = bc_mask.data()[i];
          const double p_i  = u_dof.data()[i];
          const double p_bc = pbc_num[i] / pbc_den[i];
          // Exterior state E (data): the flash of (p_BC, z_BC) with the uniform
          // closure of the face's rock.  z_BC where z is Dirichlet, 0 (CO2-free
          // brine) otherwise.  Undersaturated z_BC gives S_g^E = 0, so k_rw^E = 1,
          // k_rg^E = 0 (no gas enters) and p_c^E = 0: brine outside.  z_BC above
          // x_eq(p_BC) gives a two-phase outside (McWhorter inlet): gas enters
          // with k_rg(S_g^E) and the outside gas pressure is p_BC + p_c,r(S_g^E).
          const double z_in = (zbc_den[i] > 0.0) ? zbc_num[i] / zbc_den[i] : 0.0;
          const double phi_f     = thetaR.data()[mat_f] + thetaSR.data()[mat_f];
          const double Se_trap_f = 1.0 - S_gr.data()[mat_f] / (1.0 - thetaR.data()[mat_f] / phi_f);
          const NodeClosure E = evaluateNodeClosure(
              alpha.data()[mat_f], n.data()[mat_f], thetaR.data()[mat_f], thetaSR.data()[mat_f],
              bc_Se_min.data()[mat_f], Se_trap_f, krn_end.data()[mat_f] / mu_n,
              p_bc, z_in, false, 0.0, 0.0, 0.0,
              false, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
          const double pc_E = (E.S_g > 0.0) ? E.pc : 0.0;
          // potentials and upwinding (one switch per phase for both components);
          // inflow takes the exterior mobilities, which are data (no derivative)
          const double dPhi_a = p_bc - p_i;
          const double dPhi_g = (p_bc + pc_E) - (p_i + Ci.pc);
          const bool   out_a  = (dPhi_a < 0.0), out_g = (dPhi_g < 0.0);
          const double lam_a_up = out_a ? Ci.lam_a : E.lam_a;
          const double lwa_up   = out_a ? Ci.lwa   : E.lwa;
          const double lam_g_up = out_g ? Ci.lam_g : E.lam_g;
          const double lwg_up   = out_g ? Ci.lwg   : E.lwg;
          const double B_c = T_b * (lam_g_up * dPhi_g + lam_a_up * dPhi_a);
          const double B_w = T_b * (lwg_up   * dPhi_g + lwa_up   * dPhi_a);
          // d/dp_i, d/dz_i (p_BC, z_BC, inflow state are data)
          const double ddPhia_dp = -1.0;
          const double ddPhig_dp = -1.0 - Ci.dpc_dp, ddPhig_dz = -Ci.dpc_dz;
          double dBc_dp = T_b * (lam_g_up * ddPhig_dp + lam_a_up * ddPhia_dp);
          double dBc_dz = T_b * (lam_g_up * ddPhig_dz);
          double dBw_dp = T_b * (lwg_up * ddPhig_dp + lwa_up * ddPhia_dp);
          double dBw_dz = T_b * (lwg_up * ddPhig_dz);
          if (out_g) {
            dBc_dp += T_b * Ci.dlam_g_dp * dPhi_g;  dBc_dz += T_b * Ci.dlam_g_dz * dPhi_g;
            dBw_dp += T_b * Ci.dlwg_dp   * dPhi_g;  dBw_dz += T_b * Ci.dlwg_dz   * dPhi_g;
          }
          if (out_a) {
            dBc_dp += T_b * Ci.dlam_a_dp * dPhi_a;  dBc_dz += T_b * Ci.dlam_a_dz * dPhi_a;
            dBw_dp += T_b * Ci.dlwa_dp   * dPhi_a;  dBw_dz += T_b * Ci.dlwa_dz   * dPhi_a;
          }
          // H2O row (Dirichlet-masked)
          globalResidual.data()[offset_u + stride_u * i] -= mwi * B_w;
          globalJacobian.data()[csrFull_w_w_DofLoops.data()[off_ii]] += mwi * (-dBw_dp);
          globalJacobian.data()[csrFull_w_n_DofLoops.data()[off_ii]] += mwi * (-dBw_dz);
          // CO2 row: the two-point flux, or the flux set on the face (outward, as
          // the comp-1 boundary loop applies it: R += g N_i dS)
          double B_c_applied;
          if (co2_set) {
            B_c_applied = -gset_a[a];
            globalResidual.data()[offset_n + stride_n * i] += gset_a[a];
          } else {
            B_c_applied = B_c;
            globalResidual.data()[offset_n + stride_n * i] -= B_c;
            globalJacobian.data()[csrFull_n_n_DofLoops.data()[off_ii]] += -dBc_dz;
            globalJacobian.data()[csrFull_n_w_DofLoops.data()[off_ii]] += -dBc_dp;
          }
          if (have_gas_budget) {
            gas_budget_node.data()[4 * numDOFs_n + i] -= B_c_applied;
            gas_budget_node.data()[5 * numDOFs_n + i] -= B_c_applied;
          }
          if (have_bf) {
            boundary_flux_node.data()[i]             += B_c_applied;
            boundary_flux_node.data()[numDOFs_n + i] += B_w;
          }
          // General MCL: the face's bar state (secant D as on an edge slot, flux into
          // i = B) joins node i's exported extrema.  Faces are not corrected.
          if (fct_mcl == 2) {
            const double mc_i = mcl_mc[i], mw_i = mcl_mw[i];
            double Db = 0.0;
            if (mc_i > mcl_eps_m * (mc_i + mw_i) && B_c_applied < 0.0) Db = fmax(Db, -2.0 * B_c_applied / mc_i);
            if (mw_i > mcl_eps_m * (mc_i + mw_i) && B_w < 0.0)         Db = fmax(Db, -2.0 * B_w / mw_i);
            const double Wc = Db * mc_i + B_c_applied, WT = Wc + Db * mw_i + B_w;
            if (WT > 0.0) {
              const double zb = Wc / WT;
              mcl_zbar_min.data()[i] = fmin(mcl_zbar_min.data()[i], zb);
              mcl_zbar_max.data()[i] = fmax(mcl_zbar_max.data()[i], zb);
            }
          }
        }
      }
    }

    for (int i_n = 0; i_n < numDOFs_n; i_n++) {
      mLow_n.data()[i_n]    = m_n_DOF[i_n];
      mDotLow_n.data()[i_n] = (m_n_DOF[i_n] - mn_n.data()[i_n]) / dt;
    }

    // DIAG: net gas-flux imbalance (Python prints + MPI-reduces). The T-asymmetry
    // probes [0]/[1] retired with the DOF-graph loop; [2]=sum F, [3]=sum|F|.
    if (gas_diag.size() >= 4) {
      gas_diag.data()[0] = 0.0;
      gas_diag.data()[1] = 0.0;
      gas_diag.data()[2] = diag_sumF;
      gas_diag.data()[3] = diag_absF;
    }


    // ============================================================================
    // Comp-1 (CO2 / z) exterior boundary loop -- STAB=2 path. COMPOSITIONAL.
    //
    // P3c STATUS: BOUNDARY PORTED (2026-06-06). Slot 1 is the overall CO2
    // composition z, NOT a saturation. This loop computes the compositional
    // molar CO2 trace flux F_1.n, mirroring the FD-verified interior element
    // flux (calculateResidual / calculateJacobian, lines ~1119/1942):
    //   F_1 = rho_g*Y*u_g + rho_a*X*u_a,
    //   u_a = -(K krw/mu_w)(grad p - rho_a_mass g),    p_a = p
    //   u_g = -(K krg/mu_g)(grad p + pc'(S_a) grad S_a - rho_g_mass g),
    //   grad S_a = -(dSg/dp grad p + dSg/dz grad z),
    // with every saturation-dependent property recomputed from the FLASH
    // saturation S_g(p,z) (psk closures take the wetting Se_a = (1-S_g-S_wr)/
    // (1-S_wr)). The surface term from integrating div(F_1) by parts is
    // +(F_1.n) N_i dS, so the residual mirrors the interior with gradN_i -> n.
    //
    // BC handling: a Nitsche-style penalty drives z at the trace toward the
    // prescribed bc_u_n_ext_b (= z_BC) on Dirichlet-z faces (isDir_n != 0;
    // McWhorter-Sunada inlet). No-Dirichlet faces are no-flow (F_1.n = 0) so a
    // closed box conserves mass.
    //
    // Jacobian contributions (chain rule through the analytic flash; interior
    // gradN_i replaced by the boundary normal n_I):
    //   (1,1) self  : d(F_1.n)/dz  (value-block * trial_j + grad-block . gradN_j)
    //                 + Dirichlet penalty * trial_j.
    //   (1,0) cross : d(F_1.n)/dp  (value-block * trial_j + grad-block . gradN_j).
    //
    // NOTE: structurally a consistent CG/Nitsche trace flux (lambda at the
    // trace, no upwind), not the interior edge-based upwind potential flux. A
    // ghost-node TPFA boundary (F_b = tau_b lambda_up (Phi_BC - Phi_trace)) is
    // the eventual sharper form; see [[m_comp_co2_stab2_upwind_potential_flux]].
    // Closure dispatch uses PSK_TYPE_member set at the top of this routine.
    // ============================================================================
    for (proteus_index_t ebNE = 0; ebNE < nExteriorElementBoundaries_global; ebNE++) {
      const proteus_index_t ebN = exteriorElementBoundariesArray.data()[ebNE];
      const proteus_index_t eN  = elementBoundaryElementsArray.data()[ebN * 2 + 0];
      const int ebN_local = elementBoundaryLocalElementBoundariesArray.data()[ebN * 2 + 0];
      const proteus_index_t eN_nDOF_trial_element = eN * nDOF_trial_element;
      const int    mat_eN    = elementMaterialTypes.data()[eN];
      const double phi_eN    = thetaR.data()[mat_eN] + thetaSR.data()[mat_eN];
      const double alpha_eN  = alpha.data()[mat_eN];
      const double krn_end_eN = krn_end.data()[mat_eN];
      const double n_vg_eN   = n.data()[mat_eN];
      const double *KWs_eN   = &KWs.data()[mat_eN * nnz];
      const double S_wr_loc      = thetaR.data()[mat_eN] / phi_eN;
      const double one_m_Sr_loc  = 1.0 - S_wr_loc;
      const double Se_trap_L4846 = 1.0 - S_gr.data()[mat_eN] / one_m_Sr_loc;  // gas-only residual trapping

      double elementResidual_n_eb[nDOF_test_element];
      double elementJacobian_n_n_eb[nDOF_test_element][nDOF_trial_element];
      double elementJacobian_n_w_eb[nDOF_test_element][nDOF_trial_element];
      for (int i = 0; i < nDOF_test_element; i++) {
        elementResidual_n_eb[i] = 0.0;
        for (int j = 0; j < nDOF_trial_element; j++) {
          elementJacobian_n_n_eb[i][j] = 0.0;
          elementJacobian_n_w_eb[i][j] = 0.0;
        }
      }

      // Open p-Dirichlet face with the two-point boundary flux: its CO2 flux is
      // assembled with the H2O flux in the boundary pass after the DOF-graph loop.
      if (twoPointBoundaryFlux && !isSeepageFace.data()[ebNE]) {
        bool face_open1 = true;
        for (int k2 = 0; k2 < nQuadraturePoints_elementBoundary; k2++)
          face_open1 = face_open1 && isDOFBoundary_u.data()[ebNE * nQuadraturePoints_elementBoundary + k2];
        if (face_open1) continue;
      }

      for (int kb = 0; kb < nQuadraturePoints_elementBoundary; kb++) {
        const proteus_index_t ebNE_kb            = ebNE * nQuadraturePoints_elementBoundary + kb;
        const int ebN_local_kb       = ebN_local * nQuadraturePoints_elementBoundary + kb;
        const int ebN_local_kb_nSpace = ebN_local_kb * nSpace;

        double jac_ext[nSpace * nSpace], jacDet_ext, jacInv_ext[nSpace * nSpace];
        double boundaryJac_b[nSpace * (nSpace - 1)];
        double metricTensor_b[(nSpace - 1) * (nSpace - 1)];
        double metricTensorDetSqrt_b, dS_eb, normal_b[3];
        double xt_b, yt_b, zt_b, integralScaling_b;
        double x_eb, y_eb, z_eb;
        ck.calculateMapping_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
            mesh_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
            mesh_grad_trial_trace_ref.data(), boundaryJac_ref.data(),
            jac_ext, jacDet_ext, jacInv_ext, boundaryJac_b, metricTensor_b,
            metricTensorDetSqrt_b, normal_ref.data(), normal_b,
            x_eb, y_eb, z_eb);
        ck.calculateMappingVelocity_elementBoundary(eN, ebN_local, kb, ebN_local_kb,
            mesh_velocity_dof.data(), mesh_l2g.data(), mesh_trial_trace_ref.data(),
            xt_b, yt_b, zt_b, normal_b, boundaryJac_b, metricTensor_b,
            integralScaling_b);
        dS_eb = ((1.0 - MOVING_DOMAIN) * metricTensorDetSqrt_b
                + MOVING_DOMAIN * integralScaling_b) * dS_ref.data()[kb];

        // Trace solution and gradients.
        double u_grad_trial_trace_b[nDOF_trial_element * nSpace];
        ck.gradTrialFromRef(
            &u_grad_trial_trace_ref.data()[ebN_local_kb_nSpace * nDOF_trial_element],
            jacInv_ext, u_grad_trial_trace_b);
        double u_w_ext_b = 0.0, u_n_ext_b = 0.0;
        double grad_u_w_ext_b[nSpace], grad_u_n_ext_b[nSpace];
        ck.valFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element],
                      u_w_ext_b);
        ck.valFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                      &u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element],
                      u_n_ext_b);
        ck.gradFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial_trace_b, grad_u_w_ext_b);
        ck.gradFromDOF(u_dof_n.data(), &u_l2g.data()[eN_nDOF_trial_element],
                       u_grad_trial_trace_b, grad_u_n_ext_b);

        // Dirichlet target for u_n (no-op when isDOFBoundary_n == 0).
        // With the two-point flux a point that is also p-Dirichlet gets no Nitsche
        // term: on an open face the boundary pass carries the CO2 flux (and the face
        // was skipped above), and a point of a face that is not open is a wall.  The
        // Nitsche path is for z-Dirichlet faces without p Dirichlet.
        const int    isDir_n      = (twoPointBoundaryFlux && isDOFBoundary_u.data()[ebNE_kb])
                                  ? 0 : isDOFBoundary_n.data()[ebNE_kb];
        const double bc_u_n_ext_b = isDir_n * ebqe_bc_u_n_ext.data()[ebNE_kb]
                                  + (1 - isDir_n) * u_n_ext_b;

        
        const double p_clb = fmax(u_w_ext_b, 1.0e2);
        ::m_comp_co2::flash::FlashState fsb =
            ::m_comp_co2::flash::flashPZ(p_clb, u_n_ext_b, T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        double S_g_b = fsb.S_g, dSgb_dp = fsb.dS_g_dp, dSgb_dz = fsb.dS_g_dz;
        // Per-rock closure on the Nitsche path (z-Dirichlet face): with vertex
        // (Lobatto) boundary quadrature this point is a face vertex; at an interface node read this element's rock's S_r.
        if (per_rock && isDir_n) {
          int a_v = -1;
          for (int a = 0; a < nDOF_trial_element; a++)
            if (u_trial_trace_ref.data()[ebN_local_kb * nDOF_test_element + a] > 1.0 - 1.0e-12) a_v = a;
          if (a_v < 0)
            throw std::runtime_error("m_comp_co2: per_rock_closure needs vertex (Lobatto) boundary quadrature");
          const proteus_index_t gv = u_l2g.data()[eN_nDOF_trial_element + a_v];
          if (node_multi[gv]) {
            const proteus_index_t o = gv * nRock + mat_eN;
            S_g_b = rS[o];  dSgb_dp = rS_dp[o];  dSgb_dz = rS_dz[o];
          }
        }
        const double Sa_b = 1.0 - S_g_b;
        // wetting effective saturation from the FLASH saturation + (p,z) derivs.
        const double Se_raw_b = (Sa_b - S_wr_loc) / one_m_Sr_loc;
        double Se_b, dSe_dp_b, dSe_dz_b;
        if (Se_raw_b <= 0.0)      { Se_b = 0.0; dSe_dp_b = 0.0; dSe_dz_b = 0.0; }
        else if (Se_raw_b >= 1.0) { Se_b = 1.0; dSe_dp_b = 0.0; dSe_dz_b = 0.0; }
        else { Se_b = Se_raw_b; dSe_dp_b = -dSgb_dp/one_m_Sr_loc; dSe_dz_b = -dSgb_dz/one_m_Sr_loc; }
        double KWr_b=0.0, DKWr_b=0.0, thW_b=0.0, DthW_b=0.0, KNr_b=0.0, DKNr_b=0.0;
        double pc_b=0.0, dpc_dSe_b=0.0, d2pc_b=0.0;
        if (PSK_TYPE_member == 1) {
          proteus::m_comp_co2::psk::bc_wetting_from_Se(Se_b, alpha_eN, n_vg_eN,
              thetaR.data()[mat_eN], thetaSR.data()[mat_eN], thW_b, DthW_b, KWr_b, DKWr_b);
          proteus::m_comp_co2::psk::bc_kr_nonwetting_from_Se(Se_b, alpha_eN, n_vg_eN, KNr_b, DKNr_b, Se_trap_L4846);
          proteus::m_comp_co2::psk::bc_pc_from_Se(Se_b, alpha_eN, n_vg_eN, bc_Se_min.data()[mat_eN], pc_b, dpc_dSe_b, d2pc_b);
        } else {
          proteus::m_comp_co2::psk::vgm_wetting_from_Se(Se_b, alpha_eN, n_vg_eN,
              thetaR.data()[mat_eN], thetaSR.data()[mat_eN], thW_b, DthW_b, KWr_b, DKWr_b);
          proteus::m_comp_co2::psk::vgm_kr_nonwetting_from_Se(Se_b, alpha_eN, n_vg_eN, KNr_b, DKNr_b, Se_trap_L4846);
          proteus::m_comp_co2::psk::vgm_pc_from_Se(Se_b, alpha_eN, n_vg_eN, pc_b, dpc_dSe_b, d2pc_b);
        }
        KNr_b *= krn_end_eN;  DKNr_b *= krn_end_eN;
        const double pcp_b     = dpc_dSe_b / one_m_Sr_loc;            // pc'(S_a)
        const double dpcp_dp_b = (d2pc_b / one_m_Sr_loc) * dSe_dp_b;  // d pc'(S_a)/dp
        const double dpcp_dz_b = (d2pc_b / one_m_Sr_loc) * dSe_dz_b;
        // mass densities for gravity (molar density * mean molar mass) + derivs.
        const double dMm_b = ::m_comp_co2::eos::M_CO2_KG - ::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_g_b = fsb.Y*::m_comp_co2::eos::M_CO2_KG + (1.0-fsb.Y)*::m_comp_co2::eos::M_H2O_KG;
        const double Mbar_a_b = fsb.X*::m_comp_co2::eos::M_CO2_KG + (1.0-fsb.X)*::m_comp_co2::eos::M_H2O_KG;
        const double rho_g_mass_b = fsb.rho_g*Mbar_g_b, rho_a_mass_b = fsb.rho_a*Mbar_a_b;
        const double drgm_dp_b = fsb.drho_g_dp*Mbar_g_b + fsb.rho_g*fsb.dY_dp*dMm_b;
        const double drgm_dz_b =                          fsb.rho_g*fsb.dY_dz*dMm_b;
        const double dram_dp_b = fsb.drho_a_dp*Mbar_a_b + fsb.rho_a*fsb.dX_dp*dMm_b;
        const double dram_dz_b = fsb.drho_a_dz*Mbar_a_b + fsb.rho_a*fsb.dX_dz*dMm_b;
        // CO2 transport coefficients Ag=rho_g*Y, Aa=rho_a*X + (p,z) derivatives.
        const double Ag = fsb.rho_g*fsb.Y, Aa = fsb.rho_a*fsb.X;
        const double dAg_dp = fsb.drho_g_dp*fsb.Y + fsb.rho_g*fsb.dY_dp;
        const double dAg_dz =                        fsb.rho_g*fsb.dY_dz;
        const double dAa_dp = fsb.drho_a_dp*fsb.X + fsb.rho_a*fsb.dX_dp;
        const double dAa_dz = fsb.drho_a_dz*fsb.X + fsb.rho_a*fsb.dX_dz;
        // per-direction Darcy velocities ug[I], ua[I] + value-block partials
        // (gradients held fixed). Mobilities carry the 1/mu_n (gas) factor.
        double ug_b[nSpace], ua_b[nSpace];
        double dug_dp_b[nSpace], dug_dz_b[nSpace], dua_dp_b[nSpace], dua_dz_b[nSpace];
        for (int I = 0; I < nSpace; I++) {
          double ugI=0.0, uaI=0.0, dugp=0.0, dugz=0.0, duap=0.0, duaz=0.0;
          for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
            const proteus_csr_index_t J = a_colind.data()[ii];
            const double Kii = KWs_eN[ii];
            const double Mob_g = KNr_b*Kii/mu_n, Mob_a = KWr_b*Kii;
            const double dMobg_dp = (DKNr_b*Kii/mu_n)*dSe_dp_b, dMobg_dz = (DKNr_b*Kii/mu_n)*dSe_dz_b;
            const double dMoba_dp = (DKWr_b*Kii)*dSe_dp_b,        dMoba_dz = (DKWr_b*Kii)*dSe_dz_b;
            const double gJ = gravity.data()[J];
            const double gradSa = -(dSgb_dp*grad_u_w_ext_b[J] + dSgb_dz*grad_u_n_ext_b[J]);
            const double gp_a = grad_u_w_ext_b[J] - rho_a_mass_b*gJ;
            const double gp_g = grad_u_w_ext_b[J] + pcp_b*gradSa - rho_g_mass_b*gJ;
            ugI -= Mob_g*gp_g;  uaI -= Mob_a*gp_a;
            const double dgradSa_dp = -(fsb.d2S_g_dp2 *grad_u_w_ext_b[J] + fsb.d2S_g_dpdz*grad_u_n_ext_b[J]);
            const double dgradSa_dz = -(fsb.d2S_g_dpdz*grad_u_w_ext_b[J] + fsb.d2S_g_dz2 *grad_u_n_ext_b[J]);
            const double dgpg_dp = dpcp_dp_b*gradSa + pcp_b*dgradSa_dp - drgm_dp_b*gJ;
            const double dgpg_dz = dpcp_dz_b*gradSa + pcp_b*dgradSa_dz - drgm_dz_b*gJ;
            dugp -= dMobg_dp*gp_g + Mob_g*dgpg_dp;
            dugz -= dMobg_dz*gp_g + Mob_g*dgpg_dz;
            duap -= dMoba_dp*gp_a + Mob_a*(-dram_dp_b*gJ);
            duaz -= dMoba_dz*gp_a + Mob_a*(-dram_dz_b*gJ);
          }
          ug_b[I]=ugI; ua_b[I]=uaI;
          dug_dp_b[I]=dugp; dug_dz_b[I]=dugz; dua_dp_b[I]=duap; dua_dz_b[I]=duaz;
        }

        // F_1 . n at this QP (consistent flux, before the penalty term which
        // depends only on the test-function row).
        double F_n_dot_n = 0.0;
        for (int I = 0; I < nSpace; I++) {
          F_n_dot_n += (Ag*ug_b[I] + Aa*ua_b[I]) * normal_b[I];
        }
        // value-block scalars dotted with the normal (interior gradN_i -> n_I).
        double Sval_p_b = 0.0, Sval_z_b = 0.0;
        for (int I = 0; I < nSpace; I++) {
          Sval_p_b += (dAg_dp*ug_b[I] + Ag*dug_dp_b[I] + dAa_dp*ua_b[I] + Aa*dua_dp_b[I]) * normal_b[I];
          Sval_z_b += (dAg_dz*ug_b[I] + Ag*dug_dz_b[I] + dAa_dz*ua_b[I] + Aa*dua_dz_b[I]) * normal_b[I];
        }
        // IIPG penalty scaled by the comp-1 diffusion magnitude a_n (= rho_g*Y*
        // krn/mu_n + rho_a*X*krw, times a representative K/mu_w; frozen in the
        // Jacobian). The bare framework penalty (const/h) is ~1e4x too weak vs
        // the molar-density-scaled comp-1 equation, so z floats off the BC.
        double Kw_rep = 0.0;
        for (int ii = 0; ii < nnz; ii++) Kw_rep = fmax(Kw_rep, fabs(KWs_eN[ii]));
        const double a_n_scale = (Ag*KNr_b/mu_n + Aa*KWr_b) * Kw_rep;
        const double penalty = ebqe_penalty_ext.data()[ebNE_kb] * a_n_scale;
        if (isDir_n) {
          // Nitsche penalty drives z at the trace toward the prescribed BC.
          F_n_dot_n += penalty * (u_n_ext_b - bc_u_n_ext_b);
        } else {
          // No Dirichlet on z => no-flow / closed boundary for the CO2 eq.
          // The consistent interior-trace flux must NOT be applied here: it
          // is generally nonzero (gravity + capillary at the trace) and would
          // inject a spurious boundary flux that breaks mass conservation on
          // a closed box. This mirrors STAB=0's calculateResidual, whose
          // exterior loop adds nothing to the gas equation. Only true
          // Dirichlet faces get the consistent flux + Nitsche penalty.
          F_n_dot_n = isAdvectiveFluxBoundary_n.data()[ebNE_kb] ? ebqe_bc_advectiveFlux_n_ext.data()[ebNE_kb] : 0.0;   // set CO2 flux (0 = no-flow)
        }

        for (int i = 0; i < nDOF_test_element; i++) {
          const double test_i_dS = u_test_trace_ref.data()[
              ebN_local_kb * nDOF_test_element + i] * dS_eb;
          // Residual contribution: +(F_1.n) N_i dS.
          elementResidual_n_eb[i] += F_n_dot_n * test_i_dS;
          // Jacobian (per trial j).  d(F_1.n)/du_j = value-block * trial_j +
          // gradient-block . gradN_j, the interior chain rule with gradN_i->n.
          for (int j = 0; j < nDOF_trial_element; j++) {
            const double trial_j_b = u_trial_trace_ref.data()[
                ebN_local_kb * nDOF_test_element + j];
            // gradient-block scalars dotted with the normal:
            //   sum_{I,ii} (dF_1[I]/dgrad_var[J]) gradN_j[J] n_I.
            double Sgrad_p_b = 0.0, Sgrad_z_b = 0.0;
            for (int I = 0; I < nSpace; I++) {
              for (proteus_csr_index_t ii = a_rowptr.data()[I]; ii < a_rowptr.data()[I + 1]; ii++) {
                const proteus_csr_index_t J = a_colind.data()[ii];
                const double Kii = KWs_eN[ii];
                const double Mob_g = KNr_b*Kii/mu_n, Mob_a = KWr_b*Kii;
                const double gNjJ = u_grad_trial_trace_b[j * nSpace + J];
                // d ug[I]/d grad_p[J] = -Mob_g*(1 - pcp*dSg_dp); d ua[I]/d grad_p[J] = -Mob_a
                const double dFdgp = Ag*(-Mob_g*(1.0 - pcp_b*dSgb_dp)) + Aa*(-Mob_a);
                // d ug[I]/d grad_z[J] = -Mob_g*(-pcp*dSg_dz); d ua[I]/d grad_z[J] = 0
                const double dFdgz = Ag*(-Mob_g*(-pcp_b*dSgb_dz));
                Sgrad_p_b += dFdgp * gNjJ * normal_b[I];
                Sgrad_z_b += dFdgz * gNjJ * normal_b[I];
              }
            }
            // (1,1) self: d(F_1.n)/dz ; (1,0) cross: d(F_1.n)/dp.
            double jac_nn = Sval_z_b * trial_j_b + Sgrad_z_b;
            double jac_nw = Sval_p_b * trial_j_b + Sgrad_p_b;
            // Same no-flow gate as the residual: only Dirichlet faces
            // contribute a boundary flux (consistent flux + Nitsche penalty).
            if (isDir_n) {
              jac_nn += penalty * trial_j_b;
            } else {
              jac_nn = 0.0;
              jac_nw = 0.0;
            }
            elementJacobian_n_n_eb[i][j] += jac_nn * test_i_dS;
            elementJacobian_n_w_eb[i][j] += jac_nw * test_i_dS;
          }
        }
      } // kb

      // Scatter element-boundary contributions to global storage.
      for (int i = 0; i < nDOF_test_element; i++) {
        const proteus_index_t eN_i = eN * nDOF_test_element + i;
        const proteus_index_t gi   = u_l2g.data()[eN_i];
        globalResidual.data()[offset_n + stride_n * gi] += elementResidual_n_eb[i];
        if (have_gas_budget) {
          gas_budget_node.data()[4 * numDOFs_n + gi] += elementResidual_n_eb[i];
          gas_budget_node.data()[5 * numDOFs_n + gi] += elementResidual_n_eb[i];
        }
        for (int j = 0; j < nDOF_trial_element; j++) {
          const proteus_index_t ebN_i_j = ebN * 4 * nDOF_test_X_trial_element
                            + i * nDOF_trial_element + j;
          globalJacobian.data()[csrRowIndeces_n_n.data()[eN_i]
              + csrColumnOffsets_eb_n_n.data()[ebN_i_j]]
              += elementJacobian_n_n_eb[i][j];
          globalJacobian.data()[csrRowIndeces_n_w.data()[eN_i]
              + csrColumnOffsets_eb_n_w.data()[ebN_i_j]]
              += elementJacobian_n_w_eb[i][j];
        }
      }
    } // ebNE
  }

  void invert(arguments_dict &args)
  {
    proteus::pyarray<proteus_csr_index_t>    &a_rowptr             = args.array<proteus_csr_index_t>("a_rowptr");
    proteus::pyarray<proteus_csr_index_t>    &a_colind             = args.array<proteus_csr_index_t>("a_colind");
    double               rho                  = args.scalar<double>("rho");        // freshwater reference (fallback)
    double               beta                 = args.scalar<double>("beta");
    proteus::pyarray<double> &gravity              = args.array<double>("gravity");
    proteus::pyarray<double> &alpha                = args.array<double>("alpha");
    proteus::pyarray<double> &n                    = args.array<double>("n");
    proteus::pyarray<double> &thetaR               = args.array<double>("thetaR");
    proteus::pyarray<double> &thetaSR              = args.array<double>("thetaSR");
    proteus::pyarray<double> &KWs                  = args.array<double>("KWs");
    proteus::pyarray<double> &krn_end              = args.array<double>("krn_end");
    proteus::pyarray<double> &S_gr                 = args.array<double>("S_gr");
    double               mu_n                 = args.scalar<double>("mu_n");
    proteus::pyarray<int>    &elementMaterialTypes = args.array<int>("elementMaterialTypes");
    proteus::pyarray<int>    &freeDOFMaterialTypes = args.array<int>("freeDOFMaterialTypes");
    proteus_index_t                  numDOFs              = args.scalar<proteus_index_t>("numDOFs");
    proteus::pyarray<double> &mIn  = args.array<double>("limited_solution");
    proteus::pyarray<double> &pOut = args.array<double>("u_dof");
    int                  USE_NEWTON_INVERT = args.scalar<int>("USE_NEWTON_INVERT");
    const int            PSK_TYPE          = args.scalar<int>("PSK_TYPE");
    const int            COMPONENT         = args.scalar<int>("COMPONENT");

    if (COMPONENT == 1) {
      // -------- Component-1 inverse (compositional): m_c -> u_n = z. --------
      // m_c = (phi*N)*z  =>  z = m_c / (phi*N).  rho_n_phi_dof_member caches the
      // lumped phi*N built by the residual / MassMatrix.  Clamp z to [0,1]
      // (overall CO2 mole fraction), NOT a saturation range.
      const int numDOFs_u = static_cast<int>(pOut.size());
      const bool have_rho_n_phi = (rho_n_phi_dof_member.size() ==
                                   static_cast<std::size_t>(numDOFs_u));
      // Fallback divisor (safety net only -- the residual/MassMatrix always
      // populate the cache first). A representative aqueous-rich molar density
      // keeps the magnitude sane if an orphan node ever reaches here.
      const int    mat0    = elementMaterialTypes.data()[0];
      const double phi_mat = thetaR.data()[mat0] + thetaSR.data()[mat0];
      const double phiN_fallback = phi_mat * 5.0e4;   // ~brine molar density [mol/m^3]
      for (int i = 0; i < numDOFs_u; i++) {
        const double phiN_i = have_rho_n_phi ? rho_n_phi_dof_member[i]
                                             : phiN_fallback;
        double z = mIn.data()[i] / std::max(phiN_i, 1.0e-16);
        // Safety clamp to [0,1]. A correct conservative FCT keeps
        // limited_solution_n in-bounds, so this should not trigger; it guards
        // against round-off / misconfiguration.
        if (z < 0.0) z = 0.0;
        if (z > 1.0) z = 1.0;
        pOut.data()[i] = z;
      }
      return;
    }

    // -------- Component-0 inverse: m_w -> p_w (Richards-style, 2-stage). --------
    // m_w = rho_w(p_w) * thetaW(Se(S_n)),  rho_w(p_w) = rho * exp(beta*p_w).
    // "Ill-posed for p_w ALONE" only means: you cannot recover p_w without S_n.
    // But S_n is the OTHER primary variable -- always available -- so:
    //   stage 1:  rho_w = m_w / thetaW(Se(S_n))     (S_n known => thetaW known)
    //   stage 2:  p_w   = ln(rho_w / rho) / beta    (analytic inverse of EOS)
    // Well-posed whenever beta != 0 and thetaW > 0 (always: S_n <= 1-S_wr).
    // The (limited) S_n field is passed as "u_dof_n".
    if (COMPONENT == 0) {
      if (beta == 0.0)
        throw std::runtime_error(
            "m_comp_co2::invert COMPONENT=0: beta == 0 makes rho_w(p_w) "
            "constant, so m_w carries no p_w information. Use beta > 0.");
      proteus::pyarray<double> &u_dof_n = args.array<double>("u_dof_n");
      const int numDOFs_w = static_cast<int>(pOut.size());
      // Material 0 fallback -- matches the COMPONENT==1 convention above.
      const int    mat0     = elementMaterialTypes.data()[0];
      const double alpha0   = alpha.data()[mat0];
      const double n_vg0    = n.data()[mat0];
      const double thetaR0  = thetaR.data()[mat0];
      const double thetaSR0 = thetaSR.data()[mat0];
      const double S_wr0    = thetaR0 / (thetaR0 + thetaSR0);
      const double one_m_Sr = 1.0 - S_wr0;
      for (int i = 0; i < numDOFs_w; i++) {
        const double S_n = u_dof_n.data()[i];
        double Se = (1.0 - S_n - S_wr0) / one_m_Sr;
        if (Se < 0.0) Se = 0.0; else if (Se > 1.0) Se = 1.0;
        double thetaW, DthetaW_DSe, KWr, DKWr_DSe;
        if (PSK_TYPE == 1)
          proteus::m_comp_co2::psk::bc_wetting_from_Se(
              Se, alpha0, n_vg0, thetaR0, thetaSR0, thetaW, DthetaW_DSe, KWr, DKWr_DSe);
        else
          proteus::m_comp_co2::psk::vgm_wetting_from_Se(
              Se, alpha0, n_vg0, thetaR0, thetaSR0, thetaW, DthetaW_DSe, KWr, DKWr_DSe);
        const double rho_w = (thetaW > 1.0e-14) ? mIn.data()[i] / thetaW : rho;
        pOut.data()[i] = std::log(std::max(rho_w / rho, 1.0e-300)) / beta;
      }
      (void)a_rowptr; (void)a_colind; (void)gravity; (void)KWs;
      (void)freeDOFMaterialTypes; (void)numDOFs; (void)USE_NEWTON_INVERT;
      return;
    }

    throw std::runtime_error(
        "m_comp_co2::invert: COMPONENT must be 0 (m_w -> p_w) or 1 (m_n -> S_n).");
  }

  void calculateMassMatrix(arguments_dict &args)
  {
    //element
    double               dt                  = args.scalar<double>("dt");
    proteus::pyarray<double> &mesh_trial_ref      = args.array<double>("mesh_trial_ref");
    proteus::pyarray<double> &mesh_grad_trial_ref = args.array<double>("mesh_grad_trial_ref");
    proteus::pyarray<double> &mesh_dof            = args.array<double>("mesh_dof");
    proteus::pyarray<double> &mesh_velocity_dof   = args.array<double>("mesh_velocity_dof");
    double               MOVING_DOMAIN       = args.scalar<double>("MOVING_DOMAIN");
    proteus::pyarray<proteus_index_t>    &mesh_l2g            = args.array<proteus_index_t>("mesh_l2g");
    proteus::pyarray<double> &dV_ref              = args.array<double>("dV_ref");
    proteus::pyarray<double> &u_trial_ref         = args.array<double>("u_trial_ref");
    proteus::pyarray<double> &u_grad_trial_ref    = args.array<double>("u_grad_trial_ref");
    proteus::pyarray<double> &u_test_ref          = args.array<double>("u_test_ref");
    proteus::pyarray<double> &u_grad_test_ref     = args.array<double>("u_grad_test_ref");
    //element boundary
    proteus::pyarray<double> &mesh_trial_trace_ref      = args.array<double>("mesh_trial_trace_ref");
    proteus::pyarray<double> &mesh_grad_trial_trace_ref = args.array<double>("mesh_grad_trial_trace_ref");
    proteus::pyarray<double> &dS_ref                    = args.array<double>("dS_ref");
    proteus::pyarray<double> &u_trial_trace_ref         = args.array<double>("u_trial_trace_ref");
    proteus::pyarray<double> &u_grad_trial_trace_ref    = args.array<double>("u_grad_trial_trace_ref");
    proteus::pyarray<double> &u_test_trace_ref          = args.array<double>("u_test_trace_ref");
    proteus::pyarray<double> &u_grad_test_trace_ref     = args.array<double>("u_grad_test_trace_ref");
    proteus::pyarray<double> &normal_ref                = args.array<double>("normal_ref");
    proteus::pyarray<double> &boundaryJac_ref           = args.array<double>("boundaryJac_ref");
    //physics
    proteus_index_t nElements_global = args.scalar<proteus_index_t>("nElements_global");
    //new
    proteus::pyarray<double> &ebqe_penalty_ext     = args.array<double>("ebqe_penalty_ext");
    proteus::pyarray<int>    &elementMaterialTypes = args.array<int>("elementMaterialTypes");
    proteus::pyarray<int>    &isSeepageFace        = args.array<int>("isSeepageFace");
    proteus::pyarray<proteus_csr_index_t>    &a_rowptr             = args.array<proteus_csr_index_t>("a_rowptr");
    proteus::pyarray<proteus_csr_index_t>    &a_colind             = args.array<proteus_csr_index_t>("a_colind");
    double               rho                  = args.scalar<double>("rho");
    double               beta                 = args.scalar<double>("beta");
    // gas-phase reference density and reference pressure for the linear EOS
    // rho_n_local(p_n) = rho_n * p_n / p_ref_n (p_ref_n>0) or constant rho_n.
    const double         rho_n_mm             = args.scalar<double>("rho_n");
    const double         p_ref_n              = args.scalar<double>("p_ref_n");
    const bool           rho_n_compressible   = (p_ref_n > 0.0);

    proteus::pyarray<double> &q_rho                = args.array<double>("q_rho");

    proteus::pyarray<double> &gravity              = args.array<double>("gravity");
    proteus::pyarray<double> &alpha                = args.array<double>("alpha");
    proteus::pyarray<double> &n                    = args.array<double>("n");
    proteus::pyarray<double> &thetaR               = args.array<double>("thetaR");
    proteus::pyarray<double> &thetaSR              = args.array<double>("thetaSR");
    proteus::pyarray<double> &KWs                  = args.array<double>("KWs");
    proteus::pyarray<double> &krn_end              = args.array<double>("krn_end");
    proteus::pyarray<double> &S_gr                 = args.array<double>("S_gr");
    double               mu_n                 = args.scalar<double>("mu_n");
    //end new
    double               useMetrics                                 = args.scalar<double>("useMetrics");
    double               alphaBDF                                   = args.scalar<double>("alphaBDF");
    int                  lag_shockCapturing                         = args.scalar<int>("lag_shockCapturing");
    double               shockCapturingDiffusion                    = args.scalar<double>("shockCapturingDiffusion");
    proteus::pyarray<proteus_index_t>    &u_l2g                                      = args.array<proteus_index_t>("u_l2g");
    // Comp-1 (z) map -- MUST match the residual's u_l2g_n so the mass / (1,1)
    // tangent is assembled on the same DOFs.
    proteus::pyarray<proteus_index_t>    &u_l2g_n                                   = args.array<proteus_index_t>("u_l2g_n");
    proteus::pyarray<proteus_index_t>    &r_l2g                                      = args.array<proteus_index_t>("r_l2g");
    proteus::pyarray<double> &elementDiameter                            = args.array<double>("elementDiameter");
    int                  degree_polynomial                          = args.scalar<int>("degree_polynomial");
    proteus::pyarray<double> &u_dof                                      = args.array<double>("u_dof");
    // u_dof_n always present in argsDict (getJacobian sets it from
    // self.u[1].dof in m_comp_co2.py).
    proteus::pyarray<double> &u_dof_n                                    = args.array<double>("u_dof_n");
    proteus::pyarray<double> &velocity                                   = args.array<double>("velocity");
    proteus::pyarray<double> &q_m_betaBDF                                = args.array<double>("q_m_betaBDF");
    proteus::pyarray<double> &cfl                                        = args.array<double>("cfl");
    proteus::pyarray<double> &q_numDiff_u_last                           = args.array<double>("q_numDiff_u_last");
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_u_u                          = args.array<proteus_csr_index_t>("csrRowIndeces_u_u");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_u_u                       = args.array<proteus_csr_index_t>("csrColumnOffsets_u_u");
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_n_n                          = args.array<proteus_csr_index_t>("csrRowIndeces_n_n");
    // (1,0) cross-block CSR maps for the gas-eq diffusion
    // against grad u_w. Currently allocated by the framework but unused by
    // the C++ assembly - 3c.2/3c.3 will write into them.
    proteus::pyarray<proteus_csr_index_t>    &csrRowIndeces_n_w                          = args.array<proteus_csr_index_t>("csrRowIndeces_n_w");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_n_n                       = args.array<proteus_csr_index_t>("csrColumnOffsets_n_n");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_n_w                       = args.array<proteus_csr_index_t>("csrColumnOffsets_n_w");
    proteus::pyarray<double> &globalJacobian                             = args.array<double>("globalJacobian");
    proteus::pyarray<double> &delta_x_ij                                 = args.array<double>("delta_x_ij");
    proteus_index_t                  nExteriorElementBoundaries_global          = args.scalar<proteus_index_t>("nExteriorElementBoundaries_global");
    proteus::pyarray<proteus_index_t>    &exteriorElementBoundariesArray             = args.array<proteus_index_t>("exteriorElementBoundariesArray");
    proteus::pyarray<proteus_index_t>    &elementBoundaryElementsArray               = args.array<proteus_index_t>("elementBoundaryElementsArray");
    proteus::pyarray<int>    &elementBoundaryLocalElementBoundariesArray = args.array<int>("elementBoundaryLocalElementBoundariesArray");
    proteus::pyarray<double> &ebqe_velocity_ext                          = args.array<double>("ebqe_velocity_ext");
    proteus::pyarray<int>    &isDOFBoundary_u                            = args.array<int>("isDOFBoundary_u");
    proteus::pyarray<double> &ebqe_bc_u_ext                              = args.array<double>("ebqe_bc_u_ext");
    // component-1 (S_n) boundary arrays.
    proteus::pyarray<int>    &isDOFBoundary_n                            = args.array<int>("isDOFBoundary_n");
    proteus::pyarray<double> &ebqe_bc_u_n_ext                            = args.array<double>("ebqe_bc_u_n_ext");
    proteus::pyarray<int>    &isFluxBoundary_u                           = args.array<int>("isFluxBoundary_u");
    proteus::pyarray<double> &ebqe_bc_flux_ext                           = args.array<double>("ebqe_bc_flux_ext");
    proteus::pyarray<proteus_csr_index_t>    &csrColumnOffsets_eb_u_u                    = args.array<proteus_csr_index_t>("csrColumnOffsets_eb_u_u");
    int                  LUMPED_MASS_MATRIX                         = args.scalar<int>("LUMPED_MASS_MATRIX");
    // PSK closure selector for evaluateCoefficients (read from argsDict).
    PSK_TYPE_member = args.scalar<int>("PSK_TYPE");
    immiscible_member = (args.scalar<int>("immiscible") != 0);
    T_C_member        = args.scalar<double>("T_C");      // temperature [degC] from input
    double Ct_sge = 4.0;
    //
    //loop over elements to compute volume integrals and load them into the element Jacobians and global Jacobian
    //
    for (proteus_index_t eN = 0; eN < nElements_global; eN++) {
      double elementJacobian_u_u[nDOF_test_element][nDOF_trial_element];
      for (int i = 0; i < nDOF_test_element; i++)
        for (int j = 0; j < nDOF_trial_element; j++) { elementJacobian_u_u[i][j] = 0.0; }
      for (int k = 0; k < nQuadraturePoints_element; k++) {
        proteus_index_t eN_k                  = eN * nQuadraturePoints_element + k, //index to a scalar at a quadrature point
          eN_k_nSpace             = eN_k * nSpace,
            eN_nDOF_trial_element = eN * nDOF_trial_element; //index to a vector at a quadrature point
        //declare local storage
        double u = 0.0, grad_u[nSpace], m = 0.0, dm = 0.0, f[nSpace], df[nSpace], a[nnz], da[nnz], as[nnz], m_t = 0.0, dm_t = 0.0, dpdeResidual_u_u[nDOF_trial_element], Lstar_u[nDOF_test_element], dsubgridError_u_u[nDOF_trial_element], tau = 0.0, tau0 = 0.0, tau1 = 0.0, jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], u_grad_trial[nDOF_trial_element * nSpace], dV, u_test_dV[nDOF_test_element], u_grad_test_dV[nDOF_test_element * nSpace], x, y, z, xt, yt, zt,
          G[nSpace * nSpace], G_dd_G, tr_G;

        //get jacobian, etc for mapping reference element
        ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(), mesh_trial_ref.data(), mesh_grad_trial_ref.data(), jac, jacDet, jacInv, x, y, z);
        ck.calculateMappingVelocity_element(eN, k, mesh_velocity_dof.data(), mesh_l2g.data(), mesh_trial_ref.data(), xt, yt, zt);
        //get the physical integration weight
        dV = fabs(jacDet) * dV_ref.data()[k];
        ck.calculateG(jacInv, G, G_dd_G, tr_G);
        //get the trial function gradients
        ck.gradTrialFromRef(&u_grad_trial_ref.data()[k * nDOF_trial_element * nSpace], jacInv, u_grad_trial);
        //get the solution
        ck.valFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], &u_trial_ref.data()[k * nDOF_trial_element], u);
        //get the solution gradients
        ck.gradFromDOF(u_dof.data(), &u_l2g.data()[eN_nDOF_trial_element], u_grad_trial, grad_u);
        //precalculate test function products with integration weights
        for (int j = 0; j < nDOF_trial_element; j++) {
          u_test_dV[j] = u_test_ref.data()[k * nDOF_trial_element + j] * dV;
          for (int I = 0; I < nSpace; I++) {
            u_grad_test_dV[j * nSpace + I] = u_grad_trial[j * nSpace + I] * dV; //cek warning won't work for Petrov-Galerkin
          }
        }
        //
        //calculate pde coefficients and derivatives at quadrature points
        //
        double Kr, dKr, thetaW;
        //const double rho_local = q_rho.data()[eN_k];
        // NOTE: the cek hack at line ~3170 (`dm = 1.0`) and the dm_t=1.0
        // override at the Jacobian assembly below make the final mass matrix
        // output independent of the coefficients here (result is just
        // M = integral N_i N_j dV regardless). Coefficient call is kept for
        // moving-mesh / VMS consistency.
        double dm_du_n_mm = 0.0, dkr_du_n_mm = 0.0;
        double df_du_n_mm[nSpace], da_du_n_mm[nnz];
        for (int I = 0; I < nSpace; I++) df_du_n_mm[I] = 0.0;
        for (int ii = 0; ii < nnz; ii++) da_du_n_mm[ii] = 0.0;
        double u_n_qp = 0.0;
        ck.valFromDOF(u_dof_n.data(),
                      &u_l2g_n.data()[eN_nDOF_trial_element],
                      &u_trial_ref.data()[k * nDOF_trial_element], u_n_qp);
        evaluateCoefficients_from_Se(a_rowptr.data(), a_colind.data(), rho, q_rho.data()[eN_k], beta, gravity.data(),
                                     alpha.data()[elementMaterialTypes.data()[eN]], n.data()[elementMaterialTypes.data()[eN]],
                                     thetaR.data()[elementMaterialTypes.data()[eN]], thetaSR.data()[elementMaterialTypes.data()[eN]],
                                     &KWs.data()[elementMaterialTypes.data()[eN] * nnz], u, u_n_qp,
                                     m, dm, dm_du_n_mm, f, df, df_du_n_mm, a, da, da_du_n_mm,
                                     as, Kr, dKr, dkr_du_n_mm, thetaW);
        //
        //moving mesh
        //
        double mesh_velocity[3];
        mesh_velocity[0] = xt;
        mesh_velocity[1] = yt;
        mesh_velocity[2] = zt;
        for (int I = 0; I < nSpace; I++) {
          f[I] -= MOVING_DOMAIN * m * mesh_velocity[I];
          df[I] -= MOVING_DOMAIN * dm * mesh_velocity[I];
        }
        //
        //calculate time derivatives
        //
        //cek hack
        dm = 1.0;
        ck.bdf(alphaBDF,
               q_m_betaBDF.data()[eN_k], //since m_t isn't used, we don't have to correct mass
               m, dm, m_t, dm_t);
        //
        //calculate subgrid error contribution to the Jacobian (strong residual, adjoint, jacobian of strong residual)
        //
        //calculate the adjoint times the test functions
        for (int i = 0; i < nDOF_test_element; i++) {
          int i_nSpace = i * nSpace;
          Lstar_u[i]   = ck.Advection_adjoint(df, &u_grad_test_dV[i_nSpace]);
        }
        //calculate the Jacobian of strong residual
        for (int j = 0; j < nDOF_trial_element; j++) {
          int j_nSpace        = j * nSpace;
          dpdeResidual_u_u[j] = ck.MassJacobian_strong(dm_t, u_trial_ref.data()[k * nDOF_trial_element + j]) + ck.AdvectionJacobian_strong(df, &u_grad_trial[j_nSpace]);
        }
        //tau and tau*Res
        calculateSubgridError_tau(elementDiameter.data()[eN], dm_t, df, cfl.data()[eN_k], tau0);

        calculateSubgridError_tau(Ct_sge, G, dm_t, df, tau1, cfl.data()[eN_k]);
        tau = useMetrics * tau1 + (1.0 - useMetrics) * tau0;

        for (int j = 0; j < nDOF_trial_element; j++) dsubgridError_u_u[j] = -tau * dpdeResidual_u_u[j];
        for (int i = 0; i < nDOF_test_element; i++) {
          for (int j = 0; j < nDOF_trial_element; j++) {
            if (LUMPED_MASS_MATRIX == 1) {
              if (i == j) elementJacobian_u_u[i][j] += u_test_dV[i];
            } else {
              int j_nSpace = j * nSpace;
              int i_nSpace = i * nSpace;
              dm_t = 1.0; //we are solving for continuum density explicitly
              elementJacobian_u_u[i][j] += ck.MassJacobian_weak(dm_t, u_trial_ref.data()[k * nDOF_trial_element + j], u_test_dV[i]);
            }
          } //j
        } //i
      } //k
      //
      //load into element Jacobian into global Jacobian
      //
      for (int i = 0; i < nDOF_test_element; i++) {
        proteus_index_t eN_i = eN * nDOF_test_element + i;
        proteus_index_t I    = u_l2g.data()[eN_i];
        for (int j = 0; j < nDOF_trial_element; j++) {
          proteus_index_t eN_i_j = eN_i * nDOF_trial_element + j;
          proteus_index_t J      = u_l2g.data()[eN * nDOF_trial_element + j];
          //globalJacobian.data()[csrRowIndeces_u_u.data()[eN_i] + csrColumnOffsets_u_u.data()[eN_i_j]] += elementJacobian_u_u[i][j];
          delta_x_ij.data()[3 * (csrRowIndeces_u_u.data()[eN_i] + csrColumnOffsets_u_u.data()[eN_i_j]) + 0] = mesh_dof.data()[I * 3 + 0] - mesh_dof.data()[J * 3 + 0];
          delta_x_ij.data()[3 * (csrRowIndeces_u_u.data()[eN_i] + csrColumnOffsets_u_u.data()[eN_i_j]) + 1] = mesh_dof.data()[I * 3 + 1] - mesh_dof.data()[J * 3 + 1];
          delta_x_ij.data()[3 * (csrRowIndeces_u_u.data()[eN_i] + csrColumnOffsets_u_u.data()[eN_i_j]) + 2] = mesh_dof.data()[I * 3 + 2] - mesh_dof.data()[J * 3 + 2];
        } //j
      } //i
    } //elements
    // (1,1) block: unit consistent mass / dt. Used by the time integrator.
    // Also refresh the cached nodal phi*rho_n so invert(COMPONENT=1) sees the
    // correct projection if mass-matrix assembly runs more recently than the
    // residual.
    const int numDOFs_u_mm = static_cast<int>(u_dof.size());
    // These are indexed by the comp-1 DOF (u_l2g_n), so they are sized by the
    // comp-1 DOF count u_dof_n.size(), not the comp-0 count u_dof.size().
    const int numDOFs_n_mm = static_cast<int>(u_dof_n.size());
    std::vector<double> rho_n_phi_mm(numDOFs_n_mm, 0.0);
    std::vector<double> ML_n_mm(numDOFs_n_mm, 0.0);
    // The (z, z) block of the STAB=1/2 Jacobian is complete from the residual's
    // edge loop (storage + fluxes, exact).  A unit mass M_ij/dt used to be added
    // here wherever an entry was below 1e-14; that made Newton inexact (e.g. a
    // horizontal brine edge, where dF/dz_j = 0 exactly) and is gone.
    for (proteus_index_t eN = 0; eN < nElements_global; eN++) {
      const int    mat_eN_mm = elementMaterialTypes.data()[eN];
      const double phi_eN_mm = thetaR.data()[mat_eN_mm] + thetaSR.data()[mat_eN_mm];
      const double alpha_eN_mm = alpha.data()[mat_eN_mm];
      const double n_vg_eN_mm  = n.data()[mat_eN_mm];
      const double S_wr_mm     = thetaR.data()[mat_eN_mm] / phi_eN_mm;
      const double one_m_Sr_mm = 1.0 - S_wr_mm;
      for (int k = 0; k < nQuadraturePoints_element; k++) {
        const proteus_index_t eN_nDOF_trial_element = eN * nDOF_trial_element;
        double jac[nSpace * nSpace], jacDet, jacInv[nSpace * nSpace], x, y, z;
        ck.calculateMapping_element(eN, k, mesh_dof.data(), mesh_l2g.data(),
                                    mesh_trial_ref.data(), mesh_grad_trial_ref.data(),
                                    jac, jacDet, jacInv, x, y, z);
        const double dV = fabs(jacDet) * dV_ref.data()[k];
        // P1 (compositional): pore volume here; phi*N is evaluated at the node
        // below, IDENTICAL to the residual's nodal rho_n_phi_dof, so
        // invert(COMP=1) recovers z = m_c/(phi*N) consistently.
        for (int i = 0; i < nDOF_test_element; i++) {
          const double test_i = u_test_ref.data()[k * nDOF_test_element + i];
          const proteus_index_t gi     = u_l2g_n.data()[eN * nDOF_test_element + i];   // comp-1 DOF
          rho_n_phi_mm[gi] += phi_eN_mm * test_i * dV;   // pore volume PV_i
          ML_n_mm[gi]      += test_i * dV;
        }
      }
    }
    for (int i = 0; i < numDOFs_n_mm; ++i) {
      if (ML_n_mm[i] > 0.0) {
        ::m_comp_co2::flash::FlashState fs_mm =
            ::m_comp_co2::flash::flashPZ(fmax(u_dof.data()[i], 1.0e2), u_dof_n.data()[i],
                                         T_C_member, m_NaCl_member, ::m_comp_co2::flash::EPS_Z, immiscible_member);
        rho_n_phi_mm[i] = rho_n_phi_mm[i] / ML_n_mm[i]
                        * (fs_mm.rho_g*fs_mm.S_g + fs_mm.rho_a*(1.0 - fs_mm.S_g));
      }
      else rho_n_phi_mm[i] = thetaR.data()[0] + thetaSR.data()[0];
      rho_n_phi_mm[i] = std::max(rho_n_phi_mm[i], 1.0e-16);
    }
    rho_n_phi_dof_member = rho_n_phi_mm;
  } //computeMassMatrix

  void dissolutionFlash(arguments_dict &args)
  {
    proteus::pyarray<double> &c_dof   = args.array<double>("c_dof");    // c   (in/out)
    proteus::pyarray<double> &Sn_dof  = args.array<double>("Sn_dof");   // S_n (in/out)
    const double rho_n           = args.scalar<double>("rho_n");
    const double X_sat           = args.scalar<double>("X_sat");
    const double c_sat           = args.scalar<double>("c_sat");
    const double k_d             = args.scalar<double>("k_d");     // dissolution rate [1/time]
    const double dt              = args.scalar<double>("dt");      // step size
    const proteus_index_t    numDOFs         = args.scalar<proteus_index_t>("numDOFs");
    if (X_sat <= 0.0 || k_d <= 0.0)
      return;                                    // dissolution disabled
    const double a = X_sat / c_sat;              // dissolved CO2 per unit c
    for (proteus_index_t i=0; i<numDOFs; i++)
      {
        const double Sn = Sn_dof.data()[i];
        const double c  = c_dof.data()[i];
        if (Sn > 0.0 && c < c_sat)
          {
            const double M    = rho_n * Sn + a * (1.0 - Sn) * c;
            const double c_eq = (M <= X_sat) ? (M / a) : c_sat;   // gas-limited; in [c, c_sat]
            const double r    = k_d * Sn * dt;
            const double frac = (r > 0.0) ? r / (1.0 + r) : 0.0;
            const double c_new = c + frac * (c_eq - c);           // in [c, c_eq]
            const double denom = rho_n - a * c_new;               // > 0 since a*c_new <= X_sat < rho_n
            double Sn_new = (denom != 0.0) ? (M - a * c_new) / denom : Sn;
            if (Sn_new < 0.0) Sn_new = 0.0;                       // safety (denom>0 keeps it >=0)
            c_dof.data()[i]  = c_new;
            Sn_dof.data()[i] = Sn_new;
          }
      }
    // --- PART 2: rebuild TADR's quadrature old-mass from the flashed fields ---
    proteus::pyarray<double> &q_m_tadr             = args.array<double>("q_m_tadr"); // TADR q[('m',0)] (out)
    proteus::pyarray<proteus_index_t>    &u_l2g                = args.array<proteus_index_t>("u_l2g");
    proteus::pyarray<double> &u_trial_ref          = args.array<double>("u_trial_ref");
    proteus::pyarray<int>    &elementMaterialTypes = args.array<int>("elementMaterialTypes");
    proteus::pyarray<double> &thetaR               = args.array<double>("thetaR");
    proteus::pyarray<double> &thetaSR              = args.array<double>("thetaSR");
    const double rho_f                        = args.scalar<double>("rho_f");
    const double rho_s                        = args.scalar<double>("rho_s");
    const proteus_index_t nElements_global                = args.scalar<proteus_index_t>("nElements_global");
    // Renamed (nQP_flash / nDOF_flash) to avoid shadowing the struct's
    // template parameters nQuadraturePoints_element / nDOF_trial_element.
    // These come from Python (derived from q[('m',0)].shape and the l2g),
    // so the q_m_tadr write stays in bounds.
    const int nQP_flash                       = args.scalar<int>("nQuadraturePoints_element");
    const int nDOF_flash                      = args.scalar<int>("nDOF_trial_element");
    const double eps = (rho_f != 0.0) ? (rho_s - rho_f) / rho_f : 0.0;
    for (proteus_index_t eN = 0; eN < nElements_global; eN++)
      {
        const int    mat    = elementMaterialTypes.data()[eN];
        const double phi_eN  = thetaR.data()[mat] + thetaSR.data()[mat];
        const proteus_index_t eN_nDOF = eN * nDOF_flash;
        for (int k = 0; k < nQP_flash; k++)
          {
            double c_k = 0.0, Sn_k = 0.0;
            ck.valFromDOF(c_dof.data(),  &u_l2g.data()[eN_nDOF],
                          &u_trial_ref.data()[k * nDOF_flash], c_k);
            ck.valFromDOF(Sn_dof.data(), &u_l2g.data()[eN_nDOF],
                          &u_trial_ref.data()[k * nDOF_flash], Sn_k);
            const double thetaW = phi_eN * (1.0 - Sn_k);
            const double rho    = rho_f * (1.0 + eps * c_k);
            q_m_tadr.data()[eN * nQP_flash + k] = thetaW * rho * c_k;
          }
      }
  } //dissolutionFlash

  // ---- Post-step derived-field export ---------------------------------------
  // Per-node value-only flash of the PRIMARY (p,z) state into the three
  // human-facing compositional fields that the archiver writes to the XDMF:
  //   Sg = free-gas saturation               (FlashState.S_g)
  //   X  = CO2 mole fraction dissolved in brine  (FlashState.X)
  //   c  = brine CO2 MASS concentration [kg/m^3] = rho_a * X * M_CO2
  void calculateFlashFields(arguments_dict &args)
  {
    proteus::pyarray<double> &p_dof  = args.array<double>("p_dof");   // comp-0 (pressure) [Pa]
    proteus::pyarray<double> &z_dof  = args.array<double>("z_dof");   // comp-1 (overall CO2 mole frac)
    proteus::pyarray<double> &Sg_dof = args.array<double>("Sg_dof");  // out: gas saturation
    proteus::pyarray<double> &X_dof  = args.array<double>("X_dof");   // out: CO2 mole frac in brine
    proteus::pyarray<double> &c_dof  = args.array<double>("c_dof");   // out: brine CO2 mass conc [kg/m^3]
    const proteus_index_t numDOFs           = args.scalar<proteus_index_t>("numDOFs");
    immiscible_member = (args.scalar<int>("immiscible") != 0);
    T_C_member        = args.scalar<double>("T_C");      // temperature [degC] from input
    const double M_CO2 = 0.04401;                                // CO2 molar mass [kg/mol]
    for (proteus_index_t i=0; i<numDOFs; i++)
      {
        const double p_i = (p_dof.data()[i] > 1.0e2) ? p_dof.data()[i] : 1.0e2;
        double z_i = z_dof.data()[i];
        if (z_i < 1.0e-12)        z_i = 1.0e-12;                  // match plot-side clamp
        if (z_i > 1.0 - 1.0e-12)  z_i = 1.0 - 1.0e-12;
        ::m_comp_co2::flash::FlashState fs =
            ::m_comp_co2::flash::flashPZ(p_i, z_i, T_C_member, m_NaCl_member,
                                         ::m_comp_co2::flash::EPS_Z,
                                         immiscible_member);
        Sg_dof.data()[i] = fs.S_g;
        X_dof.data()[i]  = (fs.X > 0.0) ? fs.X : 0.0;
        c_dof.data()[i]  = (fs.rho_a * fs.X > 0.0) ? fs.rho_a * fs.X * M_CO2 : 0.0;
      }
    // Per-rock closure: min / max of S_r over the rocks at each node (the
    // flash's S_g at one-rock nodes and before the first residual).
    if (args.scalar<int>("per_rock_closure")) {
      proteus::pyarray<double> &Sg_min = args.array<double>("Sg_rock_min_dof");
      proteus::pyarray<double> &Sg_max = args.array<double>("Sg_rock_max_dof");
      const bool have = (static_cast<int>(Sg_rock_min_member.size()) >= numDOFs);
      for (proteus_index_t i=0; i<numDOFs; i++) {
        const bool multi = have && !std::isnan(Sg_rock_min_member[i]);
        Sg_min.data()[i] = multi ? Sg_rock_min_member[i] : Sg_dof.data()[i];
        Sg_max.data()[i] = multi ? Sg_rock_max_member[i] : Sg_dof.data()[i];
      }
    }
  } //calculateFlashFields
}; //M_comp_co2

inline M_comp_co2_base *newm_comp_co2(int nSpaceIn, int nQuadraturePoints_elementIn, int nDOF_mesh_trial_elementIn, int nDOF_trial_elementIn, int nDOF_test_elementIn, int nQuadraturePoints_elementBoundaryIn, int CompKernelFlag)
{
  if (nSpaceIn == 1)
    return proteus::chooseAndAllocateDiscretization1D<M_comp_co2_base, M_comp_co2, CompKernel>(nSpaceIn, nQuadraturePoints_elementIn, nDOF_mesh_trial_elementIn, nDOF_trial_elementIn, nDOF_test_elementIn, nQuadraturePoints_elementBoundaryIn, CompKernelFlag);
  else if (nSpaceIn == 2)
    return proteus::chooseAndAllocateDiscretization2D<M_comp_co2_base, M_comp_co2, CompKernel>(nSpaceIn, nQuadraturePoints_elementIn, nDOF_mesh_trial_elementIn, nDOF_trial_elementIn, nDOF_test_elementIn, nQuadraturePoints_elementBoundaryIn, CompKernelFlag);
  else {
    assert(nSpaceIn == 3);
    return proteus::chooseAndAllocateDiscretization<M_comp_co2_base, M_comp_co2, CompKernel>(nSpaceIn, nQuadraturePoints_elementIn, nDOF_mesh_trial_elementIn, nDOF_trial_elementIn, nDOF_test_elementIn, nQuadraturePoints_elementBoundaryIn, CompKernelFlag);
  }
}
} // namespace m_comp_co2
} // namespace proteus
#endif
