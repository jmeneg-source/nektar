///////////////////////////////////////////////////////////////////////////////
//
// File: PEMFCMultilayer.h
//
// Section-slice (pseudo-3D multilayer) PEM fuel cell model on one 2D
// mesh: four stacked gas layers (cathode channel cc, cathode GDL cg,
// anode channel ac, anode GDL ag) coupled by inter-layer exchange
// sources. Implemented in gated stages that are selected by the
// variables of the session:
//
//   stage 1 (8 variables): wO2_cc, wH2O_cc, wO2_cg, wH2O_cg,
//           wH2_ac, wH2O_ac, wH2_ag, wH2O_ag
//           isothermal, single-phase, dry membrane; frozen per-layer
//           velocities; two-electrode kinetics (MultilayerKinetics).
//   stage 2 (12 variables): + Tcc, Tcg, Tac, Tag
//           per-layer energy equations with the reference heat sources
//           (var17/27/28/29), film and stack exchange, wall convection
//           on the rib fraction; gas properties from GasProps at the
//           layer temperature (Wilke mixing); temperature feeds back
//           into the kinetics, the equilibrium potentials and the
//           saturation pressure.
//   stage 3 (14 variables): + scc, scg
//           cathode liquid water (Ye and Nguyen 2007 capillary
//           diffusivity, slip convection, channel-GDL exchange),
//           phase change (var9), algebraic membrane water with
//           electro-osmotic drag (var11/var31). Product water enters
//           the liquid phase, as in the reference.
//
// Each stage recovers the previous one exactly when its new physics is
// switched off (HeatSources = 0 with uniform T; PhaseChange = 0 and
// WaterDrag = 0). The 8-variable path is numerically identical to the
// stage-1 solver of versions 12.x.
//
// Part of the nektar++_fuel_cells project (EPUSP / RCGI / BUGA-LAB).
//
///////////////////////////////////////////////////////////////////////////////

#ifndef NEKTAR_SOLVERS_PEMFCSOLVER_EQUATIONSYSTEMS_PEMFCMULTILAYER_H
#define NEKTAR_SOLVERS_PEMFCSOLVER_EQUATIONSYSTEMS_PEMFCMULTILAYER_H

#include <PEMFCSolver/Kinetics/GasProps.h>
#include <PEMFCSolver/Kinetics/MultilayerKinetics.h>
#include <SolverUtils/EquationSystem.h>

namespace Nektar
{
class PEMFCMultilayer : public SolverUtils::EquationSystem
{
public:
    friend class MemoryManager<PEMFCMultilayer>;

    static SolverUtils::EquationSystemSharedPtr create(
        const LibUtilities::SessionReaderSharedPtr &pSession,
        const SpatialDomains::MeshGraphSharedPtr &pGraph)
    {
        SolverUtils::EquationSystemSharedPtr p =
            MemoryManager<PEMFCMultilayer>::AllocateSharedPtr(pSession, pGraph);
        p->InitObject();
        return p;
    }

    static std::string className;

    virtual ~PEMFCMultilayer();

    // Field indices (fixed order).
    enum FieldIdx
    {
        eO2cc = 0,
        eH2Occ,
        eO2cg,
        eH2Ocg,
        eH2ac,
        eH2Oac,
        eH2ag,
        eH2Oag,
        eNumFields, // species fields (stage 1)
        eTcc = 8,
        eTcg,
        eTac,
        eTag,
        eNumFieldsT, // 12: stage 2
        eScc = 12,
        eScg,
        eNumFieldsS // 14: stage 3
    };

protected:
    PEMFCMultilayer(const LibUtilities::SessionReaderSharedPtr &pSession,
                    const SpatialDomains::MeshGraphSharedPtr &pGraph);

    void v_InitObject(bool DeclareFields = true) override;
    void v_DoInitialise(bool dumpInitialConditions = true) override;
    void v_DoSolve() override;
    virtual void v_GenerateSummary(SolverUtils::SummaryList &s);
    virtual void v_ExtraFldOutput(
        std::vector<Array<OneD, NekDouble>> &fieldcoeffs,
        std::vector<std::string> &variables);

private:
    // One steady variable-coefficient ADR solve for field f:
    //   vel . grad u - div(diff grad u) + kfld u = rhs
    // with pointwise sink kfld [1/s] and source rhs (units of u per
    // second). The species overload builds vel and diff from the
    // layer of f.
    void SolveField(int f, const Array<OneD, NekDouble> &kfld,
                    const Array<OneD, NekDouble> &rhs);
    void SolveFieldVar(int f, const Array<OneD, Array<OneD, NekDouble>> &vel,
                       const Array<OneD, NekDouble> &diff,
                       const Array<OneD, NekDouble> &kfld,
                       const Array<OneD, NekDouble> &rhs);

    // Pointwise closure sweep: mixture molar masses, partial
    // pressures, kinetics -> m_iloc/m_etaC/m_etaAn; with the later
    // stages also the heat sources, phase change and membrane water.
    void UpdateClosures();

    // Stage-2 energy solves and stage-3 water solves (one Picard
    // iteration each).
    void SolveEnergy(const std::vector<Array<OneD, NekDouble>> &old);
    void SolveWater(const std::vector<Array<OneD, NekDouble>> &old);

    // Per-layer (4) frozen velocities, [layer][dim][nq].
    Array<OneD, Array<OneD, Array<OneD, NekDouble>>> m_vel;
    Array<OneD, NekDouble> m_designC; // cathode mask
    Array<OneD, NekDouble> m_designA; // anode mask
    Array<OneD, NekDouble> m_iloc;    // current used by the species sinks
    Array<OneD, NekDouble> m_etaC;
    Array<OneD, NekDouble> m_etaAn;

    // v12.4 reactant-availability ramp (ReactantRamp = w_thr > 0).
    // The kinetic current is scaled by min(1, w/w_thr) of each GDL
    // reactant, so a starved point carries the current its reactant
    // supply sustains instead of the on/off cycle of the bare closure.
    // Inactive where w > w_thr. Off by default (w_thr = 0).
    NekDouble m_reactRamp = 0.0;

    PEMFC::MultilayerKinetics m_kin;

    // Geometry / properties (ground-truth defaults).
    NekDouble m_Hch, m_Hgdl;
    NekDouble m_pAbs; // absolute pressure [Pa]
    NekDouble m_T;
    NekDouble m_rhoC, m_rhoA;                        // layer densities [kg/m^3]
    NekDouble m_DO2H2O, m_DO2N2, m_DN2H2O, m_DH2H2O; // ref binary D
    NekDouble m_epsGdl;                              // GDL porosity (Bruggeman)
    // Molar masses.
    static constexpr double kMO2  = 0.032;
    static constexpr double kMH2  = 0.002;
    static constexpr double kMN2  = 0.028;
    static constexpr double kMH2O = 0.018;

    int m_picardIters;
    NekDouble m_picardTol;
    NekDouble m_picardRelax;

    // ---- stage 2: energy -------------------------------------------
    bool m_energy = false;
    int m_heatSources; // 1: reference sources on; 0: gate (pure transport)
    NekDouble m_Tin, m_Tref, m_hconv, m_hwall;
    NekDouble m_ktGdlTP, m_ktGdlIP, m_ktCl, m_ktMem, m_Hcl, m_Hm, m_sigmaMem;
    NekDouble m_cpSolid, m_Hlat;
    // additions to the reference thermal model (v13): plate thermostat
    // h_cool (T - Tcool) on the channel layers and GDL-to-rib solid
    // conduction 2 k_TP / H_gdl on the rib fraction
    NekDouble m_hcool, m_Tcool;
    int m_ribContact;
    NekDouble m_eeqOffC, m_eeqOffA; // reference minus Shomate at Tcell
    // per-point closures (stage 2)
    Array<OneD, NekDouble> m_qgen[4];  // generation per layer [W/m^2]
    Array<OneD, NekDouble> m_cpEff[4]; // rho Cp_eff [J/m^3/K]
    Array<OneD, NekDouble> m_keff[4];  // [W/m/K]
    NekDouble m_cFilm, m_cStack;       // exchange coefficients [W/m^2/K]
    // ---- stage 3: water ---------------------------------------------
    bool m_water = false;
    int m_phaseChange, m_waterDrag;
    NekDouble m_Kcond, m_Kevap, m_DsCh, m_HsGdlCh, m_rhoLiq, m_muLiq,
        m_kappaGdl, m_muFlowC, m_rhoMem, m_EWMem, m_Dreg;
    Array<OneD, NekDouble> m_sphase[2]; // per area [kg/m^2/s], cc and cg
    Array<OneD, NekDouble> m_dP[2];     // x_h2o p - psat [Pa]
    Array<OneD, NekDouble> m_pcA[2];    // rate coefficient [kg/m^3/s/Pa]
    Array<OneD, NekDouble> m_xw[2];     // x_h2o / w_h2o (lagged ratio)
    Array<OneD, NekDouble> m_ssat; // channel->GDL liquid exchange [kg/m^2/s]
    Array<OneD, NekDouble> m_slambA, m_slambC; // membrane water [kg/m^2/s]
    Array<OneD, NekDouble> m_dslambA; // d(S_lamb_a)/d(w_h2o_ag) [kg/m^2/s]
    Array<OneD, NekDouble> m_lamMemb;
    Array<OneD, NekDouble> m_dsGdl;   // Ds_gdl(s) [m^2/s]
    Array<OneD, NekDouble> m_xh2o[4]; // water mole fraction per layer

    double LayerT(int layer, int q) const;
    double LayerS(int layer, int q) const; // saturation (cathode only)
};
} // namespace Nektar

#endif
