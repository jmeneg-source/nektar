///////////////////////////////////////////////////////////////////////////////
//
// File: PEMFCMultilayer.cpp
//
// See PEMFCMultilayer.h. Part of the nektar++_fuel_cells project
// (EPUSP / RCGI / BUGA-LAB).
//
///////////////////////////////////////////////////////////////////////////////

#include <PEMFCSolver/EquationSystems/PEMFCMultilayer.h>
#include <algorithm>

#ifdef PEMFC_CONTFIELD2D
#include <MultiRegions/ContField2D.h>
typedef Nektar::MultiRegions::ContField2D PemfcContField;
typedef Nektar::MultiRegions::ContField2DSharedPtr PemfcContFieldSharedPtr;
#else
#include <MultiRegions/ContField.h>
typedef Nektar::MultiRegions::ContField PemfcContField;
typedef Nektar::MultiRegions::ContFieldSharedPtr PemfcContFieldSharedPtr;
#endif

namespace Nektar
{
std::string PEMFCMultilayer::className =
    SolverUtils::GetEquationSystemFactory().RegisterCreatorFunction(
        "PEMFCMultilayer", PEMFCMultilayer::create);

namespace
{
// Layer of each field: 0=cc, 1=cg, 2=ac, 3=ag.
const int kLayerOf[PEMFCMultilayer::eNumFieldsS] = {0, 0, 1, 1, 2, 2, 3,
                                                    3, 0, 1, 2, 3, 0, 1};
const char *kLayerFn[4] = {"Velocity_cc", "Velocity_cg", "Velocity_ac",
                           "Velocity_ag"};
const double kF         = 96485.3;
const double kRg        = 8.3144;
typedef Nektar::PEMFC::GasProps GP;

// Ye and Nguyen (2007) capillary pressure derivative dp_c/ds [Pa]
// (reference group var21): always negative.
double DpDs(double s)
{
    const double a1 = -44.9, a2 = -22.2, c1 = 0.321, d1 = -2.09;
    return d1 * (-a1 * std::exp(-a1 * (s - c1)) - a2 * std::exp(a2 * (s - c1)));
}
} // namespace

PEMFCMultilayer::PEMFCMultilayer(
    const LibUtilities::SessionReaderSharedPtr &pSession,
    const SpatialDomains::MeshGraphSharedPtr &pGraph)
    : EquationSystem(pSession, pGraph)
{
}

PEMFCMultilayer::~PEMFCMultilayer()
{
}

void PEMFCMultilayer::v_InitObject(bool DeclareFields)
{
    EquationSystem::v_InitObject(DeclareFields);

    const int nvar = (int)m_fields.size();
    ASSERTL0(nvar == (int)eNumFields || nvar == (int)eNumFieldsT ||
                 nvar == (int)eNumFieldsS,
             "PEMFCMultilayer expects 8 (stage 1), 12 (stage 2) or 14 "
             "(stage 3) variables.");
    const char *names[eNumFieldsS] = {"wO2_cc", "wH2O_cc", "wO2_cg", "wH2O_cg",
                                      "wH2_ac", "wH2O_ac", "wH2_ag", "wH2O_ag",
                                      "Tcc",    "Tcg",     "Tac",    "Tag",
                                      "scc",    "scg"};
    for (int f = 0; f < nvar; ++f)
    {
        ASSERTL0(m_session->GetVariable(f) == names[f],
                 "PEMFCMultilayer: variable order/name mismatch.");
    }
    m_energy = (nvar >= (int)eNumFieldsT);
    m_water  = (nvar == (int)eNumFieldsS);

    // Geometry and gas properties (ground-truth defaults).
    m_session->LoadParameter("Hch", m_Hch, 1.0e-3);
    m_session->LoadParameter("Hgdl", m_Hgdl, 380.0e-6);
    m_session->LoadParameter("PressIn", m_pAbs, 2.01e5);
    m_session->LoadParameter("Tcell", m_T, 353.15);
    // Mixture densities (ideal gas at inlet composition; constant
    // in B1). Cathode humid air at 2 atm, anode humid H2.
    m_session->LoadParameter("RhoCath", m_rhoC, 1.95);
    m_session->LoadParameter("RhoAn", m_rhoA, 0.40);
    m_session->LoadParameter("DO2H2O", m_DO2H2O, 1.78e-5);
    m_session->LoadParameter("DO2N2", m_DO2N2, 1.40e-5);
    m_session->LoadParameter("DN2H2O", m_DN2H2O, 1.75e-5);
    m_session->LoadParameter("DH2H2O", m_DH2H2O, 1.78e-5);
    m_session->LoadParameter("EpsGdl", m_epsGdl, 0.4);

    // Kinetics parameter overrides.
    m_session->LoadParameter("Ecell", m_kin.m_Ecell, 0.8);
    m_session->LoadParameter("Tcell", m_kin.m_T, 353.15);
    m_session->LoadParameter("I0c", m_kin.m_i0c, 1.0e4);
    m_session->LoadParameter("I0a", m_kin.m_i0a, 2.0e8);
    m_session->LoadParameter("AlphaBV", m_kin.m_alpha, 0.5);
    m_session->LoadParameter("EeqRefC", m_kin.m_EeqRefC, 1.19);
    m_session->LoadParameter("EeqRefA", m_kin.m_EeqRefA, 0.0);
    m_kin.m_Hch  = m_Hch;
    m_kin.m_Hgdl = m_Hgdl;

    int iters;
    m_session->LoadParameter("PicardIters", iters, 20);
    m_picardIters = iters;
    m_session->LoadParameter("PicardTol", m_picardTol, 1.0e-7);
    m_session->LoadParameter("PicardRelax", m_picardRelax, 0.7);

    const int nq = GetNpoints();

    // Frozen per-layer velocities (default: quiescent).
    m_vel = Array<OneD, Array<OneD, Array<OneD, NekDouble>>>(4);
    for (int l = 0; l < 4; ++l)
    {
        m_vel[l] = Array<OneD, Array<OneD, NekDouble>>(m_spacedim);
        for (int d = 0; d < m_spacedim; ++d)
        {
            m_vel[l][d] = Array<OneD, NekDouble>(nq, 0.0);
        }
        if (m_session->DefinesFunction(kLayerFn[l]))
        {
            std::vector<std::string> v;
            v.push_back("Vx");
            v.push_back("Vy");
            v.resize(m_spacedim);
            GetFunction(kLayerFn[l])->Evaluate(v, m_vel[l]);
        }
    }

    // Design masks (default fully open).
    m_designC = Array<OneD, NekDouble>(nq, 1.0);
    m_designA = Array<OneD, NekDouble>(nq, 1.0);
    if (m_session->DefinesFunction("DesignCathode"))
    {
        GetFunction("DesignCathode")
            ->Evaluate(m_session->GetVariable(0), m_designC);
    }
    if (m_session->DefinesFunction("DesignAnode"))
    {
        GetFunction("DesignAnode")
            ->Evaluate(m_session->GetVariable(4), m_designA);
    }

    // v12.3 clamp: file-based design masks over/undershoot [0, 1]
    // after projection; clamp pointwise.
    for (int iq = 0; iq < nq; ++iq)
    {
        m_designC[iq] = std::min(1.0, std::max(0.0, m_designC[iq]));
        m_designA[iq] = std::min(1.0, std::max(0.0, m_designA[iq]));
    }

    m_iloc  = Array<OneD, NekDouble>(nq, 0.0);
    m_etaC  = Array<OneD, NekDouble>(nq, -0.3);
    m_etaAn = Array<OneD, NekDouble>(nq, 0.0);

    m_session->LoadParameter("ReactantRamp", m_reactRamp, 0.0);

    // ---- stage 2 parameters (reference values) --------------------
    if (m_energy)
    {
        m_session->LoadParameter("HeatSources", m_heatSources, 1);
        m_session->LoadParameter("Tin", m_Tin, 353.15);
        m_session->LoadParameter("Tref", m_Tref, 298.0);
        m_session->LoadParameter("Hconv", m_hconv, 10.0);
        m_session->LoadParameter("HconvWall", m_hwall, 10.0);
        m_session->LoadParameter("KtGdlTP", m_ktGdlTP, 1.7);
        m_session->LoadParameter("KtGdlIP", m_ktGdlIP, 21.0);
        m_session->LoadParameter("KtCl", m_ktCl, 1.0);
        m_session->LoadParameter("KtMem", m_ktMem, 0.95);
        m_session->LoadParameter("Hcl", m_Hcl, 15.0e-6);
        m_session->LoadParameter("Hm", m_Hm, 100.0e-6);
        m_session->LoadParameter("SigmaMem", m_sigmaMem, 9.825);
        m_session->LoadParameter("CpSolid", m_cpSolid, 475.0);
        m_session->LoadParameter("Hlatent", m_Hlat, 2.36e6);
        m_session->LoadParameter("HcoolPlate", m_hcool, 1000.0);
        m_session->LoadParameter("Tcool", m_Tcool, m_Tin);
        m_session->LoadParameter("RibContact", m_ribContact, 1);
        if (m_heatSources == 0)
        {
            m_hwall      = 0.0; // gate: no generation, no wall loss,
            m_hcool      = 0.0; // no thermostat, no rib contact
            m_ribContact = 0;
        }
        m_cFilm = 1.0 / (m_Hgdl / (2.0 * m_ktGdlTP) + 1.0 / m_hconv);
        m_cStack =
            1.0 / (m_Hm / m_ktMem + 2.0 * m_Hcl / m_ktCl + m_Hgdl / m_ktGdlTP);
        // Reference potentials: the session values hold at Tcell; the
        // Shomate evaluation supplies the temperature dependence.
        const double Tc = m_kin.m_T;
        const double dGc =
            (2.0 * GP::HMolar(GP::eH2O, Tc) - GP::HMolar(GP::eO2, Tc)) -
            Tc * (2.0 * GP::SMolar(GP::eH2O, Tc) - GP::SMolar(GP::eO2, Tc));
        const double dGa =
            GP::HMolar(GP::eH2, Tc) - Tc * GP::SMolar(GP::eH2, Tc);
        m_eeqOffC = m_kin.m_EeqRefC - (-dGc / (4.0 * kF) - 0.22);
        m_eeqOffA = m_kin.m_EeqRefA - (-dGa / (2.0 * kF) - 0.22);
        for (int l = 0; l < 4; ++l)
        {
            m_qgen[l]  = Array<OneD, NekDouble>(nq, 0.0);
            m_cpEff[l] = Array<OneD, NekDouble>(nq, 0.0);
            m_keff[l]  = Array<OneD, NekDouble>(nq, 0.0);
            m_xh2o[l]  = Array<OneD, NekDouble>(nq, 0.0);
        }
    }
    // ---- stage 3 parameters -----------------------------------------
    if (m_water)
    {
        m_session->LoadParameter("PhaseChange", m_phaseChange, 1);
        m_session->LoadParameter("WaterDrag", m_waterDrag, 1);
        m_session->LoadParameter("Kcond", m_Kcond, 1.0);
        m_session->LoadParameter("Kevap", m_Kevap, 5.0e-5);
        m_session->LoadParameter("DsCh", m_DsCh, 1.0e-3);
        m_session->LoadParameter("HsGdlCh", m_HsGdlCh, 6.5e-6);
        m_session->LoadParameter("RhoLiq", m_rhoLiq, 1000.0);
        m_session->LoadParameter("MuLiq", m_muLiq, 1.0e-3);
        m_session->LoadParameter("KappaGdl", m_kappaGdl, 2.36e-12);
        m_session->LoadParameter("MuFlowC", m_muFlowC, 2.05e-5);
        m_session->LoadParameter("RhoMem", m_rhoMem, 1980.0);
        m_session->LoadParameter("EWMem", m_EWMem, 1.1);
        m_session->LoadParameter("DregLiq", m_Dreg, 1.0e-6);
        for (int l = 0; l < 2; ++l)
        {
            m_sphase[l] = Array<OneD, NekDouble>(nq, 0.0);
            m_dP[l]     = Array<OneD, NekDouble>(nq, 0.0);
            m_pcA[l]    = Array<OneD, NekDouble>(nq, 0.0);
            m_xw[l]     = Array<OneD, NekDouble>(nq, 1.0);
        }
        m_ssat    = Array<OneD, NekDouble>(nq, 0.0);
        m_slambA  = Array<OneD, NekDouble>(nq, 0.0);
        m_slambC  = Array<OneD, NekDouble>(nq, 0.0);
        m_dslambA = Array<OneD, NekDouble>(nq, 0.0);
        m_lamMemb = Array<OneD, NekDouble>(nq, 0.0);
        m_dsGdl   = Array<OneD, NekDouble>(nq, 0.0);
    }
}

double PEMFCMultilayer::LayerT(int layer, int q) const
{
    return m_energy ? m_fields[eTcc + layer]->GetPhys()[q] : m_T;
}

double PEMFCMultilayer::LayerS(int layer, int q) const
{
    if (!m_water || layer > 1)
    {
        return 0.0;
    }
    return std::min(std::max(m_fields[eScc + layer]->GetPhys()[q], 0.0), 0.95);
}

void PEMFCMultilayer::v_DoInitialise(
    [[maybe_unused]] bool dumpInitialConditions)
{
    // Inlet compositions everywhere as the initial guess (or
    // session-provided InitialConditions).
    if (m_session->DefinesFunction("InitialConditions"))
    {
        GetFunction("InitialConditions")
            ->Evaluate(m_session->GetVariables(), m_fields);
        return;
    }
    NekDouble wO2in, wH2Ocin, wH2in, wH2Oain;
    m_session->LoadParameter("WO2In", wO2in, 0.23);
    m_session->LoadParameter("WH2OcIn", wH2Ocin, 0.0236);
    m_session->LoadParameter("WH2In", wH2in, 0.67);
    m_session->LoadParameter("WH2OaIn", wH2Oain, 0.33);
    const int nvar              = (int)m_fields.size();
    NekDouble init[eNumFieldsS] = {wO2in,   wH2Ocin, wO2in,   wH2Ocin, wH2in,
                                   wH2Oain, wH2in,   wH2Oain, 0,       0,
                                   0,       0,       0,       0};
    for (int f = eTcc; f < eNumFieldsT; ++f)
    {
        init[f] = m_energy ? m_Tin : 0.0;
    }
    for (int f = 0; f < nvar; ++f)
    {
        Vmath::Fill(GetNpoints(), init[f], m_fields[f]->UpdatePhys(), 1);
        m_fields[f]->FwdTrans(m_fields[f]->GetPhys(),
                              m_fields[f]->UpdateCoeffs());
    }
}

void PEMFCMultilayer::UpdateClosures()
{
    const int nq                               = GetNpoints();
    const Array<OneD, const NekDouble> &wO2g   = m_fields[eO2cg]->GetPhys();
    const Array<OneD, const NekDouble> &wH2Og  = m_fields[eH2Ocg]->GetPhys();
    const Array<OneD, const NekDouble> &wH2g   = m_fields[eH2ag]->GetPhys();
    const Array<OneD, const NekDouble> &wH2Oag = m_fields[eH2Oag]->GetPhys();

    for (int q = 0; q < nq; ++q)
    {
        // Cathode GDL mole fractions (N2 by closure).
        const double wo    = std::max(wO2g[q], 0.0);
        const double ww    = std::max(wH2Og[q], 0.0);
        const double wn    = std::max(1.0 - wo - ww, 1.0e-8);
        double xden        = wo / kMO2 + ww / kMH2O + wn / kMN2;
        const double xO2   = (wo / kMO2) / xden;
        const double xH2Oc = (ww / kMH2O) / xden;
        // Anode GDL mole fractions.
        const double wh  = std::max(wH2g[q], 0.0);
        const double wwa = std::max(wH2Oag[q], 0.0);
        const double wna = std::max(1.0 - wh - wwa, 1.0e-8);
        xden             = wh / kMH2 + wwa / kMH2O + wna / kMN2;
        const double xH2 = (wh / kMH2) / xden;

        double etaC = m_etaC[q], etaAn = m_etaAn[q];
        double il;
        if (!m_energy)
        {
            // Stage-1 path, unchanged (isothermal, dry).
            il = m_kin.Solve(xO2 * m_pAbs, xH2Oc * m_pAbs, xH2 * m_pAbs, etaC,
                             etaAn);
        }
        else
        {
            const double Tcg = LayerT(1, q), Tag = LayerT(3, q);
            const double sg = LayerS(1, q);
            const double dGc =
                (2.0 * GP::HMolar(GP::eH2O, Tcg) - GP::HMolar(GP::eO2, Tcg)) -
                Tcg * (2.0 * GP::SMolar(GP::eH2O, Tcg) -
                       GP::SMolar(GP::eO2, Tcg));
            const double dGa =
                GP::HMolar(GP::eH2, Tag) - Tag * GP::SMolar(GP::eH2, Tag);
            const double EeqRefC = -dGc / (4.0 * kF) - 0.22 + m_eeqOffC;
            const double EeqRefA = -dGa / (2.0 * kF) - 0.22 + m_eeqOffA;
            il = m_kin.Solve(xO2 * m_pAbs, xH2Oc * m_pAbs, xH2 * m_pAbs, Tcg,
                             Tag, 1.0 - sg, EeqRefC, EeqRefA, etaC, etaAn);
        }
        // v12.4 availability ramp (no-op when ReactantRamp = 0).
        double ramp = 1.0;
        if (m_reactRamp > 0.0)
        {
            ramp = std::min(1.0, wo / m_reactRamp) *
                   std::min(1.0, wh / m_reactRamp);
        }
        // v13: the kinetic solve can return a small negative current at
        // a starved point under the ramp; the cell draws no current
        // there.
        m_iloc[q]  = std::max(il * ramp, 0.0);
        m_etaC[q]  = etaC;
        m_etaAn[q] = etaAn;

        if (!m_energy)
        {
            continue;
        }

        // ---- stage 2: layer properties and heat sources -------------
        const double T[4] = {LayerT(0, q), LayerT(1, q), LayerT(2, q),
                             LayerT(3, q)};
        // layer compositions
        for (int l = 0; l < 4; ++l)
        {
            const bool cath = (l <= 1);
            const double w0 =
                std::max(m_fields[2 * l]->GetPhys()[q], 0.0); // O2 or H2
            const double w1 =
                std::max(m_fields[2 * l + 1]->GetPhys()[q], 0.0); // H2O
            const double w2 = std::max(1.0 - w0 - w1, 1.0e-8);    // N2
            int sp[3];
            sp[0]       = cath ? GP::eO2 : GP::eH2;
            sp[1]       = GP::eH2O;
            sp[2]       = GP::eN2;
            double w[3] = {w0, w1, w2};
            double x[3];
            double inv = 0.0;
            for (int i = 0; i < 3; ++i)
            {
                inv += w[i] / GP::M(sp[i]);
            }
            for (int i = 0; i < 3; ++i)
            {
                x[i] = (w[i] / GP::M(sp[i])) / inv;
            }
            m_xh2o[l][q]      = x[1];
            const double kmix = GP::KMix(sp, x, 3, T[l]);
            const double cpm  = GP::CpMix(sp, w, 3, T[l]);
            const double rhoL = cath ? m_rhoC : m_rhoA;
            if (l == 0 || l == 2)
            {
                const double D = (l == 0) ? m_designC[q] : m_designA[q];
                m_keff[l][q]   = D * kmix + (1.0 - D) * GP::KSolid(T[l]);
                m_cpEff[l][q]  = rhoL * (D * cpm + (1.0 - D) * m_cpSolid);
            }
            else
            {
                m_keff[l][q]  = m_epsGdl * kmix + (1.0 - m_epsGdl) * m_ktGdlIP;
                m_cpEff[l][q] = rhoL * cpm;
            }
        }
        // generation terms per unit plate area [W/m^2] (var17/27/28/29)
        const double i   = m_iloc[q];
        const double dVg = (m_Hgdl / m_kin.m_sigmaGdl) * i;
        const double dVc = (m_Hch / m_kin.m_sigmaCh) * i + dVg;
        const double dSc =
            2.0 * GP::SMolar(GP::eH2O, T[1]) - GP::SMolar(GP::eO2, T[1]);
        const double qJg = i * i * m_Hm / (2.0 * m_sigmaMem) + dVg * i;
        double qLatC = 0.0, qLatG = 0.0;
        if (m_water && m_phaseChange)
        {
            qLatC = m_Hlat * m_sphase[0][q];
            qLatG = m_Hlat * m_sphase[1][q];
        }
        if (m_heatSources)
        {
            m_qgen[0][q] = i * dVc + qLatC;
            m_qgen[1][q] = i * std::fabs(m_etaC[q]) +
                           i * T[1] * dSc / (4.0 * kF) + qJg + qLatG;
            m_qgen[2][q] = i * dVc;
            m_qgen[3][q] = i * std::fabs(m_etaAn[q]) + qJg;
        }

        if (!m_water)
        {
            continue;
        }

        // ---- stage 3: phase change and membrane water ---------------
        const double s0 = LayerS(0, q), s1 = LayerS(1, q);
        for (int l = 0; l < 2; ++l)
        {
            const double psat = GP::Psat(T[l]) + 1.0e-6;
            const double dP   = m_xh2o[l][q] * m_pAbs - psat;
            m_dP[l][q]        = dP;
            const double H    = (l == 0) ? m_Hch : m_Hgdl;
            const double eps  = (l == 0) ? 1.0 : m_epsGdl;
            const double s    = (l == 0) ? s0 : s1;
            const double ww =
                std::max(m_fields[2 * l + 1]->GetPhys()[q], 1.0e-8);
            m_xw[l][q] = m_xh2o[l][q] / ww;
            // volumetric rate = A * dP (condensation for dP > 0,
            // evaporation for dP <= 0), var9
            double A;
            if (dP > 0.0)
            {
                A = m_Kcond * m_xh2o[l][q] * eps * kMH2O / (kRg * T[l]) *
                    (1.0 - s);
            }
            else
            {
                A = m_Kevap * eps * m_rhoLiq * s;
            }
            m_pcA[l][q]    = m_phaseChange ? A : 0.0;
            m_sphase[l][q] = m_phaseChange ? H * A * dP : 0.0;
        }
        // channel <-> GDL liquid exchange (var22), positive into the GDL
        {
            const double dsg =
                -m_kappaGdl * std::pow(s1, 4) / m_muLiq * DpDs(s1);
            m_dsGdl[q] = dsg;
            const double dsgc =
                (dsg * m_Hgdl + m_DsCh * m_Hch) / (m_Hch + m_Hgdl);
            const double aux1 = (m_Hch + m_Hgdl) / 2.0 / dsgc + 1.0 / m_HsGdlCh;
            const double heff = (s1 - s0 > 0.0) ? m_Hgdl : m_Hch;
            const double havg = 0.5 * (m_Hch + m_Hgdl);
            m_ssat[q]         = m_phaseChange
                                    ? -havg * m_rhoLiq / heff / aux1 * (s1 - s0)
                                    : 0.0;
        }
        // membrane water (var11/var31)
        {
            const double aA = std::max(
                m_xh2o[3][q] * m_pAbs / (GP::Psat(T[3]) + 1.0e-6), 0.0);
            const double aC = std::max(
                m_xh2o[1][q] * m_pAbs / (GP::Psat(T[1]) + 1.0e-6) + 2.0 * s1,
                0.0);
            const double lA = std::max(GP::LambdaEq(T[3], aA), 0.0);
            const double lC = std::max(GP::LambdaEq(T[1], aC), 0.0);
            const double lm = 0.5 * (lA + lC);
            const double Tm = 0.5 * (T[1] + T[3]);
            const double d1 = 3.1e-7 * lm * (std::exp(0.28 * lm) - 1.0) *
                              std::exp(-2436.0 / Tm);
            const double d2 = 4.17e-8 * lm * (161.0 * std::exp(-lm) + 1.0) *
                              std::exp(-2436.0 / Tm);
            const double Dn = std::max(0.0, (lm < 3.0) ? d1 : d2);
            const double cD = (m_rhoMem / m_EWMem) * Dn / m_Hm * kMH2O;
            const double sm = cD * (lC - lA);
            const double se = (2.5 / 22.0 * lm) * kMH2O * i / (2.0 * kF);
            m_lamMemb[q]    = lm;
            m_slambA[q]     = m_waterDrag ? (sm - se) : 0.0;
            m_slambC[q]     = m_waterDrag ? (-sm + se) : 0.0;
            // slope of S_lamb_a in the anode GDL water vapor, through
            // the anode activity (always negative): S(w) ~ S + S' (w - w0)
            {
                const double psA = GP::Psat(T[3]) + 1.0e-6;
                const double wwa =
                    std::max(m_fields[eH2Oag]->GetPhys()[q], 1.0e-8);
                const double dadw = (m_xh2o[3][q] / wwa) * m_pAbs / psA;
                const double lAp  = GP::LambdaEqDeriv(T[3], aA) * dadw;
                m_dslambA[q]      = m_waterDrag
                                        ? -lAp * (cD + 0.5 * (2.5 / 22.0) * kMH2O *
                                                      i / (2.0 * kF))
                                        : 0.0;
            }
        }
    }
}

void PEMFCMultilayer::SolveFieldVar(
    int f, const Array<OneD, Array<OneD, NekDouble>> &vel,
    const Array<OneD, NekDouble> &diff, const Array<OneD, NekDouble> &kfld,
    const Array<OneD, NekDouble> &rhs)
{
    const int nq = GetNpoints();
    PemfcContFieldSharedPtr cf =
        std::dynamic_pointer_cast<PemfcContField>(m_fields[f]);
    ASSERTL0(cf, "PEMFCMultilayer requires continuous Galerkin fields.");

    // Reference reaction scale (PEMFCSteady convention: sink k > 0
    // enters as lambda = -kref with mass = k/kref).
    double kref = 0.0;
    for (int q = 0; q < nq; ++q)
    {
        kref += kfld[q];
    }
    kref /= nq;
    kref = std::max(kref, 1.0e-12);

    Array<OneD, NekDouble> mass(nq);
    for (int q = 0; q < nq; ++q)
    {
        mass[q] = kfld[q] / kref;
    }

    StdRegions::VarCoeffMap vc;
    vc[StdRegions::eVarCoeffVelX] = vel[0];
    vc[StdRegions::eVarCoeffVelY] = vel[1];
    vc[StdRegions::eVarCoeffD00]  = diff;
    vc[StdRegions::eVarCoeffD11]  = diff;
    vc[StdRegions::eVarCoeffMass] = mass;

    // Forcing sign: the solve assembles -IProduct(inarray), so the
    // equation satisfied is  U.grad w - div(D grad w) + k w = -inarray;
    // a POSITIVE physical source S therefore enters as inarray = -S.
    Array<OneD, NekDouble> rhsNeg(nq);
    Vmath::Smul(nq, -1.0, rhs, 1, rhsNeg, 1);
    StdRegions::ConstFactorMap adrFac;
    adrFac[StdRegions::eFactorLambda] = -kref;
    cf->LinearAdvectionDiffusionReactionSolve(
        rhsNeg, m_fields[f]->UpdateCoeffs(), adrFac, vc);
    m_fields[f]->BwdTrans(m_fields[f]->GetCoeffs(), m_fields[f]->UpdatePhys());
}

void PEMFCMultilayer::SolveField(int f, const Array<OneD, NekDouble> &kfld,
                                 const Array<OneD, NekDouble> &rhs)
{
    const int nq = GetNpoints();

    // Layer diffusivity: mixture-reduced, Bruggeman in the GDL.
    // B1 uses the inlet-composition constant per layer.
    const int layer   = kLayerOf[f];
    const bool gdl    = (layer == 1 || layer == 3);
    const double brug = gdl ? std::pow(m_epsGdl, 1.5) : 1.0;
    double D;
    if (layer <= 1) // cathode
    {
        // Dm at inlet composition (xO2 0.21, xH2O 0.038, xN2 rest).
        D = (f == eO2cc || f == eO2cg)
                ? (1.0 - 0.21) / (0.038 / m_DO2H2O + 0.752 / m_DO2N2)
                : (1.0 - 0.038) / (0.21 / m_DO2H2O + 0.752 / m_DN2H2O);
    }
    else // anode
    {
        D = m_DH2H2O;
    }
    D *= brug;

    Array<OneD, NekDouble> diff(nq, D);
    if (m_water && layer <= 1 && m_phaseChange)
    {
        // (1 - s)^2 blocking of the cathode gas diffusivities (var1).
        for (int q = 0; q < nq; ++q)
        {
            const double oms = 1.0 - LayerS(layer, q);
            diff[q]          = D * oms * oms;
        }
    }
    SolveFieldVar(f, m_vel[layer], diff, kfld, rhs);
}

void PEMFCMultilayer::SolveEnergy(
    const std::vector<Array<OneD, NekDouble>> &old)
{
    const int nq = GetNpoints();
    Array<OneD, NekDouble> kfld(nq), rhs(nq);
    Array<OneD, Array<OneD, NekDouble>> vel(2);
    vel[0]                    = Array<OneD, NekDouble>(nq);
    vel[1]                    = Array<OneD, NekDouble>(nq);
    const int partnerFilm[4]  = {eTcg, eTcc, eTag, eTac};
    const int partnerStack[4] = {-1, eTag, -1, eTcg};
    for (int l = 0; l < 4; ++l)
    {
        const int f                        = eTcc + l;
        const bool gdl                     = (l == 1 || l == 3);
        const double H                     = gdl ? m_Hgdl : m_Hch;
        const Array<OneD, NekDouble> &mask = (l <= 1) ? m_designC : m_designA;
        const Array<OneD, NekDouble> &Tf   = old[partnerFilm[l]];
        const double cribMax = m_ribContact ? 2.0 * m_ktGdlTP / m_Hgdl : 0.0;
        for (int q = 0; q < nq; ++q)
        {
            vel[0][q] = m_cpEff[l][q] * m_vel[l][0][q];
            vel[1][q] = m_cpEff[l][q] * m_vel[l][1][q];
            // film exchange (reference) plus rib contact conduction
            // (addition) with the partner layer
            const double cex = m_cFilm + cribMax * (1.0 - mask[q]);
            double k = cex, r = cex * Tf[q] + m_qgen[l][q];
            if (gdl)
            {
                k += m_cStack;
                r += m_cStack * old[partnerStack[l]][q];
            }
            else
            {
                const double hw = m_hwall * (1.0 - mask[q]) + m_hcool;
                k += hw;
                r += m_hwall * (1.0 - mask[q]) * m_Tref + m_hcool * m_Tcool;
            }
            kfld[q] = k / H;
            rhs[q]  = r / H;
        }
        SolveFieldVar(f, vel, m_keff[l], kfld, rhs);
    }
}

void PEMFCMultilayer::SolveWater(const std::vector<Array<OneD, NekDouble>> &old)
{
    if (!m_phaseChange)
    {
        return; // gate: the liquid fields keep their initial value (0)
    }
    const int nq = GetNpoints();
    Array<OneD, NekDouble> kfld(nq), rhs(nq), diff(nq);
    Array<OneD, Array<OneD, NekDouble>> vzero(2);
    vzero[0]          = Array<OneD, NekDouble>(nq, 0.0);
    vzero[1]          = Array<OneD, NekDouble>(nq, 0.0);
    const double havg = 0.5 * (m_Hch + m_Hgdl);
    for (int l = 0; l < 2; ++l)
    {
        const int f                         = eScc + l;
        const double H                      = (l == 0) ? m_Hch : m_Hgdl;
        const double eps                    = (l == 0) ? 1.0 : m_epsGdl;
        const Array<OneD, NekDouble> &sOld  = old[f];
        const Array<OneD, NekDouble> &sPart = old[eScc + 1 - l];
        for (int q = 0; q < nq; ++q)
        {
            double k = 0.0, r = 0.0; // [1/s], [1/s]
            if (m_phaseChange)
            {
                const double T  = LayerT(l, q);
                const double dP = m_dP[l][q];
                if (dP > 0.0)
                {
                    // condensation A (1 - s): source A, sink A s
                    const double A = m_Kcond * dP * m_xh2o[l][q] * eps * kMH2O /
                                     (kRg * T) / m_rhoLiq;
                    k += A;
                    r += A;
                }
                else
                {
                    k += -m_Kevap * dP * eps; // evaporation sink
                }
                // channel <-> GDL exchange, implicit in own s
                const double s0  = std::max(sOld[q], 0.0);
                const double s1  = std::max(sPart[q], 0.0);
                const double ds  = (l == 0) ? (s1 - s0) : (s0 - s1); // gdl - ch
                const double dsg = m_dsGdl[q];
                const double dsgc =
                    (dsg * m_Hgdl + m_DsCh * m_Hch) / (m_Hch + m_Hgdl);
                const double aux1 =
                    (m_Hch + m_Hgdl) / 2.0 / dsgc + 1.0 / m_HsGdlCh;
                const double heff = (ds > 0.0) ? m_Hgdl : m_Hch;
                const double cex  = havg / heff / aux1 / H; // [1/s]
                k += cex;
                r += cex * s1;
                if (l == 1)
                {
                    // product water into the GDL liquid; membrane water
                    // likewise, a removal made proportional to s
                    r += 2.0 * (kMH2O / 4.0) / kF * m_iloc[q] / (H * m_rhoLiq);
                    const double sl = m_slambC[q] / (H * m_rhoLiq);
                    if (sl < 0.0)
                    {
                        k += -sl / std::max(sOld[q], 1.0e-4);
                    }
                    else
                    {
                        r += sl;
                    }
                }
            }
            kfld[q] = k;
            rhs[q]  = r;
            diff[q] = (l == 0) ? m_DsCh : (m_dsGdl[q] + m_Dreg / m_rhoLiq);
        }
        if (l == 0)
        {
            SolveFieldVar(f, m_vel[0], diff, kfld,
                          rhs); // slip: liquid with the gas
        }
        else
        {
            SolveFieldVar(f, vzero, diff, kfld, rhs);
        }
    }
}

void PEMFCMultilayer::v_DoSolve()
{
    const int nq   = GetNpoints();
    const int nvar = (int)m_fields.size();
    const double F = kF;

    // Inter-layer diffusive-exchange coefficients [1/s], from the
    // ground-truth Ndiff closure with layer-thickness averaging:
    //   flux = -Dm_eff * 2 * (rho_ch w_ch - rho_gdl w_gdl)/(Hch+Hgdl)
    //   volumetric in the channel: /Hch; in the GDL: /Hgdl.
    // With B1 constant layer densities the exchange is linear.
    const double Hsum = m_Hch + m_Hgdl;

    // Mixture-reduced effective diffusivities (inlet composition),
    // thickness-averaged ch/gdl as in the ground truth.
    const double brug    = std::pow(m_epsGdl, 1.5);
    const double DmO2ch  = (1.0 - 0.21) / (0.038 / m_DO2H2O + 0.752 / m_DO2N2);
    const double DmH2Och = (1.0 - 0.038) / (0.21 / m_DO2H2O + 0.752 / m_DN2H2O);
    const double DmO2eff = (m_Hch * DmO2ch + m_Hgdl * DmO2ch * brug) / Hsum;
    const double DmH2Oeff = (m_Hch * DmH2Och + m_Hgdl * DmH2Och * brug) / Hsum;
    const double DmH2eff = (m_Hch * m_DH2H2O + m_Hgdl * m_DH2H2O * brug) / Hsum;

    // C-coefficients: mass-flux prefactor 2*Dm_eff/Hsum [m/s].
    const double CO2  = 2.0 * DmO2eff / Hsum;
    const double CH2O = 2.0 * DmH2Oeff / Hsum;
    const double CH2  = 2.0 * DmH2eff / Hsum;

    // Product water goes to the liquid phase when the phase-change
    // closure is active (reference Fliq_gdl_c), to the vapor otherwise.
    const bool prodToLiquid = (m_water && m_phaseChange);

    Array<OneD, NekDouble> kfld(nq), rhs(nq);
    std::vector<Array<OneD, NekDouble>> wold(nvar);
    for (int f = 0; f < nvar; ++f)
    {
        wold[f] = Array<OneD, NekDouble>(nq);
    }

    for (int it = 0; it < m_picardIters; ++it)
    {
        for (int f = 0; f < nvar; ++f)
        {
            Vmath::Vcopy(nq, m_fields[f]->GetPhys(), 1, wold[f], 1);
        }
        UpdateClosures();

        for (int f = 0; f < eNumFields; ++f)
        {
            const int layer                    = kLayerOf[f];
            const bool cath                    = (layer <= 1);
            const bool gdl                     = (layer == 1 || layer == 3);
            const double H                     = gdl ? m_Hgdl : m_Hch;
            const double rhoL                  = cath ? m_rhoC : m_rhoA;
            const Array<OneD, NekDouble> &mask = cath ? m_designC : m_designA;

            // Exchange partner field and species C-coefficient.
            int fo; // partner index (other layer)
            double C;
            switch (f)
            {
                case eO2cc:
                    fo = eO2cg;
                    C  = CO2;
                    break;
                case eH2Occ:
                    fo = eH2Ocg;
                    C  = CH2O;
                    break;
                case eO2cg:
                    fo = eO2cc;
                    C  = CO2;
                    break;
                case eH2Ocg:
                    fo = eH2Occ;
                    C  = CH2O;
                    break;
                case eH2ac:
                    fo = eH2ag;
                    C  = CH2;
                    break;
                case eH2Oac:
                    fo = eH2Oag;
                    C  = CH2O;
                    break;
                case eH2ag:
                    fo = eH2ac;
                    C  = CH2;
                    break;
                default:
                    fo = eH2Oac;
                    C  = CH2O;
                    break; // eH2Oag
            }
            const Array<OneD, const NekDouble> &wpart = m_fields[fo]->GetPhys();

            for (int q = 0; q < nq; ++q)
            {
                // Diagonal sink and lagged partner source, per unit
                // layer volume, divided by the layer density.
                const double cex = mask[q] * C / H; // [1/s]
                kfld[q]          = cex;
                rhs[q]           = cex * wpart[q]; // rho cancels

                // Reaction fluxes in the GDL layers (per-area iloc
                // spread over the GDL thickness).
                if (gdl)
                {
                    const double ivol = m_iloc[q] / (m_Hgdl * rhoL * F);
                    if (f == eO2cg)
                    {
                        // consumption: secant-implicit
                        const double w = std::max(wold[f][q], 1.0e-6);
                        kfld[q] += (kMO2 / 4.0) * ivol / w;
                    }
                    else if (f == eH2ag)
                    {
                        const double w = std::max(wold[f][q], 1.0e-6);
                        kfld[q] += (kMH2 / 2.0) * ivol / w;
                    }
                    else if (f == eH2Ocg && !prodToLiquid)
                    {
                        // production: explicit source
                        rhs[q] += 2.0 * (kMH2O / 4.0) * ivol;
                    }
                }
                // Stage-3 water sources on the vapor fields [1/s].
                if (m_water)
                {
                    if (f == eH2Occ || f == eH2Ocg)
                    {
                        // phase change A (x p - psat), implicit in w
                        // through x = (x/w) w: sink A p (x/w) / rho,
                        // source A psat / rho (both branches)
                        const double A  = m_pcA[layer][q];
                        const double xw = m_xw[layer][q];
                        const double ps =
                            m_xh2o[layer][q] * m_pAbs - m_dP[layer][q];
                        kfld[q] += A * m_pAbs * xw / rhoL;
                        rhs[q] += A * ps / rhoL;
                    }
                    else if (f == eH2Oag)
                    {
                        // membrane water to the anode vapor, linearized
                        // in the local vapor: S(w) = S0 + S' (w - w0),
                        // S' < 0, so the slope is an implicit sink
                        const double s0 = m_slambA[q] / (H * rhoL);
                        const double sp = m_dslambA[q] / (H * rhoL);
                        const double w0 = wold[f][q];
                        kfld[q] += -sp;
                        rhs[q] += s0 - sp * w0;
                    }
                }
            }
            SolveField(f, kfld, rhs);
        }
        if (m_energy)
        {
            SolveEnergy(wold);
        }
        if (m_water)
        {
            SolveWater(wold);
        }

        // Relaxation + convergence.
        double dmax = 0.0, dmaxT = 0.0, dmaxS = 0.0;
        for (int f = 0; f < nvar; ++f)
        {
            Array<OneD, NekDouble> w = m_fields[f]->UpdatePhys();
            for (int q = 0; q < nq; ++q)
            {
                double upd =
                    m_picardRelax * w[q] + (1.0 - m_picardRelax) * wold[f][q];
                if (f >= eScc)
                {
                    upd = std::min(std::max(upd, 0.0), 0.95);
                }
                const double d = std::fabs(upd - wold[f][q]);
                if (f < eNumFields)
                {
                    dmax = std::max(dmax, d);
                }
                else if (f < eNumFieldsT)
                {
                    dmaxT = std::max(dmaxT, d);
                }
                else
                {
                    dmaxS = std::max(dmaxS, d);
                }
                w[q] = upd;
            }
        }

        if (m_session->GetComm()->GetRank() == 0)
        {
            std::cout << "Picard iter " << it << ": max dw = " << dmax
                      << ", max iloc = " << Vmath::Vmax(nq, m_iloc, 1);
            if (m_energy)
            {
                std::cout << ", max dT = " << dmaxT << ", T range "
                          << Vmath::Vmin(nq, m_fields[eTcg]->GetPhys(), 1)
                          << " "
                          << Vmath::Vmax(nq, m_fields[eTcg]->GetPhys(), 1);
            }
            if (m_water)
            {
                std::cout << ", max ds = " << dmaxS << ", max s_gdl = "
                          << Vmath::Vmax(nq, m_fields[eScg]->GetPhys(), 1);
            }
            std::cout << std::endl;
        }

        // The varcoeff maps change every iteration, so every solve
        // builds a NEW cached global matrix (8 dense factorizations
        // per iteration). Clear the manager each iteration or the
        // run exhausts memory (observed OOM at P6 after 16 iters).
        m_fields[0]->ClearGlobalLinSysManager();

        if (dmax < m_picardTol && dmaxT < 1.0e3 * m_picardTol &&
            dmaxS < m_picardTol)
        {
            break;
        }
    }

    UpdateClosures();
    for (int f = 0; f < nvar; ++f)
    {
        m_fields[f]->FwdTrans(m_fields[f]->GetPhys(),
                              m_fields[f]->UpdateCoeffs());
        m_fields[f]->SetPhysState(true);
    }
}

void PEMFCMultilayer::v_GenerateSummary(SolverUtils::SummaryList &s)
{
    SolverUtils::AddSummaryItem(
        s, "EquationType",
        m_water ? "PEMFCMultilayer (stage 3: species + energy + water)"
                : (m_energy ? "PEMFCMultilayer (stage 2: species + energy)"
                            : "PEMFCMultilayer (B1 skeleton)"));
    SolverUtils::AddSummaryItem(s, "Ecell", m_kin.m_Ecell);
    SolverUtils::AddSummaryItem(s, "PicardIters", m_picardIters);
    SolverUtils::AddSummaryItem(s, "ReactantRamp", m_reactRamp);
    if (m_energy)
    {
        SolverUtils::AddSummaryItem(s, "HeatSources", m_heatSources);
        SolverUtils::AddSummaryItem(s, "HcoolPlate", m_hcool);
        SolverUtils::AddSummaryItem(s, "RibContact", m_ribContact);
        SolverUtils::AddSummaryItem(s, "EeqRef offsets (C, A)",
                                    std::to_string(m_eeqOffC) + ", " +
                                        std::to_string(m_eeqOffA));
    }
    if (m_water)
    {
        SolverUtils::AddSummaryItem(s, "PhaseChange", m_phaseChange);
        SolverUtils::AddSummaryItem(s, "WaterDrag", m_waterDrag);
    }
}

void PEMFCMultilayer::v_ExtraFldOutput(
    std::vector<Array<OneD, NekDouble>> &fieldcoeffs,
    std::vector<std::string> &variables)
{
    std::vector<std::string> names               = {"iloc", "etaC", "etaAn"};
    std::vector<Array<OneD, NekDouble> *> arrays = {&m_iloc, &m_etaC, &m_etaAn};
    if (m_energy)
    {
        names.push_back("qgenCg");
        arrays.push_back(&m_qgen[1]);
    }
    if (m_water)
    {
        names.push_back("lamMemb");
        arrays.push_back(&m_lamMemb);
        names.push_back("sphaseCg");
        arrays.push_back(&m_sphase[1]);
    }
    for (size_t i = 0; i < names.size(); ++i)
    {
        Array<OneD, NekDouble> coeffs(m_fields[0]->GetNcoeffs());
        m_fields[0]->FwdTransLocalElmt(*arrays[i], coeffs);
        variables.push_back(names[i]);
        fieldcoeffs.push_back(coeffs);
    }
}
} // namespace Nektar
