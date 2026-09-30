///////////////////////////////////////////////////////////////////////////////
//
// File: GasProps.h
//
// Dependency-free thermodynamic and transport properties of the four
// gases of the section-slice PEMFC model (O2, N2, H2, H2O vapor) and
// the mixture rules of the reference implementation (groups var15 and
// var16 of the ground-truth .mph: per-species k(T), Cp(T), mu(T), H(T),
// S(T) at the layer temperature, Wilke mixing for the conductivity,
// mass-weighted Cp over the mixture molar mass).
//
// Cp, H and S: NIST Shomate polynomials (NIST Chemistry WebBook).
// H(T) is the absolute enthalpy (formation enthalpy at 298.15 K plus
// the sensible part), so reaction enthalpies follow by difference.
// mu and k: power laws anchored at 353.15 K on NIST/CRC data, adequate
// for the few-kelvin excursions of the cell (the solid phases carry the
// conduction wherever the design is not fully open).
//
// Also: water saturation pressure (Buck 1981) and the membrane water
// content isotherm (Springer 1991 at 303 K, Hinatsu 1994 at 353 K,
// interpolated in T), used by the phase-change and membrane-water
// closures of stage 3. The reference uses COMSOL built-in functions
// for the last two; their exact forms are to be confirmed.
//
// Part of the nektar++_fuel_cells project (EPUSP / RCGI / BUGA-LAB).
//
///////////////////////////////////////////////////////////////////////////////

#ifndef NEKTAR_SOLVERS_PEMFCSOLVER_KINETICS_GASPROPS_H
#define NEKTAR_SOLVERS_PEMFCSOLVER_KINETICS_GASPROPS_H

#include <algorithm>
#include <cmath>

namespace Nektar
{
namespace PEMFC
{

struct Shomate
{
    double A, B, C, D, E, F, G;
    // Cp [J/mol/K]
    double Cp(double T) const
    {
        const double t = T / 1000.0;
        return A + B * t + C * t * t + D * t * t * t + E / (t * t);
    }
    // absolute enthalpy [J/mol] (formation at 298.15 K included)
    double H(double T) const
    {
        const double t = T / 1000.0;
        return 1000.0 * (A * t + B * t * t / 2.0 + C * t * t * t / 3.0 +
                         D * t * t * t * t / 4.0 - E / t + F);
    }
    // absolute entropy [J/mol/K]
    double S(double T) const
    {
        const double t = T / 1000.0;
        return A * std::log(t) + B * t + C * t * t / 2.0 + D * t * t * t / 3.0 -
               E / (2.0 * t * t) + G;
    }
};

class GasProps
{
public:
    enum Species
    {
        eO2 = 0,
        eN2,
        eH2,
        eH2O,
        eNumSpecies
    };

    // Molar masses [kg/mol] (ground-truth values).
    static double M(int sp)
    {
        static const double m[eNumSpecies] = {0.032, 0.028, 0.002, 0.018};
        return m[sp];
    }
    static constexpr double kR = 8.3144;

    // NIST Shomate coefficients: O2 (100-700 K), N2 (100-500 K),
    // H2 (298-1000 K), H2O gas (500-1700 K set, extrapolated to the
    // cell temperature: Cp 33.9 J/mol/K at 353 K, within 0.3% of the
    // tabulated value).
    static const Shomate &Coef(int sp)
    {
        static const Shomate c[eNumSpecies] = {
            {31.32234, -20.23531, 57.86644, -36.50624, -0.007374, -8.903471,
             246.7945},
            {28.98641, 1.853978, -9.647459, 16.63537, 0.000117, -8.671914,
             226.4168},
            {33.066178, -11.363417, 11.432816, -2.772874, -0.158558, -9.980797,
             172.707974},
            {30.09200, 6.832514, 6.793435, -2.534480, 0.082139, -250.8810,
             223.3967}};
        return c[sp];
    }

    static double CpMolar(int sp, double T)
    {
        return Coef(sp).Cp(T);
    }
    static double HMolar(int sp, double T)
    {
        return Coef(sp).H(T);
    }
    static double SMolar(int sp, double T)
    {
        return Coef(sp).S(T);
    }

    // Dynamic viscosity [Pa s]: mu = mu353 (T/353.15)^0.7.
    static double Mu(int sp, double T)
    {
        static const double mu353[eNumSpecies] = {2.33e-5, 2.01e-5, 1.00e-5,
                                                  1.17e-5};
        return mu353[sp] * std::pow(T / 353.15, 0.7);
    }
    // Thermal conductivity [W/m/K]: k = k353 (T/353.15)^0.8.
    static double K(int sp, double T)
    {
        static const double k353[eNumSpecies] = {0.0306, 0.0295, 0.205, 0.0232};
        return k353[sp] * std::pow(T / 353.15, 0.8);
    }

    // Wilke mixture conductivity from mole fractions x[], temperature
    // T, over the species listed in sp[] (n of them). Reference form
    // (var15): k = sum_i x_i k_i / (sum_j x_j phi_ij), with
    // phi_ij = (1 + M_i/M_j)^-1/2 / sqrt(8) (1 + sqrt(mu_i/mu_j)
    // (M_j/M_i)^1/4)^2 and phi_ii = 1.
    static double KMix(const int *sp, const double *x, int n, double T)
    {
        double mu[4], k[4];
        for (int i = 0; i < n; ++i)
        {
            mu[i] = Mu(sp[i], T);
            k[i]  = K(sp[i], T);
        }
        double kmix = 0.0;
        for (int i = 0; i < n; ++i)
        {
            double den = 0.0;
            for (int j = 0; j < n; ++j)
            {
                if (i == j)
                {
                    den += x[j];
                    continue;
                }
                const double Mi = M(sp[i]), Mj = M(sp[j]);
                const double a =
                    1.0 + std::sqrt(mu[i] / mu[j]) * std::pow(Mj / Mi, 0.25);
                const double phi =
                    a * a / (std::sqrt(8.0) * std::sqrt(1.0 + Mi / Mj));
                den += x[j] * phi;
            }
            kmix += x[i] * k[i] / std::max(den, 1.0e-12);
        }
        return kmix;
    }

    // Reference mixture Cp [J/kg/K]: (sum_i w_i Cp_i^molar) / M_mix,
    // with M_mix = 1 / sum_i (w_i / M_i).
    static double CpMix(const int *sp, const double *w, int n, double T)
    {
        double num = 0.0, inv = 0.0;
        for (int i = 0; i < n; ++i)
        {
            num += w[i] * CpMolar(sp[i], T);
            inv += w[i] / M(sp[i]);
        }
        return num * std::max(inv, 1.0e-12);
    }

    // Graphite (bipolar plate) conductivity [W/m/K], reference fit.
    static double KSolid(double T)
    {
        return 179.2247 - 0.1673652 * T + 6.21926e-5 * T * T;
    }

    // Water saturation pressure [Pa], Buck (1981) over liquid water.
    static double Psat(double T)
    {
        const double tc = T - 273.15;
        return 611.21 * std::exp((18.678 - tc / 234.5) * (tc / (257.14 + tc)));
    }

    // Membrane water content isotherm lambda(T, a): Springer et al.
    // (1991) at 303 K and Hinatsu et al. (1994) at 353 K, linear in T
    // between them, with the usual linear extension above a = 1
    // (lambda(1) + 1.4 (a - 1), capped at a = 3).
    // d lambda / d a of the isotherm above (one-sided difference,
    // used to linearize the membrane water sources).
    static double LambdaEqDeriv(double T, double a)
    {
        const double da = 1.0e-4;
        return (LambdaEq(T, a + da) - LambdaEq(T, std::max(a - da, 0.0))) /
               (a + da - std::max(a - da, 0.0));
    }

    static double LambdaEq(double T, double a)
    {
        a               = std::max(a, 0.0);
        const double ac = std::min(a, 1.0);
        const double l30 =
            0.043 + 17.81 * ac - 39.85 * ac * ac + 36.0 * ac * ac * ac;
        const double l80 =
            0.3 + 10.8 * ac - 16.0 * ac * ac + 14.1 * ac * ac * ac;
        const double f = std::min(std::max((T - 303.15) / 50.0, 0.0), 1.0);
        double lam     = (1.0 - f) * l30 + f * l80;
        if (a > 1.0)
        {
            lam += 1.4 * (std::min(a, 3.0) - 1.0);
        }
        return lam;
    }
};

} // namespace PEMFC
} // namespace Nektar

#endif
