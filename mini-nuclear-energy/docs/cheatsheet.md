# 核能工程

> MIT 22.101 / Todreas & Kazimi

```python

N_A = 6.02214076e23

def fission_energy_per_fission():
    """~200 MeV = 3.2e-11 J per U-235 fission"""
    return 200.0

def reactor_power(N_fissions_per_s):
    """P = N_fiss * 200 MeV * 1.602e-13 [W]"""
    return N_fissions_per_s*200.0*1.602e-13

def burnup(P_MW, m_HM_kg, t_days):
    """Burnup = P*t/m [MWd/kg]"""
    return P_MW*t_days/m_HM_kg

def fuel_depletion(N0, sigma_a, phi, t):
    """N(t) = N0*exp(-sigma_a*phi*t)"""
    return N0*np.exp(-sigma_a*phi*t)

def xenon_equilibrium_conc(gamma_I, gamma_Xe, Sigma_f, phi, lam_Xe=2.1e-5, sigma_a_Xe=2.65e-18):
    """N_Xe(inf) = (gamma_I+gamma_Xe)*Sigma_f*phi/(lam_Xe+sigma_a_Xe*phi)"""
    return (gamma_I+gamma_Xe)*Sigma_f*phi/(lam_Xe+sigma_a_Xe*phi)

def temperature_feedback_doppler(alpha_D):
    """alpha_D = d(rho)/dT < 0"""
    return alpha_D

def decay_heat_ans_standard(t):
    """P(t)/P0 = 0.066*(t^(-0.2) - (t_0+t)^(-0.2))"""
    return 0.066*(t**(-0.2) - (1e7+t)**(-0.2))

def moderator_temperature_coefficient(rho, T_m):
    return -1.0e-5

def void_coefficient_calculator(rho, void_fraction):
    return -1.0e-4*void_fraction

```
