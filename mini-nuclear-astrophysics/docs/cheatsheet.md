# 核天体物理

> MIT 22.101 / Iliadis / Rolfs & Rodney

```python

K_B = 1.380649e-23

def pp_chain_energy_release():
    """4p -> He-4 + 2e+ + 2nu_e + 26.73 MeV"""
    return 26.73

def gamow_peak_energy(Z1, Z2, A_red, T9):
    """E0 = 0.122*(Z1^2*Z2^2*A_red*T9^2)^(1/3) [MeV]"""
    return 0.122*(Z1**2*Z2**2*A_red*T9**2)**(1.0/3.0)

def s_factor_from_cross_section(sigma, E, Z1, Z2):
    """S(E) = sigma*E*exp(2*pi*eta)"""
    eta = 0.1575*Z1*Z2/np.sqrt(E)
    return sigma*E*np.exp(2.0*np.pi*eta)

def astrophysical_reaction_rate(N_A, sigma_v, T):
    """<sigma*v> ~ (8/(pi*mu))^(1/2)*(k_B*T)^(-3/2)*integral S(E)*exp(-E/kT-2*pi*eta) dE"""
    return sigma_v

def beta_stability_line(A):
    """Z_beta = A/(2 + 0.015*A^(2/3))"""
    return A/(2.0 + 0.015*A**(2.0/3.0))

def r_process_path(S_n_MeV=2.0):
    """Neutron capture until S_n ~ 2 MeV"""
    return S_n_MeV

def solar_neutrino_fluxes():
    """pp, pep, hep, Be7, B8, CNO neutrinos"""
    return {'pp':6.1e10, 'pep':1.4e8, 'hep':7.9e3, 'Be7':4.9e9, 'B8':5.2e6}

def nucleosynthesis_iron_peak():
    """Fe-56 at peak of binding energy per nucleon curve."""
    return 56.0

```
