# 核反应

> MIT 22.101 / Krane Ch.11-12

```python

def Q_value(M_a, M_A, M_b, M_B):
    """Q = (M_a+M_A-M_b-M_B)*c^2 [MeV]"""
    return (M_a+M_A-M_b-M_B)*931.494

def threshold_energy_lab(Q, m_a, m_A):
    """E_th = -Q*(m_a+m_A)/m_A"""
    return -Q*(m_a+m_A)/m_A

def rutherford_cross_section(Z1, Z2, E_MeV, theta):
    """d_sigma/d_Omega (classical) [mb/sr]"""
    e = 1.602176634e-19; eps0 = 8.8541878128e-12
    E_J = E_MeV*1e6*e
    pref = (Z1*Z2*e**2/(16.0*np.pi*eps0*E_J))**2
    return pref/np.sin(theta/2.0)**4 * 1e31

def geometric_cross_section(R):
    """sigma_geo = pi*R^2"""
    return np.pi*R**2

def breit_wigner_resonance(E, E_R, Gamma, Gamma_a, Gamma_b):
    """sigma ~ Gamma_a*Gamma_b/((E-E_R)^2+Gamma^2/4)"""
    return Gamma_a*Gamma_b/((E-E_R)**2 + Gamma**2/4.0)

def optical_model_transmission(T_l, l, k, R):
    """Simplified transmission coefficient."""
    return 1.0/(1.0+np.exp((l - k*R)/0.5))

def hauser_feshbach(sigma_CN, T_a, T_b, sum_T):
    """sigma_ab = sigma_CN * T_a*T_b / sum(T_c)"""
    return sigma_CN*T_a*T_b/sum_T

def direct_reaction_spectroscopic_factor(sigma_exp, sigma_DWBA):
    """S = sigma_exp/sigma_DWBA"""
    return sigma_exp/sigma_DWBA

def coulomb_excitation_probability(Z1, Z2, A, E_MeV, B_E2):
    """P_E2 ~ Z1^2*B(E2)/E^2"""
    return Z1**2*B_E2/E_MeV**2

```
