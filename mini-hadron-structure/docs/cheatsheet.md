# 强子结构

> MIT 22.101 / Thomas & Weise

```python

HBAR_C = 0.1973269804

def yukawa_potential(r_fm, g, m_MeV):
    """V(r) = (g^2/(4*pi))*exp(-m*r)/r"""
    return g**2/(4.0*np.pi)*np.exp(-m_MeV*r_fm/HBAR_C)/np.maximum(r_fm, 1e-10)

def cornell_potential(r_fm, alpha_s=0.4, sigma=0.18, k=0.9):
    """V(r) = -4*alpha_s/(3*r) + sigma*r + k [GeV]"""
    r_GeV = r_fm/HBAR_C
    return -4.0*alpha_s/(3.0*np.maximum(r_GeV,1e-10)) + sigma*r_GeV + k

def constituent_quark_masses_GeV():
    """m_u,d~0.35, m_s~0.50, m_c~1.5, m_b~4.7 GeV"""
    return {'u':0.35, 'd':0.35, 's':0.50, 'c':1.5, 'b':4.7}

def bag_model_mass(B_fm, R_fm, z0=1.84):
    """M = 4*pi*B*R^3/3 + z0/R (simplified bag model)"""
    return 4.0*np.pi*B_fm*R_fm**3/3.0 + z0/R_fm

def chiral_condensate_pion(m_q, B0=2.0):
    """m_pi^2 = 2*B0*m_q (GMOR relation)"""
    return np.sqrt(2.0*B0*m_q)

def magnetic_moment_proton_quark(m_u=0.35, m_d=0.35):
    """mu_p/mu_N = (4*m_p/m_u - m_p/m_d)/3 ~ 2.79"""
    m_p = 0.938
    return (4.0*m_p/m_u - m_p/m_d)/3.0

def dipole_form_factor(Q2_GeV2, Lambda2=0.71):
    """G(Q^2) = 1/(1+Q^2/Lambda^2)^2"""
    return 1.0/(1.0 + Q2_GeV2/Lambda2)**2

def parton_distribution_valence(x, a=0.5, b=3.0):
    """x*q_v(x) ~ x^a*(1-x)^b"""
    return x**a*(1.0-x)**b

```
