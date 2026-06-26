# 重离子物理

> MIT 22.101 / Bass / Frobrich

```python

HBAR = 1.054571817e-34

def touching_distance(A1, A2, r0=1.2e-15):
    """R_touch = r0*(A1^(1/3) + A2^(1/3))"""
    return r0*(A1**(1.0/3.0) + A2**(1.0/3.0))

def coulomb_barrier_MeV(Z1, Z2, R_fm):
    """V_C = 1.44*Z1*Z2/R [MeV]"""
    return 1.44*Z1*Z2/R_fm

def grazing_angular_momentum(mu_amu, E_cm_MeV, R_fm):
    """L_gr ~ mu*v*R/hbar"""
    v_cm = 1.38e7*np.sqrt(E_cm_MeV/mu_amu)
    return mu_amu*1.67e-27*v_cm*R_fm*1e-15/HBAR

def fusion_cross_section_approx(E_cm, V_C, R_fm):
    """sigma_fus = pi*R^2*(1-V_C/E_cm) for E_cm > V_C"""
    if E_cm <= V_C: return 0.0
    return np.pi*R_fm**2*(1.0-V_C/E_cm)

def neutron_skin_thickness(R_n, R_p):
    """Delta_r_np = <r_n^2>^(1/2) - <r_p^2>^(1/2)"""
    return R_n - R_p

def superheavy_island_of_stability(Z, N):
    """Z=114-126, N=184 region"""
    return 110 <= Z <= 126 and N >= 170

def fission_barrier_liquid_drop(x):
    """B_f ~ 0.83*(1-x)^3 for x < 0.7"""
    return 0.83*(1.0-x)**3 if x < 0.7 else 0.0

def fusion_evaporation_cross_section(sigma_cap, P_CN, P_surv):
    """sigma_ER = sigma_cap * P_CN * P_surv"""
    return sigma_cap*P_CN*P_surv

```
