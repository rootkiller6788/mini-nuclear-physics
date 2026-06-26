# 中子物理

> MIT 22.101 / Lamarsh / Duderstadt

```python

N_A = 6.02214076e23; K_B = 1.380649e-23

def neutron_diffusion_length(D, Sigma_a):
    """L = sqrt(D/Sigma_a)"""
    return np.sqrt(D/Sigma_a)

def geometric_buckling_slab(a):
    """B^2 = (pi/a)^2"""
    return (np.pi/a)**2

def effective_multiplication(k_inf, L2, B2):
    """k_eff = k_inf/(1 + L^2*B^2)"""
    return k_inf/(1.0 + L2*B2)

def four_factor_formula(eta, epsilon, p, f):
    """k_inf = eta * epsilon * p * f"""
    return eta*epsilon*p*f

def thermal_fission_factor(eta, nu, sigma_f, sigma_a):
    """eta = nu*sigma_f/sigma_a"""
    return nu*sigma_f/sigma_a

def fast_fission_factor(epsilon):
    """epsilon ~ 1.02-1.05 for U-235"""
    return epsilon

def resonance_escape_probability(p, N_U238, xi, Sigma_s, I_eff):
    """p = exp(-N_U238*I_eff/(xi*Sigma_s))"""
    return np.exp(-N_U238*I_eff/(xi*Sigma_s))

def thermal_utilization(f, Sigma_a_F, Sigma_a_M):
    """f = Sigma_a_F/(Sigma_a_F + Sigma_a_M)"""
    return Sigma_a_F/(Sigma_a_F + Sigma_a_M)

def reactor_period_reactivity(rho, Lambda, beta_eff, lam):
    """inhour equation simplification"""
    return rho

def point_kinetics_equation(n0, rho, beta, Lambda, t):
    """n(t) = n0*exp((rho-beta)*t/Lambda) for prompt jump"""
    return n0*np.exp((rho-beta)*t/Lambda)

```
