# 放射性衰变

> MIT 22.101 / Krane Ch.6-8

```python

N_A = 6.02214076e23

def decay_law(N0, t, half_life):
    """N(t) = N0 * exp(-lambda*t)"""
    lam = np.log(2.0)/half_life
    return N0*np.exp(-lam*t)

def decay_constant(half_life):
    """lambda = ln(2)/t_1/2"""
    return np.log(2.0)/half_life

def activity(N, half_life):
    """A = lambda*N [Bq]"""
    return np.log(2.0)*N/half_life

def mean_lifetime(half_life):
    """tau = t_1/2/ln(2)"""
    return half_life/np.log(2.0)

def daughter_decay_chain(N1_0, lam1, lam2, t):
    """N2(t) = N1_0*lam1/(lam2-lam1)*(e^{-lam1*t}-e^{-lam2*t})"""
    if abs(lam1-lam2) < 1e-15:
        return N1_0*lam1*t*np.exp(-lam1*t)
    return N1_0*lam1/(lam2-lam1)*(np.exp(-lam1*t)-np.exp(-lam2*t))

def secular_equilibrium_ratio(lam1, lam2):
    """N2/N1 = lam1/lam2 for t >> t1/2(parent)"""
    return lam1/lam2

def alpha_decay_Q(M_parent, M_daughter, M_alpha=4.002603):
    """Q-value in MeV"""
    return (M_parent - M_daughter - M_alpha)*931.494

def gamow_factor_alpha(Z_d, Q_MeV):
    """Simplified Gamow factor for alpha decay"""
    return 2.0*np.pi*Z_d/137.036/np.sqrt(Q_MeV/931.5)

def beta_decay_ft_value(half_life, Q_beta, Z):
    """ft = const * half_life * f(Z,Q)"""
    return half_life

def gamma_decay_weisskopf(A, E_MeV, L):
    """Weisskopf single-particle estimate for gamma transition rate"""
    R = 1.2e-15*A**(1.0/3.0)
    if L == 1: return 6.8e-2*E_MeV**3*R**2
    return 4.9e-7*E_MeV**5*R**4

```
