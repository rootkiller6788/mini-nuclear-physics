# 核结构

> MIT 22.101 / Krane / Wong

```python

HBAR = 1.054571817e-34; M_N = 1.67492749804e-27; E_CHARGE = 1.602176634e-19

def nuclear_radius(A, r0=1.2e-15):
    """R = r0 * A^(1/3)"""
    return r0 * A**(1.0/3.0)

def binding_energy_semi_empirical(A, Z):
    """Bethe-Weizsacker mass formula [MeV]"""
    a_v, a_s, a_c, a_a, a_p = 15.75, 17.8, 0.711, 23.7, 11.18
    B = a_v*A - a_s*A**(2.0/3.0) - a_c*Z*(Z-1)/A**(1.0/3.0) - a_a*(A-2*Z)**2/A
    if A%2==0 and Z%2==0: B += a_p/A**0.5
    elif A%2==1: B += 0
    else: B -= a_p/A**0.5
    return B

def nuclear_density_woods_saxon(r, R, a=0.5e-15):
    """rho(r) = rho_0/(1+exp((r-R)/a))"""
    return 1.0/(1.0+np.exp((r-R)/a))

def shell_model_magic_numbers():
    """Magic numbers: 2, 8, 20, 28, 50, 82, 126"""
    return [2, 8, 20, 28, 50, 82, 126]

def spin_orbit_energy(j, l, s=0.5):
    """<L*S> = (j(j+1)-l(l+1)-s(s+1))/2"""
    return 0.5*(j*(j+1) - l*(l+1) - s*(s+1))

def nuclear_quadrupole_moment(Q_intrinsic, K, J):
    """Q_obs = Q_int * (3*K^2-J*(J+1))/((J+1)*(2*J+3))"""
    return Q_intrinsic*(3.0*K**2-J*(J+1))/((J+1)*(2.0*J+3))

def collective_rotational_energy(I, J):
    """E_J = (hbar^2/(2*I))*J*(J+1)"""
    return J*(J+1)

def pairing_gap(A):
    """Delta ~ 12/sqrt(A) MeV"""
    return 12.0/np.sqrt(A)

```
