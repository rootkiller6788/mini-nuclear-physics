#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../include/nuclear_reactions.h"
#include "../include/nr_kinematics.h"
#include "../include/nr_resonance.h"
#include "../include/nr_astrophysics.h"
int main(void)
{
    printf("=== D+T -> He-4+n Fusion Demo ===\n\n");
    Nuclide d   = nuclide_create(1,2,13.1357);
    Nuclide t   = nuclide_create(1,3,14.9498);
    Nuclide he4 = nuclide_create(2,4,2.4249);
    Nuclide n   = nuclide_create(0,1,8.0713);
    printf("Nuclides: d=%s t=%s He4=%s n=%s\n",d.symbol,t.symbol,he4.symbol,n.symbol);
    double Q = nuclear_Q_value(&d,&t,&he4,&n);
    printf("Q-value = %.4f MeV (lit: 17.59)\n", Q);
    double md = nuclide_atomic_mass_amu(&d);
    double mt = nuclide_atomic_mass_amu(&t);
    double mu = reduced_mass_amu(md, mt);
    double Vc = coulomb_barrier(1.2,1,1,2,3);
    printf("mu = %.4f amu, V_Coulomb = %.2f MeV\n", mu, Vc);
    double Elab = 0.100;
    printf("\nKinematics at Ed = 100 keV:\n");
    ReactionKinematics kin;
    reaction_kinematics_nr(md,mt,1.00866,4.0026,Elab,Q,M_PI/4,&kin);
    printf("E_cm=%.4f MeV, En_lab=%.4f MeV, EHe4_lab=%.4f MeV\n",
           kin.E_cm, kin.E_b_lab, kin.E_B_lab);
    double gamow = gamow_penetration_factor(1,1,mu,kin.E_cm);
    printf("Gamow factor = %.6e\n", gamow);
    printf("\nDT Resonance (5He, 3/2+ at 64 keV):\n");
    ResonanceParams res; memset(&res,0,sizeof(res));
    res.E_R=0.064; res.Gamma_total=0.076;
    res.Gamma_a=0.076; res.Gamma_b=0.076; res.g_factor=1.0;
    double bw = breit_wigner_single(&res,res.E_R,kin.k_initial);
    printf("BW peak = %.4f barn\n", bw);
    printf("Scan:\n");
    for(int i=-3;i<=3;i++){
        double E=res.E_R+i*0.030; double k=wave_number_cm(mu,E);
        printf("  E=%.0f keV sigma=%.4f barn\n",E*1000,breit_wigner_single(&res,E,k));
    }
    printf("\nThermonuclear rate at T9=0.116:\n");
    double S0=s_factor(0.010,breit_wigner_single(&res,0.010,wave_number_cm(mu,0.010)),
                       sommerfeld_parameter(1,1,mu,0.010));
    printf("S(0)~%.4e MeV*barn\n",S0);
    double rate=nonresonant_reaction_rate(S0,1,1,mu,0.116);
    printf("N_A<sv>=%.4e cm^3/mol/s\n",rate);
    printf("\nDemo Complete.\n");
    return 0;
}