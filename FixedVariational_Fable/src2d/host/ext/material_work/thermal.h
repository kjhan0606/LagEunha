#ifndef LAGFORCE_MATERIAL_THERMAL_HEUN_H
#define LAGFORCE_MATERIAL_THERMAL_HEUN_H
#include <math.h>

/* D is the extensive thermal power delivered by the existing spatial operator.
 * The predictor evolves U directly. The corrector simultaneously advances the
 * conservative momentum and total energy quadratures, evaluated in the
 * material frame without subtracting two large bulk kinetic energies. */
typedef struct {
    double force[3];
    double thermal_power;
} MaterialThermalStart;

static inline double material_thermal_predict(int dim, double internal,
        double step, const double *force, double power, MaterialThermalStart *first)
{
    for(int d=0; d<dim; ++d)first->force[d]=force[d];
    first->thermal_power=power;
    return internal+step*power;
}

static inline double material_thermal_correct(int dim, double internal, double mass,
        double step, const MaterialThermalStart *first, const double *force, double power)
{
    double delta_squared=0;
    for(int d=0; d<dim; ++d){
        double delta=force[d]-first->force[d];
        delta_squared+=delta*delta;
    }
    return internal + .5*step*(first->thermal_power+power)
                   - .125*(step/mass)*step*delta_squared;
}
#endif
