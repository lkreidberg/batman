/* Uniform-disk geometry in stellar radii. GPL-3.0-or-later.
 * Mandel & Agol (2002), eq. 1. See also Agol et al. (2020), section 3.
 */
#ifndef BATMAN_UNIFORM_OVERLAP_H
#define BATMAN_UNIFORM_OVERLAP_H

/* x - sin(x) for 0 <= x < 0.33. The next term is x^17/17!. */
#if defined(_OPENACC)
#pragma acc routine seq
#endif
static inline double uniform_arc_minus_chord(double x)
{
    const double y = x*x;
    return x*y*(1./6. - y*(1./120. - y*(1./5040. - y*(1./362880.
           - y*(1./39916800. - y*(1./6227020800. - y/1307674368000.))))));
}

#if defined(_OPENACC)
#pragma acc routine seq
#endif
static inline double uniform_visibility(double d, double p, int secondary)
{
    /* Visible fraction of the star (primary) or planet (secondary).
     * Use the offset from the limb for tiny planets: 1+p can round to 1. */
    if (p > 0. && p < 1.e-5) {
        if (d - 1. >= p) return 1.;
        if (d - 1. <= -p) return secondary ? 0. : 1. - p*p;

        /* Chord coordinate and half-height in planet radii. Subtract the
         * stellar cap from the exposed planet segment. Its area divided by
         * p^2 is 2*p*h^3/3 + O(p^3*h^5), avoiding a division by tiny p^2. */
        const double t = (d - 1.)/p;
        const double z = t + 0.5*p*(1. - t*t)/d;
        const double h = sqrt((1. - z)*(1. + z));
        const double f = (acos(-z) + z*h - (2./3.)*p*h*h*h)/M_PI;
        const double visible = f < 0. ? 0. : (f > 1. ? 1. : f);
        return secondary ? visible : 1. - p*p*(1. - visible);
    }

    /* Test separation first to preserve the p = 0 convention at d = 1. */
    if (d >= 1. + p) return 1.;
    /* Factor the annulus when p is close to unity, including the
     * lower bound used for partial coverage on non-FMA targets. */
    const double annulus = p > 0.75 ? (1. - p)*(1. + p) : 1. - p*p;
    if (d <= 1. - p) return secondary ? 0. : annulus;
    if (d <= p - 1.) return secondary ? 1. - 1./(p*p) : 0.;
    if (d != d || p != p) return d + p;

    /* For equal disks the relative correction to 2d/pi is d^2/24
     * to leading order. Avoid forming d*d when it can underflow. */
    if (p == 1. && d < 1.e-8) return (2./M_PI)*d;

    /* Triangle of the two centers and a circle intersection. Group the
     * differences so a tiny d or p survives subtraction near contact.
     * s is the perimeter, with u = s - 2, v = s - 2p and w = s - 2d. */
    const double s = (1. + p) + d;
    const double u = d < 0.5 ? d - (1. - p) : p + (d - 1.);
    const double v = d + (1. - p);
    const double w = p - (d - 1.);
    /* Twice the inradius from Heron's formula. The tangents of the
     * half-angles at the star, planet and intersection are r/v, r/u, r/w. */
    const double r = sqrt((u*v)*(w/s));
    const double kite = 0.5*s*r;
    /* Immediately after totality, both sector differences lose digits.
     * Write sin(gamma) = d*sin(beta) and collect the linear terms.
     * Here v = d - (p - 1) and both angles are below 0.33 radians. */
    if (!secondary && p > 1. && v*p < 0.05*(p - 1.)) {
        const double t = r/u;
        const double sin_beta = 2.*t/(1. + t*t);
        const double beta = 2.*atan(t);
        const double gamma_angle = 2.*atan(r/w);
        return (uniform_arc_minus_chord(gamma_angle) + (1. + p)*
                (v*sin_beta - (p - 1.)*uniform_arc_minus_chord(beta)))/M_PI;
    }

    double visible;
    if (d < 0.5) {
        /* Compute the visible crescent directly using the third angle.
         * Subtracting the nearly total overlap from unity can erase it. */
        const double angle = 2.*atan(r/w);
        const double delta = (1. - p)*(1. + p);
        visible = secondary
            ? (angle + (kite - delta*2.*atan(r/v))/(p*p))/M_PI
            : (angle + kite + delta*2.*atan(r/u))/M_PI;
    } else {
        /* Sum of sectors minus twice the triangle area. */
        const double blocked = ((2.*atan(r/v) - kite) + p*p*2.*atan(r/u))/M_PI;
        visible = 1. - (secondary ? blocked/(p*p) : blocked);
    }
    const double minimum = secondary ? (p > 1. ? 1. - 1./(p*p) : 0.)
                                     : (p < 1. ? annulus : 0.);
    return visible < minimum ? minimum : (visible > 1. ? 1. : visible);
}
#endif
