/* Same formulas as optbench.tip4p.
   Three-element dots are (x0*y0 + x1*y1) + x2*y2.
   The fastpot build sets -ffp-contract=off.
   Each product and each add then rounds on its own.
   A length-3 BLAS dot is an fma chain on some CPUs.
   It is a plain product sum on some other CPUs.
   Those two results can differ. */
#include <math.h>
#include <stddef.h>

static double dot3(double ax, double ay, double az, double bx, double by, double bz) {
    return (ax * bx + ay * by) + az * bz;
}

/* Scalar product with the left factor as the destination.
   An inlined update can mix a packed multiply and a scalar multiply.
   Those two can give opposite signs to a product of NaNs. */
static double product(double left, double right) __attribute__((noinline));
static double product(double left, double right) {
    return left * right;
}

static void rotate4(const double omega[3], const double points[4][3],
                     double rotated[4][3], double deriv[4][3][3]) {
    double alpha2 = dot3(omega[0], omega[1], omega[2], omega[0], omega[1], omega[2]);
    double alpha = sqrt(alpha2);
    int small = alpha < 1e-8;
    double cosine, c3, sine_over, d_cosine, d_c3, d_sine, d_alpha[3];
    if (small) {
        cosine = 1.0;
        c3 = -0.5;
        sine_over = 1.0;
        d_cosine = 0.0;
        d_c3 = 0.0;
        d_sine = 0.0;
        d_alpha[0] = d_alpha[1] = d_alpha[2] = 0.0;
    } else {
        cosine = cos(alpha);
        double sine = sin(alpha);
        c3 = (cosine - 1.0) / alpha2;
        sine_over = sine / alpha;
        d_cosine = -sine;
        d_c3 = (-sine * alpha2 - (cosine - 1.0) * 2.0 * alpha) / (alpha2 * alpha2);
        d_sine = (cosine * alpha - sine) / alpha2;
        d_alpha[0] = omega[0] / alpha;
        d_alpha[1] = omega[1] / alpha;
        d_alpha[2] = omega[2] / alpha;
    }
    double projection[4];
    double crossed[4][3];
    for (int s = 0; s < 4; s++) {
        projection[s] = dot3(points[s][0], points[s][1], points[s][2], omega[0], omega[1], omega[2]);
        crossed[s][0] = omega[1] * points[s][2] - omega[2] * points[s][1];
        crossed[s][1] = omega[2] * points[s][0] - omega[0] * points[s][2];
        crossed[s][2] = omega[0] * points[s][1] - omega[1] * points[s][0];
        for (int c = 0; c < 3; c++) {
            rotated[s][c] = cosine * points[s][c] - c3 * projection[s] * omega[c] - sine_over * crossed[s][c];
        }
    }
    for (int axis = 0; axis < 3; axis++) {
        double unit[3] = {0.0, 0.0, 0.0};
        unit[axis] = 1.0;
        double scale_cosine = small ? 0.0 : d_cosine * d_alpha[axis];
        double scale_c3 = small ? 0.0 : d_c3 * d_alpha[axis];
        double scale_sine = small ? 0.0 : d_sine * d_alpha[axis];
        double ux_p[4][3];
        for (int s = 0; s < 4; s++) {
            ux_p[s][0] = unit[1] * points[s][2] - unit[2] * points[s][1];
            ux_p[s][1] = unit[2] * points[s][0] - unit[0] * points[s][2];
            ux_p[s][2] = unit[0] * points[s][1] - unit[1] * points[s][0];
            for (int c = 0; c < 3; c++) {
                double term = scale_cosine * points[s][c];
                term -= scale_c3 * projection[s] * omega[c];
                term -= c3 * points[s][axis] * omega[c];
                term -= c3 * projection[s] * unit[c];
                term -= scale_sine * crossed[s][c];
                term -= sine_over * ux_p[s][c];
                deriv[s][c][axis] = term;
            }
        }
    }
}

void tip4p_fast(const double *refs, const double *coords, int count,
                double *energy_out, double *gradient) {
    const double c6 = 2552.24;
    const double c12 = 2510.4e3;
    const double coulomb = 1389.354848;
    const double charges[4] = {0.0, 0.52, 0.52, -1.04};
    double points[4][3];
    for (int s = 0; s < 4; s++) {
        for (int c = 0; c < 3; c++) {
            points[s][c] = refs[s * 3 + c];
        }
    }
    double placed[64][4][3];
    double deriv[64][4][3][3];
    double site_g[64][4][3];
    if (count > 64) {
        *energy_out = 0.0;
        return;
    }
    for (int i = 0; i < count; i++) {
        double omega[3] = {coords[i * 6 + 3], coords[i * 6 + 4], coords[i * 6 + 5]};
        double rotated[4][3];
        double local[4][3][3];
        rotate4(omega, points, rotated, local);
        for (int s = 0; s < 4; s++) {
            for (int c = 0; c < 3; c++) {
                placed[i][s][c] = coords[i * 6 + c] + rotated[s][c];
                site_g[i][s][c] = 0.0;
                for (int k = 0; k < 3; k++) {
                    deriv[i][s][c][k] = local[s][c][k];
                }
            }
        }
    }
    double energy = 0.0;
    for (int left = 0; left < count - 1; left++) {
        for (int right = left + 1; right < count; right++) {
            double delta0 = placed[left][0][0] - placed[right][0][0];
            double delta1 = placed[left][0][1] - placed[right][0][1];
            double delta2 = placed[left][0][2] - placed[right][0][2];
            double distance2 = dot3(delta0, delta1, delta2, delta0, delta1, delta2);
            double inverse = 1.0 / distance2;
            double r6 = inverse * inverse * inverse;
            double r12 = r6 * r6;
            energy += c12 * r12 - c6 * r6;
            double slope = (-12.0 * c12 * r12 + 6.0 * c6 * r6) * inverse;
            site_g[left][0][0] += product(slope, delta0);
            site_g[left][0][1] += product(slope, delta1);
            site_g[left][0][2] += product(slope, delta2);
            site_g[right][0][0] -= product(slope, delta0);
            site_g[right][0][1] -= product(slope, delta1);
            site_g[right][0][2] -= product(slope, delta2);
            for (int a = 1; a <= 3; a++) {
                for (int b = 1; b <= 3; b++) {
                    double d0 = placed[left][a][0] - placed[right][b][0];
                    double d1 = placed[left][a][1] - placed[right][b][1];
                    double d2 = placed[left][a][2] - placed[right][b][2];
                    double dist2 = dot3(d0, d1, d2, d0, d1, d2);
                    double dist = sqrt(dist2);
                    double pair = coulomb * charges[a] * charges[b] / dist;
                    energy += pair;
                    double cslope = -pair / dist2;
                    site_g[left][a][0] += product(cslope, d0);
                    site_g[left][a][1] += product(cslope, d1);
                    site_g[left][a][2] += product(cslope, d2);
                    site_g[right][b][0] -= product(cslope, d0);
                    site_g[right][b][1] -= product(cslope, d1);
                    site_g[right][b][2] -= product(cslope, d2);
                }
            }
        }
    }
    for (int i = 0; i < count; i++) {
        double g0 = 0.0, g1 = 0.0, g2 = 0.0;
        for (int s = 0; s < 4; s++) {
            g0 += site_g[i][s][0];
            g1 += site_g[i][s][1];
            g2 += site_g[i][s][2];
        }
        gradient[i * 6 + 0] = g0;
        gradient[i * 6 + 1] = g1;
        gradient[i * 6 + 2] = g2;
        for (int k = 0; k < 3; k++) {
            double acc = 0.0;
            for (int s = 0; s < 4; s++) {
                for (int c = 0; c < 3; c++) {
                    acc += deriv[i][s][c][k] * site_g[i][s][c];
                }
            }
            gradient[i * 6 + 3 + k] = acc;
        }
    }
    *energy_out = energy;
}
