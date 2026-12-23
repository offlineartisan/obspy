/*--------------------------------------------------------------------
# Filename: lanczos_resampling.c
#  Purpose: Lanczos resampling with different kernels
#           each point.
#   Author: Lion Krischer
# Copyright (C) 2015 Lion Krischer and Martin van Driel
#---------------------------------------------------------------------*/

/* Windows apparently needs this */
#define _USE_MATH_DEFINES

#include <math.h>
#include <stdlib.h>


enum lanczos_window_type {
    LANCZOS = 0,
    HANNING = 1,
    BLACKMAN = 2,
};


/* Sinc function */
static double sinc(double x) {
    if (fabs(x) < 1E-10) {
        return 1.0;
    }
    return sin(M_PI * x) / (M_PI * x);
}


/* Standard Lanczos Kernel */
static double lanczos_kernel(double x, int a) {
    return sinc(x / (double)a);
}


/* von Hann window or raised cosine window*/
static double hanning_kernel(double x, int a) {
    return 0.5 * (1.0 + cos(x / (double)a * M_PI));
}


/* Blackman window
 *
 * Values are taken from http://mathworld.wolfram.com/BlackmanFunction.html
 */
static double blackman_kernel(double x, int a) {
    return 21.0 / 50.0 +
           0.5 * cos(x / (double)a * M_PI) +
           2.0 / 25.0 * cos(2.0 * x / (double)a * M_PI);
}


/* Lanczos resampling with different kernels.
 *
 * Parameters:
 *
 *     y_in: The data values to be interpolated.
 *     y_out: The output array. Must already be initialized with zeros.
 *     dt: The sampling rate factor.
 *     offset: The offset of the first sample in the output array relative
 *         to the input array.
 *     len_in: The length of the input array.
 *     len_out: The length of the output array.
 *     a: The width of the taper in samples on either side.
 *     lanczos_window_type: Which taper window to choose.
 *
 * Output will be written to y_out. Returns 0 on success and 1 if the lookup
 * table cannot be allocated.
 *
 * The kernels are the ones above, but sin and cos are not evaluated for every
 * tap. With r the distance from x to the nearest integer, every tap sits at
 * _x = r + k for an integer k. Therefore
 *
 *     sin(pi * _x) = (-1)^k * sin(pi * r)
 *
 * and the window follows from the angle addition formulas, using a table of
 * cos(pi * k / a) and sin(pi * k / a). That leaves three sin/cos calls per
 * output sample.
 */
int lanczos_resample(double *y_in, double *y_out, double dt, double offset,
                     int len_in, int len_out, int a,
                     enum lanczos_window_type window) {

    int idx, i, m, k, above_half;
    double x, _x, x_floor, r, sin_r, sin_ra, cos_ra;
    double sin_x, sinc_x, sin_w, cos_w, taper, weight;
    double *table, *cos_k, *sin_k;

    /* k = m + above_half below, so the table covers [-a, a + 1]. */
    table = malloc(2 * (2 * (size_t)a + 2) * sizeof(double));
    if (table == NULL) {
        return 1;
    }
    cos_k = table + a;
    sin_k = cos_k + 2 * (size_t)a + 2;
    for (k=-a; k<=a+1; k++) {
        cos_k[k] = cos(M_PI * k / (double)a);
        sin_k[k] = sin(M_PI * k / (double)a);
    }

    for (idx=0; idx < len_out; idx++) {
        x = dt * idx + offset;
        x_floor = floor(x);
        /* Both subtractions are exact for x >= 0. */
        r = x - x_floor;
        above_half = r > 0.5;
        if (above_half) {
            r -= 1.0;
        }
        sin_r = sin(M_PI * r);
        sin_ra = sin(M_PI * r / (double)a);
        cos_ra = cos(M_PI * r / (double)a);

        for (m=-a; m<=a; m++) {
            i = (int)x_floor - m;
            if (i < 0 || i >= len_in) {
                continue;
            }
            _x = x - i;
            /* Apply kernel and sum up if within 'a' samples on either side. */
            if (-a <= _x && _x <= a) {
                /* _x = r + k */
                k = m + above_half;
                /* sin(pi * _x) */
                sin_x = (k & 1) ? -sin_r : sin_r;

                if (window == LANCZOS) {
                    /* sinc(_x) * sinc(_x / a), with a single division */
                    if (fabs(_x) < 1E-10) {
                        weight = 1.0;
                    }
                    else {
                        sin_w = sin_ra * cos_k[k] + cos_ra * sin_k[k];
                        weight = sin_x * sin_w * a / (M_PI * M_PI * _x * _x);
                    }
                }
                else if (window == HANNING || window == BLACKMAN) {
                    sinc_x = fabs(_x) < 1E-10 ? 1.0 : sin_x / (M_PI * _x);
                    cos_w = cos_ra * cos_k[k] - sin_ra * sin_k[k];
                    if (window == HANNING) {
                        taper = 0.5 * (1.0 + cos_w);
                    }
                    else {
                        taper = 21.0 / 50.0 + 0.5 * cos_w +
                                2.0 / 25.0 * (2.0 * cos_w * cos_w - 1.0);
                    }
                    weight = sinc_x * taper;
                }
                else {
                    continue;
                }
                y_out[idx] += y_in[i] * weight;
            }
        }
    }
    free(table);
    return 0;
}


/* Helper function to be able to analyze and plot the actually used kernels.
 *
 * Parameters:
 *
 *     x: The input x values.
 *     y: The output array. Must have the same number of samples as x.
 *     len: The length of x and y.
 *     a: The width of the taper in samples on either side.
 *     return type: The type of kernel to return. Useful for plotting.
 *         0: Returns the sinc function tapered with the chosen window.
 *         1: Returns only the sinc function.
 *         2: Returns only the chosen taper window.
 *     lanczos_window_type: Which taper window to choose.
 *
 */
void calculate_kernel(double *x, double *y, int len, int a,
                      int return_type, enum lanczos_window_type window) {
    int idx;
    double value;

    for (idx=0; idx<len; idx++) {
        value = x[idx];

        /* Sinc times window */
        if (return_type == 0) {
            if (-a <= value && value <= a) {
                if (window == LANCZOS) {
                    y[idx] = sinc(value) * lanczos_kernel(value, a);
                }
                else if (window == HANNING) {
                    y[idx] = sinc(value) * hanning_kernel(value, a);
                }
                else if (window == BLACKMAN) {
                    y[idx] = sinc(value) * blackman_kernel(value, a);
                }
            }
            else {
                y[idx] = 0.0;
            }
        }
        /* Only sinc */
        else if (return_type == 1) {
            y[idx] = sinc(value);
        }
        /* Only window */
        else if (return_type == 2) {
            if (-a <= value && value <= a) {
                if (window == LANCZOS) {
                    y[idx] = lanczos_kernel(value, a);
                }
                else if (window == HANNING) {
                    y[idx] = hanning_kernel(value, a);
                }
                else if (window == BLACKMAN) {
                    y[idx] = blackman_kernel(value, a);
                }
            }
            else {
                y[idx] = 0.0;
            }
        }

    }
    return;
}
