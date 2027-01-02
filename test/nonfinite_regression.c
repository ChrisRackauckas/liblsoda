#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "lsoda.h"

extern double vmnorm(int n, double *v, double *w);

static int rhs(double t, double *y, double *dy, void *data)
{
    const double limit = *(const double *)data;
    dy[0] = t > limit ? NAN : -y[0];
    return 0;
}

static int constant_zero(double t, double *y, double *dy, void *data)
{
    (void)t;
    (void)data;
    dy[0] = -y[0];
    dy[1] = 0.0;
    return 0;
}

/* atol = 0 gives a zero component an infinite weight. */
static int integrate_relative_only(void)
{
    double rtol[] = {1e-7, 1e-7}, atol[] = {0.0, 0.0}, t = 0.0, y[] = {1.0, 0.0};
    struct lsoda_opt_t opt = {.itask = 1, .mxstep = 10000, .rtol = rtol, .atol = atol};
    struct lsoda_context_t ctx = {.function = constant_zero, .neq = 2, .state = 1};
    if (!lsoda_prepare(&ctx, &opt)) {
        lsoda_free(&ctx);
        return 0;
    }
    int rc = lsoda(&ctx, y, &t, 1.0);
    printf("atol=0 state=%d t=%.17g y=%.17g,%.17g\n", rc, t, y[0], y[1]);
    if (ctx.error) {
        free(ctx.error);
        ctx.error = NULL;
    }
    lsoda_free(&ctx);
    return rc > 0 && t == 1.0 && fabs(y[0]-exp(-1.0)) < 1e-6 && y[1] == 0.0;
}

static int integrate(double limit, int must_reach_end)
{
    double rtol = 1e-7, atol = 1e-9, t = 0.0, y = 1.0;
    struct lsoda_opt_t opt = {.itask = 1, .hmin = 1e-10, .rtol = &rtol, .atol = &atol, .mxstep = 10000};
    struct lsoda_context_t ctx = {.function = rhs, .data = &limit, .neq = 1, .state = 1};
    if (!lsoda_prepare(&ctx, &opt)) {
        lsoda_free(&ctx);
        return 0;
    }
    int rc = lsoda(&ctx, &y, &t, 1.0);
    printf("limit=%g state=%d t=%.17g y=%.17g\n", limit, rc, t, y);
    if (ctx.error) {
        free(ctx.error);
        ctx.error = NULL;
    }
    lsoda_free(&ctx);
    if (must_reach_end) return rc > 0 && t == 1.0 && fabs(y-exp(-1.0)) < 1e-6;
    return rc < 0 && t <= limit && isfinite(y);
}

int main(void)
{
    double v[] = {0., 2., NAN, 4.};
    double w[] = {0., 1., 1., 2.};
    double norm = vmnorm(3, v, w);
    v[2] = -3.;
    double finite_norm = vmnorm(3, v, w);
    printf("weighted norm with NaN=%g\n", norm);
    double zero[] = {0., 0., 2.};
    double zero_w[] = {0., INFINITY, 1.};
    double zero_norm = vmnorm(2, zero, zero_w);
    zero[1] = NAN;
    double nan_norm = vmnorm(2, zero, zero_w);
    printf("zero with infinite weight=%g, NaN with infinite weight=%g\n", zero_norm, nan_norm);
    int relative_only = integrate_relative_only();
    int invalid_trial = integrate(0.5, 0);
    int decay = integrate(INFINITY, 1);
    return (finite_norm != 8. || norm != INFINITY || zero_norm != 2. || nan_norm != INFINITY
            || !relative_only || !invalid_trial || !decay);
}
