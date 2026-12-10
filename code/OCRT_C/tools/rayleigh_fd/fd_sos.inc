/* Atmospheric collision orders, with reflection at the lower boundary
 * within the same order. The directly reflected solar beam seeds the
 * first atmospheric collision. It is excluded from the final glint-free field. */
static int fd_surface_sos(const rt_atm_t *atm, int m, const rt_legendre_workspace_t *ws,
                          const rt_surface_boundary_t *boundary, double nw, int q_convention,
                          const rt_solver_sos_options_t *opts, const double *primary[3],
                          const double *seed[3], double *sum[3], rt_solver_sos_result_t *result) {
    const int nt = atm->n_layers, n = atm->n_mu, stride = 2*n + 1;
    const size_t field = (size_t)(nt + 1) * stride;
    double *work = calloc(6 * field + 3 * n, sizeof(double));
    double *transmission = malloc((size_t)(nt + 1) * n * sizeof(double));
    if (!work || !transmission) { free(work); free(transmission); return -1; }
    double *order[3] = {work, work + field, work + 2*field};
    double *source[3] = {work + 3*field, work + 4*field, work + 5*field};
    double *reflected[3] = {work + 6*field, work + 6*field + n, work + 6*field + 2*n};
    for (int l = 0; l <= nt; ++l)
        for (int j = 1; j <= n; ++j)
            transmission[(size_t)l*n+j-1] = exp(-(atm->h[nt] - atm->h[l])/atm->rm[j]);
    for (int c = 0; c < 3; ++c) {
        memcpy(order[c], seed[c], field * sizeof(double));
        memset(sum[c], 0, field * sizeof(double));
    }
    int status = -1;
    for (int k = 1; k <= opts->max_iterations; ++k) {
        if (rt_sos_operator_apply_vector(atm, m, ws, order[0], order[1], order[2],
                                         source[0], source[1], source[2])) break;
        for (int c = 0; c < 3; ++c) {
            if (rt_solver_integrate(atm, m, source[c], RT_INTEGRATION_METHOD_LINEAR, order[c])) goto done;
            if (k == 1)
                for (size_t q = 0; q < field; ++q) order[c][q] += primary[c][q];
        }
        if (rt_surface_boundary_apply(boundary, atm, nw, q_convention, order[0], order[1], order[2],
                                      reflected[0], reflected[1], reflected[2])) break;
        for (int l = 0; l <= nt; ++l)
            for (int j = 1; j <= n; ++j)
                for (int c = 0; c < 3; ++c)
                    order[c][(size_t)l*stride+n+j] += transmission[(size_t)l*n+j-1] * reflected[c][j-1];
        double peak = 0., total = 0.;
        for (int c = 0; c < 3; ++c)
            for (size_t q = 0; q < field; ++q) {
                sum[c][q] += order[c][q];
                peak = fmax(peak, fabs(order[c][q]));
                total = fmax(total, fabs(sum[c][q]));
            }
        result->n_orders_used = k;
        result->final_residual = total > 0. ? peak/total : 0.;
        if (k >= 4 && result->final_residual < opts->tolerance) {
            result->converged = 1;
            status = 0;
            break;
        }
    }
done:
    free(work);
    free(transmission);
    return status;
}
