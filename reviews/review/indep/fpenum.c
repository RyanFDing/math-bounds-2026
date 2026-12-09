/* Own Fincke-Pohst enumeration: all integer c with (c-t)^T G (c-t) <= r2 (float64).
   q: n*n array: q[i*n+i] = diagonal coefficient, q[i*n+j] (j>i) = mu coefficients, from G = sum_i q_ii (x_i + sum_{j>i} q_ij x_j)^2.
   Returns number of points found (may exceed maxout; only first maxout stored). */
#include <math.h>
int fp_enum(int n, const double *q, const double *t, double r2, int maxout, int *out, double *dist) {
    double cen[16], part[16];  /* part[i] = sum_{k>i} contributions */
    long c[16];
    int found = 0;
    int i = n - 1;
    part[n-1] = 0.0;
    cen[n-1] = t[n-1];
    double rem = r2 - part[n-1];
    double w = sqrt(rem / q[i*n+i]);
    long lo[16], hi[16];
    lo[i] = (long)ceil(cen[i] - w); hi[i] = (long)floor(cen[i] + w);
    c[i] = lo[i];
    while (1) {
        if (c[i] > hi[i]) {           /* exhausted this level: go up */
            i++;
            if (i >= n) break;
            c[i]++;
            continue;
        }
        double y = c[i] - cen[i];
        double p = part[i] + q[i*n+i] * y * y;
        if (p > r2) { c[i]++; continue; }   /* rounding guard */
        if (i == 0) {
            if (found < maxout) {
                for (int k = 0; k < n; k++) out[found*n+k] = (int)c[k];
                dist[found] = p;
            }
            found++;
            c[i]++;
            continue;
        }
        /* descend */
        int j = i - 1;
        part[j] = p;
        double s = t[j];
        for (int k = j+1; k < n; k++) s -= q[j*n+k] * (c[k] - t[k]);
        cen[j] = s;
        double rr = r2 - p; if (rr < 0) rr = 0;
        double ww = sqrt(rr / q[j*n+j]);
        lo[j] = (long)ceil(cen[j] - ww); hi[j] = (long)floor(cen[j] + ww);
        c[j] = lo[j];
        i = j;
    }
    return found;
}
