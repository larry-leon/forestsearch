// For each independent integration coordinate t, the largest affine score
// traces the upper envelope of lines. Each surviving line owns one interval.
// The floor is a final constant line and loses exact ties to every candidate.
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

template<bool include_second>
static void integrate_regions(int states, int lines, int dimension, int nodes,
        const double *means, const double *offsets, const double *points,
        const double *slopes, const int *order, double *probs, double *first, double *second) {
    const double inf = std::numeric_limits<double>::infinity();
    const double norm = 1 / std::sqrt(2 * std::acos(-1.));
    const double inv_sqrt_2 = 1 / std::sqrt(2.);
    int axis = dimension - 1;
    std::vector<double> intercept(lines), start(lines + 1), outer(axis * axis);
    std::vector<int> hull(lines);
    for (int b = 0; b < nodes; ++b) {
        const double *y = points + b * axis;
        if (include_second)
            for (int i = 0; i < axis; ++i)
                for (int j = 0; j < axis; ++j) outer[i * axis + j] = y[i] * y[j];
        for (int n = 0; n < states; ++n) {
            for (int g = 0; g < lines; ++g)
                intercept[g] = means[n * lines + g] + offsets[b * lines + g];
            int count = 0;
            for (int s = 0; s < lines; ++s) {
                int g = order[s];
                bool dominated = false;
                double cross = -inf;
                while (count) {
                    int j = hull[count - 1];
                    if (slopes[g] == slopes[j]) {
                        if (intercept[g] < intercept[j] ||
                            (intercept[g] == intercept[j] && g > j)) {
                            dominated = true;
                            break;
                        }
                    } else {
                        cross = (intercept[j] - intercept[g]) / (slopes[g] - slopes[j]);
                        if (cross > start[count - 1]) break;
                    }
                    --count;
                }
                if (!dominated) {
                    start[count] = count ? cross : -inf;
                    hull[count++] = g;
                }
            }
            start[count] = inf;
            double left_tail = 0., left_pdf = 0., left_xpdf = 0.;
            for (int s = 0; s < count; ++s) {
                const double lo = start[s], hi = start[s + 1];
                const bool end = s + 1 == count;
                const double right_tail = end ? 0. : .5 * std::erfc(std::abs(hi) * inv_sqrt_2);
                const double right_pdf = end ? 0. : norm * std::exp(-.5 * hi * hi);
                const double right_xpdf = right_pdf == 0. ? 0. : hi * right_pdf;
                // Both extreme tails retain their Gaussian tail probabilities.
                const double p = hi <= 0. ? right_tail - left_tail :
                    (lo >= 0. ? left_tail - right_tail : 1. - left_tail - right_tail);
                const double mt = left_pdf - right_pdf;
                const double vt = p + left_xpdf - right_xpdf;
                int g = n * lines + hull[s];
                probs[g] += p;
                double *m = first + g * dimension;
                double *q = include_second ? second + g * dimension * dimension : nullptr;
                m[axis] += mt;
                if (include_second) q[axis * dimension + axis] += vt;
                for (int i = 0; i < axis; ++i) {
                    m[i] += p * y[i];
                    if (include_second) {
                        q[i * dimension + axis] += mt * y[i];
                        for (int j = 0; j < axis; ++j)
                            q[i * dimension + j] += p * outer[i * axis + j];
                    }
                }
                left_tail = right_tail; left_pdf = right_pdf; left_xpdf = right_xpdf;
            }
        }
    }
    if (!include_second) return;
    for (int g = 0; g < states * lines; ++g) {
        double *q = second + g * dimension * dimension;
        for (int i = 0; i < axis; ++i) q[axis * dimension + i] = q[i * dimension + axis];
    }
}

extern "C" void dina_region_moments(int states, int lines, int dimension, int nodes,
        const double *means, const double *offsets, const double *points,
        const double *slopes, const int *order, double *probs, double *first, double *second) {
    integrate_regions<true>(states, lines, dimension, nodes, means, offsets, points,
                            slopes, order, probs, first, second);
}

extern "C" void dina_region_first(int states, int lines, int dimension, int nodes,
        const double *means, const double *offsets, const double *points,
        const double *slopes, const int *order, double *probs, double *first) {
    integrate_regions<false>(states, lines, dimension, nodes, means, offsets, points,
                             slopes, order, probs, first, nullptr);
}
