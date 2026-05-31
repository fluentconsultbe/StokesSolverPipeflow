#pragma once

#include "Fields.h"

// Five-point Laplacian
double laplace(const Field& f, int i, int j)
{
    double h = f.dx; // assume dx = dy

    return (
        f(i + 1, j) +
        f(i - 1, j) +
        f(i, j + 1) +
        f(i, j - 1) -
        4.0 * f(i, j)
        ) / (h * h);
}


double divergence(const Field& u, const Field& v, int i, int j)
{
    double dx = u.dx;
    double dy = u.dy;

    double du_dx = (u(i + 1, j) - u(i - 1, j)) / (2.0 * dx);
    double dv_dy = (v(i, j + 1) - v(i, j - 1)) / (2.0 * dy);

    return du_dx + dv_dy;
}