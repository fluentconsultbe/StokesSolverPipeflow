#pragma once

struct Field
{
    int nx, ny;
    double dx, dy;
    std::vector<double> data;

    Field(int nx_, int ny_, double Lx, double Ly)
        : nx(nx_),
        ny(ny_),
        dx(Lx / (nx_ - 1)),
        dy(Ly / (ny_ - 1)),
        data(nx_* ny_, 0.0)
    {
    }

    double& operator()(int i, int j) { return data[j * nx + i]; }
    const double& operator()(int i, int j) const { return data[j * nx + i]; }
};
