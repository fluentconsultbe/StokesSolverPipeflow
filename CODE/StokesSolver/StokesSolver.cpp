#include <vector>
#include <cmath>
#include <iostream>
#include <fstream>
#include <string>

#include "Utilities/Fields.h"
#include "Utilities/operators.h"
#include "Utilities/Plotting.h"

void normalizePressure(
    Field& p
    )
{
    double sum = 0.0;
    for (double val : p.data) sum += val;
    double mean = sum / p.data.size();
    for (double& val : p.data) val -= mean;
}


double dpdx(
    const Field& p, 
    int i, 
    int j)
{
    return (p(i + 1, j) - p(i - 1, j)) / (2.0 * p.dx);
}

double dpdy(const Field& p, int i, int j)
{
    return (p(i, j + 1) - p(i, j - 1)) / (2.0 * p.dy);
}

double computeResidual(
    const Field& p, 
    const Field& uStar, const Field& vStar, double dt)
{
    double res = 0.0;
    double h = p.dx;

    for (int j = 1; j < p.ny - 1; ++j)
    {
        for (int i = 1; i < p.nx - 1; ++i)
        {
            double lap =
                (p(i + 1, j) - 2 * p(i, j) + p(i - 1, j)) / (h * h) +
                (p(i, j + 1) - 2 * p(i, j) + p(i, j - 1)) / (h * h);

            double rhs = (1.0 / dt) * divergence(uStar, vStar, i, j);

            double r = lap - rhs;
            res += r * r;
        }
    }

    return std::sqrt(res);
}

double computeDivergenceResidual(const Field& u, const Field& v)
{
    double maxDiv = 0.0;
    int maxi = 0, maxj = 0;

    for (int j = 2; j < u.ny - 3; ++j)
    {
        for (int i = 2; i < u.nx - 3; ++i)
        {
            double div = std::abs(divergence(u, v, i, j));
            if (div > maxDiv)
            {
                maxDiv = div;
                maxi = i;
                maxj = j;
            }
        }
    }

    std::cout << "max i: " << maxi << "  max j: " << maxj << std::endl;
    return maxDiv;
}

// Pipe-flow BCs: no-slip walls, imposed pressure gradient
void applyBC_pipe(
    Field & u, 
    Field & v, 
    Field & p
    )
{
    int nx = u.nx, ny = u.ny;

    // No-slip top and bottom walls

    for ( int i = 0; i < nx; ++i )
    {
        // Bottom
        u( i, 0 ) = 0.0;
        v( i, 0 ) = 0.0;

        // Top
        u( i, ny - 1 ) = 0.0;
        v( i, ny - 1 ) = 0.0;
    }

    // No-slip left/right walls ( Rectangular pipe )
    
    for ( int j = 0; j < ny; ++j )
    {
        u( 0, j ) = 0.001;
        v( 0, j ) = 0.000;

        p( nx - 1, j ) = 0.0;
        p( nx - 1, j ) = 0.0;
    }

    // Driving pressure gradient dp/dx = -G

    // double G = 1.0; // magnitude of pressure gradient
    
    //for ( int j = 0; j < ny; ++j )
    //{
    //    // Inlet: p(0) = p(1) + G*dx  (so dp/dx ≈ -G)

    //    p( 0, j ) = p( 1, j ) + G * u.dx;

    //    // Outlet: Neumann dp/dx = 0
    //    
    //    p( nx - 1, j ) = p( nx - 2, j );
    //}
}

void solvePressurePoisson(
    Field& p,
    const Field& uStar,
    const Field& vStar,
    int iters,
    double dt
)
{
    std::ofstream log( "poisson_residuals.txt", std::ios::app);

    static int round = 1;
    double h = p.dx;

    Field rhsField(p.nx, p.ny, p.dx, p.dy);
    double sum = 0.0;
    int count = 0;

    for (int j = 1; j < p.ny - 1; ++j)
    {
        for (int i = 1; i < p.nx - 1; ++i)
        {
            double rhs = (1.0 / dt) * divergence(uStar, vStar, i, j);
            rhsField(i, j) = rhs;
            sum += rhs;
            ++count;
        }
    }

    double mean = sum / count;

    for (int j = 1; j < p.ny - 1; ++j)
    {
        for (int i = 1; i < p.nx - 1; ++i)
        {
            rhsField(i, j) -= mean;
        }
    }

    Field pNew = p;

    for (int it = 0; it < iters; ++it)
    {
        for (int j = 1; j < p.ny - 1; ++j)
        {
            for (int i = 1; i < p.nx - 1; ++i)
            {
                double rhs = rhsField(i, j);

                pNew(i, j) = 0.25 * (
                    p(i + 1, j) +
                    p(i - 1, j) +
                    p(i, j + 1) +
                    p(i, j - 1) -
                    h * h * rhs
                    );
            }
        }

        // Neumann BCs for p on boundaries
        for (int i = 0; i < p.nx; ++i)
        {
            pNew(i, 0) = pNew(i, 1);
            pNew(i, p.ny - 1) = pNew(i, p.ny - 2);
        }

        for (int j = 0; j < p.ny; ++j)
        {
            pNew(0, j) = pNew(1, j);
            pNew(p.nx - 1, j) = pNew(p.nx - 2, j);
        }

        p.data.swap(pNew.data);
    }

    double res = computeResidual(p, uStar, vStar, dt);
    log << round << " " << res << "\n" << std::flush;
    ++round;

    normalizePressure(p);
}

int main()
{
    int nx = 64, ny = 64;
    double Lx = 4.0;  // pipe length
    double Ly = 1.0;  // pipe height

    double Re = 1.0;  // creeping flow (Stokes)
    double nu = 1.0 / Re;
    double dt = 1e-3;

    Field u(nx, ny, Lx, Ly);
    Field v(nx, ny, Lx, Ly);
    Field p(nx, ny, Lx, Ly);

    Field uStar(nx, ny, Lx, Ly);
    Field vStar(nx, ny, Lx, Ly);

    applyBC_pipe(u, v, p);

    int maxIter = 5000;
    for ( int iter = 0; iter < maxIter; ++iter )
    {
        applyBC_pipe( u, v, p );

        writeVelocityVectorsBMP(u, v, "bollocks.bmp", 4, 10);
        
        // 1. Diffusion-only predictor (Stokes)
        for ( int j = 1; j < ny - 1; ++j )
        {
            for ( int i = 1; i < nx - 1; ++i )
            {
                double lap_u = laplace( u, i, j);
                double lap_v = laplace( v, i, j);

                uStar(i, j) = u(i, j) + dt * nu * lap_u;
                vStar(i, j) = v(i, j) + dt * nu * lap_v;
            }

            writeVelocityVectorsBMP( uStar, vStar, "bollocks.bmp",4,10);
        }

        applyBC_pipe(uStar, vStar, p);

        // 2. Pressure Poisson
        solvePressurePoisson(p, uStar, vStar, 200, dt);

        // 3. Projection
        for (int j = 1; j < ny - 1; ++j)
        {
            for (int i = 1; i < nx - 1; ++i)
            {
                u(i, j) = uStar(i, j) - dt * dpdx(p, i, j);
                v(i, j) = vStar(i, j) - dt * dpdy(p, i, j);
            }
        }

        applyBC_pipe(u, v, p);

        if (iter % 200 == 0)
        {
            double R = computeDivergenceResidual(u, v);
            std::cout << "Iter: " << iter
                << "   Max divergence = " << R << std::endl;

            writeVelocityVectorsBMP(u, v, "pipe_vel_" + std::to_string(iter) + ".bmp");
        }
    }

    std::cout << "Done.\n";
    return 0;
}
