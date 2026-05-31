#include <vector>
#include <cmath>
#include <iostream>
#include <fstream>
#include <string>

struct Field
{
    int nx, ny;
    double dx, dy;
    std::vector<double> data;

    Field(
        int nx_, 
        int ny_, 
        double Lx, 
        double Ly
        )
        : 
        nx(nx_), 
        ny(ny_),
        dx(Lx / (nx_ - 1)),
        dy(Ly / (ny_ - 1)),
        data(nx_* ny_, 0.0)
    {
    }

    double& operator()(int i, int j) { return data[j * nx + i]; }
    const double& operator()(int i, int j) const { return data[j * nx + i]; }
};

void setPixel(std::vector<unsigned char>& img, int nx, int ny,
    int x, int y, unsigned char r, unsigned char g, unsigned char b)
{
    if (x < 0 || x >= nx || y < 0 || y >= ny) return;

    int rowSize = (3 * nx + 3) & (~3);
    unsigned char* row = &img[(ny - 1 - y) * rowSize];

    row[x * 3 + 0] = b;
    row[x * 3 + 1] = g;
    row[x * 3 + 2] = r;
}


void drawLine(std::vector<unsigned char>& img, int nx, int ny,
    int x0, int y0, int x1, int y1,
    unsigned char r, unsigned char g, unsigned char b)
{
    int dx = abs(x1 - x0), sx = x0 < x1 ? 1 : -1;
    int dy = -abs(y1 - y0), sy = y0 < y1 ? 1 : -1;
    int err = dx + dy;

    while (true)
    {
        setPixel(img, nx, ny, x0, y0, r, g, b);
        if (x0 == x1 && y0 == y1) break;

        int e2 = 2 * err;
        if (e2 >= dy) { err += dy; x0 += sx; }
        if (e2 <= dx) { err += dx; y0 += sy; }
    }
}

void writeBMP(const std::vector<unsigned char>& img,
    int nx, int ny, const std::string& filename)
{
    int rowSize = (3 * nx + 3) & (~3);
    int dataSize = rowSize * ny;
    int fileSize = 54 + dataSize;

    std::ofstream out(filename, std::ios::binary);

    unsigned char header[54] = {
        'B','M',
        (unsigned char)(fileSize), (unsigned char)(fileSize >> 8),
        (unsigned char)(fileSize >> 16), (unsigned char)(fileSize >> 24),
        0,0, 0,0,
        54,0,0,0,
        40,0,0,0,
        (unsigned char)(nx), (unsigned char)(nx >> 8),
        (unsigned char)(nx >> 16), (unsigned char)(nx >> 24),
        (unsigned char)(ny), (unsigned char)(ny >> 8),
        (unsigned char)(ny >> 16), (unsigned char)(ny >> 24),
        1,0,
        24,0,
        0,0,0,0,
        (unsigned char)(dataSize), (unsigned char)(dataSize >> 8),
        (unsigned char)(dataSize >> 16), (unsigned char)(dataSize >> 24),
        0,0,0,0, 0,0,0,0,
        0,0,0,0, 0,0,0,0
    };

    out.write((char*)header, 54);
    out.write((char*)img.data(), dataSize);
}

void writeVelocityVectorsBMP(const Field& u, const Field& v,
    const std::string& filename,
    int stride = 6, double arrowScale = 12.0)
{
    int nx = u.nx;
    int ny = u.ny;

    int rowSize = (3 * nx + 3) & (~3);
    int dataSize = rowSize * ny;

    std::vector<unsigned char> img(dataSize, 255); // white background

    for (int j = 0; j < ny; j += stride)
    {
        for (int i = 0; i < nx; i += stride)
        {
            double ux = u(i, j);
            double vy = v(i, j);

            double len = std::sqrt(ux * ux + vy * vy);
            if (len < 1e-12) continue;

            // Normalize arrow direction
            ux /= len;
            vy /= len;

            int x0 = i;
            int y0 = j;

            int x1 = x0 + int(ux * arrowScale);
            int y1 = y0 + int(vy * arrowScale);

            drawLine(img, nx, ny, x0, y0, x1, y1, 0, 0, 0);
        }
    }

    writeBMP(img, nx, ny, filename);
}





void applyBC(
    Field & u,
    Field & v
    )
{
    int nx = u.nx, ny = u.ny;

    for ( int i = 0; i < nx; i++ )
    {
        // TOP aka LID
        if (i == 0 || i == nx - 1)
            u(i, ny - 1) = 0.0;   // corners
        else
            u(i, ny - 1) = 1.0;   // interior lid

        v( i, ny - 1) = 0.0;
    }

    for ( int i = 0; i < nx; i++ )
    {
        u( i, 0 ) = 0.0;
        v( i, 0 ) = 0.0;
    }

    for ( int j = 0; j < ny; j++ )
    {
        u( 0, j ) = 0.0;
        v( 0, j ) = 0.0;

        // Right-wall
        u( nx - 1, j ) = 0.0;
        v( nx - 1, j ) = 0.0;
    }
}

// Calculates a five-point stencil laplacian.
double laplace(
    const Field & f, 
    int i, 
    int j
    )
{
    double h = f.dx;

    return (
        f( i + 1, j) +
        f( i - 1, j) +
        f( i, j + 1) +
        f( i, j - 1) -
        4.0 * f(i, j)
        ) / ( h * h );
}

void normalizePressure(Field& p)
{
    double sum = 0.0;
    for (double val : p.data) sum += val;
    double mean = sum / p.data.size();
    for (double& val : p.data) val -= mean;
}

double divergence(
    const Field & u, 
    const Field & v, 
    int i, 
    int j
    )
{
    double dx = u.dx;
    double dy = u.dy;

    // Using central difference derivative.

    double du_dx = ( u( i + 1, j ) - u( i - 1, j ) ) / ( 2.0 * dx );
    double dv_dy = ( v( i, j + 1 ) - v( i, j - 1) ) / (2.0 * dy);

    return 
        du_dx + dv_dy;
}

double dpdx(const Field& p, int i, int j)
{
    return (p(i + 1, j) - p(i - 1, j)) / (2.0 * p.dx);
}

double dpdy(const Field& p, int i, int j)
{
    return (p(i, j + 1) - p(i, j - 1)) / (2.0 * p.dy);
}
double computeResidual(const Field& p, const Field& uStar, const Field& vStar, double dt)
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

double computeInteriorDivergence(const Field& u, const Field& v)
{
    double maxDiv = 0.0;

    for (int j = 2; j < u.ny - 2; ++j)
    {
        for (int i = 2; i < u.nx - 2; ++i)
        {
            double div = std::abs(divergence(u, v, i, j));
            if (div > maxDiv)
                maxDiv = div;
        }
    }

    return maxDiv;
}

double computeDivergenceResidual(
    const Field & u,
    const Field & v
    )
{

    double maxDiv = 0.0;

    int maxi, maxj = 0;

    for ( int j = 2; j < u.ny - 3; ++j )
    {
        for ( int i = 2; i < u.nx - 3; ++i )
        {
            double div = std::abs( divergence( u, v, i, j ) );

            if ( div > maxDiv )
            { 
                maxDiv = div;
                maxi = i;
                maxj = j;
            } 
        } 
    }

    std::cout << "max i: " << maxi << "max j: " << maxj << std::endl;;

    return
        maxDiv;
}

void solvePressurePoisson(
    Field & p,
    const Field & uStar,
    const Field & vStar,
    int iters,
    double dt
)
{
    // Open log file in append mode
    std::ofstream log( "poisson_residuals.txt", std::ios::app );

    static int round = 1;
    double h = p.dx;

    // -------------------------------
    // 1) Build RHS and enforce zero-mean
    // -------------------------------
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

    // -------------------------------
    // 2) Jacobi iterations
    // -------------------------------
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

        // -------------------------------
        // 3) Neumann BCs (dp/dn = 0)
        // -------------------------------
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

        // Swap buffers
        p.data.swap(pNew.data);
    }

    // -------------------------------
    // 4) Compute residual for logging
    // -------------------------------
    double res = computeResidual(p, uStar, vStar, dt);

    log << round << " " << res << "\n" << std::flush;
    // std::cout << "Poisson iter " << round << " residual = " << res << "\n";

    round++;

    // -------------------------------
    // 5) Normalize pressure (remove constant)
    // -------------------------------%
    normalizePressure(p);
}

int main()
{
    int nx = 64, ny = 64;
    double Lx = 1.0, Ly = 1.0;

    double Re = 100.0;
    double nu = 1.0 / Re;   // 0.01
    double dt = 1e-3;
    //double dt = 1e-2;

    Field 
        u(nx, ny, Lx, Ly),
        v(nx, ny, Lx, Ly),
        p(nx, ny, Lx, Ly);

    Field uStar(nx, ny, Lx, Ly);
    Field vStar(nx, ny, Lx, Ly);

    applyBC(u, v);

    int maxIter = 5000;
    for (int iter = 0; iter < maxIter; ++iter)
    {
        // 1. Enforce BCs on current velocity
        
        applyBC( u, v );

        // 2. Compute uStar, vStar

        for ( int j = 1; j < ny - 1; ++j )
        {
            for ( int i = 1; i < nx - 1; ++i )
            {
                double lap_u = laplace( u, i, j );
                double lap_v = laplace( v, i, j );
                
                // Forward-Euler of diffusion term.
                uStar( i, j ) = u( i, j ) + dt * nu * lap_u;
                vStar( i, j ) = v( i, j ) + dt * nu * lap_v;
            }
        }

        // 3. Apply BCs to uStar

        applyBC( uStar, vStar );

        solvePressurePoisson(p, uStar, vStar, 200, dt);

        for ( int j = 1; j < ny - 1; ++j )
        {
            for ( int i = 1; i < nx - 1; ++i )
            {
                u( i, j ) = uStar(i, j) - dt * dpdx(p, i, j);
                v( i, j ) = vStar(i, j) - dt * dpdy(p, i, j);
            }
        }

        

//         double R1 = computeDivergenceResidual(u, v);
        //std::cout << "Iter: " << iter
        //    << "   Max divergence before BC = " << R1 << std::endl;
        //
        //double R2 = computeDivergenceResidual(u, v);
        //std::cout << "Iter: " << iter
        //    <<% "   Max divergence after BC = " << R2 << std::endl;
        

        if ( iter % 200 == 0 )
        {
            //computeInteriorDivergence
            double R = computeDivergenceResidual(u, v);
            // %%double R = computeInteriorDivergence(u, v);
            std::cout << "Iter: " << iter
                << "   Max divergence = " << R << std::endl;

            //##if (iter % 200 == 0)
            //{
            //riteBMP(p, "pressure_" + std::to_string(iter) + ".bmp"); (p, "pressure_" + std::to_string(iter) + ".ppm");
            //writeBMP(u, "x_" + std::to_string(iter) + ".bmp"); (p, "pressure_" + std::to_string(iter) + ".ppm");
            //writeBMP(v, "y_" + std::to_string(iter) + ".bmp"); (p, "pressure_" + std::to_string(iter) + ".ppm");
            //}
            // 
            //}
            //writeVelocityVectorsBMP(u, v, "vel_vectors_" + std::to_string(iter) + ".bmp");
            writeVelocityVectorsBMP(u, v, "vel_" + std::to_string(iter) + ".bmp");
        }

        //applyBC(u, v);
    }

    std::cout << "Done.\n";
    return 0;
}
