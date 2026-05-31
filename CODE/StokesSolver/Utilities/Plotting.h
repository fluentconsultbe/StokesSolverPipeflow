#pragma once

#include "Fields.h"

#include <vector>
#include <string>
#include <fstream>

void setPixel(
    std::vector<unsigned char>& img, 
    int nx, int ny,
    int x, int y, 
    unsigned char r, unsigned char g, unsigned char b
    )
{
    if (x < 0 || x >= nx || y < 0 || y >= ny) return;

    int rowSize = (3 * nx + 3) & (~3);
    unsigned char* row = &img[(ny - 1 - y) * rowSize];

    row[ x * 3 + 0] = b;
    row[ x * 3 + 1] = g;
    row[ x * 3 + 2] = r;
}

void drawLine(
    std::vector<unsigned char>& img, 
    int nx, int ny,
    int x0, int y0, 
    int x1, int y1,
    unsigned char r, unsigned char g, unsigned char b)
{
    int dx = std::abs(x1 - x0), sx = x0 < x1 ? 1 : -1;
    int dy = -std::abs(y1 - y0), sy = y0 < y1 ? 1 : -1;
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

void drawArrow(
    std::vector<unsigned char>& img,
    int nx, int ny,
    int x0, int y0,
    int x1, int y1,
    unsigned char r, unsigned char g, unsigned char b,
    double headSize = 6.0
)
{
    // Draw main shaft
    drawLine(img, nx, ny, x0, y0, x1, y1, r, g, b);

    // Direction vector
    double dx = x1 - x0;
    double dy = y1 - y0;
    double len = std::sqrt(dx * dx + dy * dy);
    if (len < 1e-9) return;

    dx /= len;
    dy /= len;

    // Perpendicular vectors for arrowhead
    double px = -dy;
    double py = dx;

    // Arrowhead endpoints
    int hx1 = int(x1 - dx * headSize + px * (0.5 * headSize));
    int hy1 = int(y1 - dy * headSize + py * (0.5 * headSize));

    int hx2 = int(x1 - dx * headSize - px * (0.5 * headSize));
    int hy2 = int(y1 - dy * headSize - py * (0.5 * headSize));

    // Draw arrowhead lines
    drawLine(img, nx, ny, x1, y1, hx1, hy1, r, g, b);
    drawLine(img, nx, ny, x1, y1, hx2, hy2, r, g, b);
}


void writeBMP(
    const std::vector<unsigned char>& img,
    int nx, int ny,
    const std::string& filename
)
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

void writeVelocityVectorsBMP(
    const Field & u,
    const Field & v,
    const std::string& filename,
    int stride = 4,
    double arrowScale = 20.0,
    int outW = 1280,
    int outH = 720
    )
{
    int nx = u.nx;
    int ny = u.ny;

    // BMP row padding
    int rowSize = (3 * outW + 3) & (~3);
    int dataSize = rowSize * outH;

    std::vector<unsigned char> img(dataSize, 255); // white background

    // Scaling factors: CFD grid → output pixels
    double sx = double( outW - 1 ) / double( nx - 1 );
    double sy = double( outH - 1 ) / double( ny - 1 );

    for (int j = 0; j < ny; j += stride)
    {
        for (int i = 0; i < nx; i += stride)
        {
            // Take field value at i,j
            double ux = u( i, j );
            double vy = v( i, j );

            // Scale to unit length.
            double len = std::sqrt( ux * ux + vy * vy );
            if (len < 1e-12) continue;

            // Normalize to unit vector.
            ux /= len;
            vy /= len;

            // CFD → pixel coordinates
            
            int x0 = int( i * sx );
            int y0 = int( j * sy );

            int x1 = int( x0 + ux * arrowScale );
            int y1 = int( y0 + vy * arrowScale );

            drawArrow(img, outW, outH, x0, y0, x1, y1, 0, 0, 0);
            // drawLine( img, outW, outH, x0, y0, x1, y1, 0, 0, 0 );
        }
    }

    writeBMP( img, outW, outH, filename );
}

//void writeVelocityVectorsBMP(
//    const Field & u,
//    const Field & v,
//    const std::string& filename,
//    int stride = 4,
//    double arrowScale = 10.0
//)
//{
//    int nx = u.nx;
//    int ny = u.ny;
//
//    int rowSize = ( 3 * nx + 3 ) & ( ~3 );
//    int dataSize = rowSize * ny;
//
//    std::vector<unsigned char> img( dataSize, 255 ); // white background
//
//    for (int j = 0; j < ny; j += stride)
//    {
//        for (int i = 0; i < nx; i += stride)
//        {
//            double ux = u(i, j);
//            double vy = v(i, j);
//
//            double len = std::sqrt(ux * ux + vy * vy);
//            if ( len < 1e-12 ) continue;
//
//            ux /= len;
//            vy /= len;
//
//            int x0 = i;
//            int y0 = j;
//
//            int x1 = x0 + int( ux * arrowScale );
//            int y1 = y0 + int( vy * arrowScale );
//
//            drawLine(img, nx, ny, x0, y0, x1, y1, 0, 0, 0);
//        }
//    }
//
//    writeBMP(img, nx, ny, filename);
//}

void writeHeatmapBMP(const Field& f, const std::string& filename)
{
    int nx = f.nx;
    int ny = f.ny;

    // Find min/max
    double fmin = 1e30, fmax = -1e30;
    for (double v : f.data)
    {
        if (v < fmin) fmin = v;
        if (v > fmax) fmax = v;
    }

    int rowSize = (3 * nx + 3) & (~3);
    int dataSize = rowSize * ny;
    int fileSize = 54 + dataSize;

    std::vector<unsigned char> img(dataSize, 0);

    // Fill pixel data (bottom-up)
    for (int j = 0; j < ny; ++j)
    {
        unsigned char* row = &img[j * rowSize];

        for (int i = 0; i < nx; ++i)
        {
            double val = f(i, ny - 1 - j); // flip vertically
            double t = (val - fmin) / (fmax - fmin + 1e-12);

            // Simple blue→red colormap
            unsigned char r = (unsigned char)(255 * t);
            unsigned char g = 0;
            unsigned char b = (unsigned char)(255 * (1.0 - t));

            row[i * 3 + 0] = b;
            row[i * 3 + 1] = g;
            row[i * 3 + 2] = r;
        }
    }

    // Write BMP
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
