#ifndef LANDMARK_GEOMETRY_H
#define LANDMARK_GEOMETRY_H

#include <stdlib.h>
#include <raylib.h>

enum LandmarkPaint {
    LM_AIR, LM_SLATE, LM_ASH, LM_LIMESTONE, LM_CREAM, LM_IRON, LM_RUST,
    LM_GLASS, LM_STEEL, LM_BRASS, LM_PLASTER, LM_TIMBER, LM_TILE, LM_COPPER,
    LM_TURQUOISE, LM_SAND, LM_OCHRE, LM_BRONZE
};

static inline int landmark_route_extent(int kind)
{
    const int extent[] = {9, 5, 6, 7, 7, 9, 4, 6, 5, 9};
    return kind >= 0 && kind < 10 ? 2 * extent[kind] : 0;
}

static inline int landmark_base_paint(int kind, int x, int y, int z)
{
    int a = abs(x), b = abs(z);
    int edge = a > b ? a : b;
    int door = a <= 1 && y < 5;
    switch (kind) {
    case 0: { /* Four corner turrets flank a crenellated wall and two gatehouses. */
        int dx = abs(a-4), dz = abs(b-4);
        if (dx <= 1 && dz <= 1 && (y < 4 || (y < 6 && dx == 1 && dz == 1)))
            return y == 3 || y == 5 || !y ? LM_ASH : LM_SLATE;
        if (a == 4 && b < 4 && (y < 3 || (y == 3 && b % 2 == 0)))
            return y == 3 || !y ? LM_ASH : LM_SLATE;
        if (b == 4 && a >= 2 && a < 4 && (y < 3 || (y == 3 && a % 2 == 0)))
            return LM_SLATE;
        if ((b == 4 || b == 3) && a == 2 && y < 6) return LM_SLATE;
        if ((b == 4 || b == 3) && a <= 1 && y == 5) return LM_ASH;
        break;
    }
    case 2: { /* Setback office tower with metal mullions and a stepped crown. */
        if (y > 14 || door) break;
        int r = y <= 3 ? 4 : y <= 7 ? 3 : y <= 11 ? 2 : 1;
        if (edge > r) break;
        int pier = a == 2 && b <= 2 && y < 10;
        if (!pier && (a < r-1 && b < r-1)) break;
        if (!pier && a != b && y < 8 && a+b < r+1 && !(b == 0 && y < 7)) break;
        if (r == 1 && a == 1 && b == 1 && y >= 12) break;
        if (y == 14) return LM_BRASS;
        if (!y || a == b || y == 4 || y == 8 || y == 12) return LM_STEEL;
        return LM_GLASS;
    }
    case 7: { /* Four stepped diagonal buttresses draw up into a brass needle. */
        if (y > 17 || door) break;
        int r = y <= 3 ? 4 : y <= 6 ? 3 : y <= 10 ? 2 : y <= 13 ? 1 : 0;
        if (edge > r) break;
        if (a == 2 && b <= 2 && y < 10) return LM_COPPER;
        if (a < r-1 && b < r-1) break;
        if (a != b && y < 8 && a+b < r+1) break;
        return y >= 13 ? LM_BRASS : a == b ? LM_TURQUOISE : LM_COPPER;
    }
    case 9: { /* Bond the two-course terraces at their chamfered corners. */
        int radius = 5 - (y <= 2 ? 0 : (y-1)/2);
        int diagonal = 2*radius - (radius+1)/2;
        if (radius < 0 || edge > radius || a+b > diagonal || (a <= 1 && y < 3)) break;
        if (edge < radius-1 && a+b < diagonal-1) break;
        return radius <= 1 ? LM_BRASS : y%2 ? LM_SAND : LM_OCHRE;
    }
    }
    return LM_AIR;
}

static inline int landmark_bridge_floor_cells(int x)
{
    int a = x <= 0 ? -x : x-1;
    return a <= 15 ? 14 : a > 40 ? 0 : (42-a)/2;
}

#include "landmark_west.inc"
#include "landmark_classical.inc"
#include "landmark_east.inc"

static inline int landmark_paint(int kind, int x, int y, int z)
{
    if (kind >= 4 && kind < 7) return landmark_classical(kind, x, y, z);
    int gx = x >= 0 ? x/2 : (x-1)/2;
    int gz = z >= 0 ? z/2 : (z-1)/2;
    int base = landmark_base_paint(kind, gx, y/2, gz);
    if (kind < 4) return landmark_west(kind, x, y, z, base);
    return landmark_east(kind, x, y, z, base);
}

static inline bool landmark_emit(int kind, void *context,
                                 bool (*cell)(void *, int, int, int, Color))
{
    static const Color colors[] = {
        {0}, {87, 100, 118, 255}, {148, 158, 170, 255}, {202, 185, 152, 255},
        {237, 224, 192, 255}, {76, 71, 70, 255}, {166, 69, 45, 255},
        {71, 144, 174, 255}, {105, 126, 137, 255}, {226, 175, 76, 255},
        {225, 195, 141, 255}, {96, 68, 53, 255}, {167, 75, 48, 255},
        {79, 128, 115, 255}, {108, 181, 165, 255}, {204, 163, 105, 255},
        {171, 127, 78, 255}, {135, 109, 69, 255}
    };
    for (int y = 0; y <= 47; ++y)
        for (int z = -14; z <= 15; ++z)
            for (int x = -40; x <= 41; ++x) {
                int paint = landmark_paint(kind, x, y, z);
                if (paint != LM_AIR && !cell(context, x, y, z, colors[paint])) return false;
            }
    return true;
}
#endif
