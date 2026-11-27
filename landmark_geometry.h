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
    return kind >= 0 && kind < 10 ? extent[kind] : 0;
}

static inline int landmark_bridge_floor_cells(int x)
{
    int a = abs(x);
    if (a <= 8) return 7;
    if (a >= 21) return 0;
    return (22-a)/2;
}

static inline int landmark_paint(int kind, int x, int y, int z)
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
    case 1: { /* Twin iron arch ribs support a level deck and its guardrails. */
        if (b > 2) break;
        if (a > 8) {
            int tread = landmark_bridge_floor_cells(x) - 1;
            if (y == tread) return LM_STEEL;
            if (y < tread && (b == 2 || x % 2 == 0)) return LM_ASH;
            break;
        }
        if (y == 6) return LM_STEEL;
        if (b == 2 && y >= 7) {
            int crown = 12 - a*a/12;
            if (y == 7 || (y >= crown-1 && y <= crown) ||
                (a % 3 == 0 && y < crown)) return LM_RUST;
        }
        if (y <= 5 && a >= 7) return LM_ASH;
        int underside = a < 2 ? 5 : a < 4 ? 4 : a < 5 ? 3 : a < 6 ? 2 : 0;
        if (b == 2 && y >= underside && y <= 5 &&
            (y <= underside + 1 || a % 2 == 0)) return LM_RUST;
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
    case 3: { /* Timber-framed plaster gables, overlapping roof, brick chimney. */
        if (x == 2 && z == 2 && y >= 7 && y <= 12) return LM_RUST;
        if (b <= 5 && a <= 5 && y == 10 - a) return LM_TILE;
        if (b <= 4 && a <= 4 && y == 9-a) return LM_TIMBER;
        if (a == 2 && z == 0 && y <= 7) return LM_TIMBER;
        if (a <= 4 && b <= 4 && (a == 4 || b == 4) && y < 10-a && !door) {
            if (a == 4 && b >= 1 && b <= 2 && y >= 2 && y <= 3) return LM_GLASS;
            if (a == 4 && b == 4) return LM_TIMBER;
            return !y || y == 5 || (b == 4 && a == 2) ? LM_TIMBER : LM_PLASTER;
        }
        break;
    }
    case 4: { /* Octagonal pavilion, copper lantern, alternating stone ribs. */
        if (y > 11 || door) break;
        int r = y < 5 ? 5 : y < 7 ? 4 : y == 7 ? 3 : y == 8 ? 2 : 1;
        int diagonal = r + (r+1)/2;
        if (edge > r || a+b > diagonal || (edge < r-1 && a+b < diagonal-1)) break;
        if (y >= 9) return LM_COPPER;
        return !y || a == 0 || b == 0 || a == b ? LM_LIMESTONE : LM_CREAM;
    }
    case 5: { /* Deep portico piers carry a short pediment in front of the rotunda. */
        if (z >= -7 && z <= -4 && a <= 4) {
            if (a <= 1 && y < 4) return LM_AIR;
            if (y >= 4 && y <= 5 + (4-a)/2) return y == 4 ? LM_LIMESTONE : LM_CREAM;
            if (y < 4 && (a >= 3 || (a == 2 && z == -6))) return LM_LIMESTONE;
        }
        int rear = abs(z-1), radius = y <= 4 ? 4 : 8-y;
        edge = a > rear ? a : rear;
        if (radius < 0 || edge > radius || a+rear > radius+2 || (a <= 1 && y < 4)) break;
        if (edge < radius-1 && a+rear < radius+1) break;
        return y > 4 ? LM_COPPER : y == 4 ? LM_CREAM : LM_LIMESTONE;
    }
    case 6: { /* Three arches on four-cell piers beneath a continuous channel. */
        if (a > 17 || b > 2 || y > 8) break;
        int offset = abs((a+5)%10-5);
        int soffit = offset < 3 ? 6-offset : 0;
        if (y < soffit || (y == 8 && b < 2)) break;
        if (y == 7 && b < 2) return LM_TURQUOISE;
        return y >= 7 || y == soffit ? LM_LIMESTONE : LM_SAND;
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
    case 8: { /* A helmeted bronze sentinel with braced elbows and a central passage. */
        if (a <= 1 && y < 4) break;
        if (a <= 2 && b <= 1 && y < 8) {
            if (y < 2) return LM_SLATE;
            return y == 3 || y == 5 ? LM_BRASS : LM_BRONZE;
        }
        if (y >= 6 && y < 8 && a == 3 && z == 0) return LM_BRONZE;
        if (y >= 8 && y < 10 && a <= 1 && b <= 1)
            return y == 8 && z == -1 ? LM_SLATE : LM_BRASS;
        if (y == 10 && x == 0 && b <= 1) return LM_RUST;
        break;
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
    for (int y = 0; y <= 23; ++y)
        for (int z = -7; z <= 7; ++z)
            for (int x = -20; x <= 20; ++x) {
                int paint = landmark_paint(kind, x, y, z);
                if (paint != LM_AIR && !cell(context, x, y, z, colors[paint])) return false;
            }
    return true;
}
#endif
