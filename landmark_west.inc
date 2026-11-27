// Height of the clear opening above the ground in each approach arch.
static inline int bridge_arch_clearance(int a, int center, int radius, int height)
{
    int offset = abs(a - center);
    if (offset >= radius) return 0;
    return height - (height - 1) * offset * offset / (radius * radius);
}

// Mirrored cell pairs keep both halves of the enlarged footprint the same size.
static inline int landmark_west(int kind, int x, int y, int z, int base)
{
    int a = x <= 0 ? -x : x-1;
    int b = z <= 0 ? -z : z-1;
    switch (kind) {
    case 0: { /* Arrow slits, alternating ashlar courses and an arched gate. */
        if (a > 10 || b > 10 || y > 11) return LM_AIR;
        int slit = (a == 8 && b >= 9) || (b == 8 && a >= 9);
        if (slit && y >= 3 && y <= 5) return LM_AIR;
        if (b >= 6 && b <= 8 && a <= 3 && y < 10) {
            if (a >= 2 && y >= 11-a) return LM_LIMESTONE;
        }
        if (base && y < 10 && (y == 2 || y == 7)) return LM_ASH;
        if (base && y == 11 && (a+b)%2 == 0) return LM_LIMESTONE;
        return base;
    }
    case 1: { /* Riveted through-truss on stone piers with open approach arches. */
        if (a > 40 || b > 4 || y > 25) return LM_AIR;
        int deck = landmark_bridge_floor_cells(x);
        if (y < deck) {
            int clearance = a < 6 ? 11 - 9*a*a/36 : 0;
            if (y < clearance || y < bridge_arch_clearance(a,16,4,8) ||
                y < bridge_arch_clearance(a,26,4,5) || y < bridge_arch_clearance(a,33,2,2))
                return LM_AIR;
            if (y == deck-1) return b == 4 ? LM_RUST : a%4 == 0 ? LM_ASH : LM_STEEL;
            return y%4 == 0 ? LM_LIMESTONE : LM_ASH;
        }
        if (a >= 16) return LM_AIR;
        int crown = 25-a*a/25;
        if (y > crown) return LM_AIR;
        if (crown >= 20 && a%3 == 0 && y >= crown-1-b/2) return LM_STEEL;
        if (b >= 3 && (y >= crown-1 || a%3 == 0 || y == 15 || y%4 == 0))
            return y == crown && a%3 == 0 ? LM_BRASS : LM_RUST;
        return LM_AIR;
    }
    case 2: { /* Inset window bays, vertical mullions and bands at the setbacks. */
        int radius = y < 8 ? 8 : y < 16 ? 6 : y < 24 ? 4 : 2;
        int core = y < 30 && a <= radius && b <= radius &&
            ((a >= 2 && (b <= 1 || (a <= 3 && b < radius))) ||
             (y >= 6 && (b <= 1 || b == radius-1)) ||
             (y >= 16 && (b%2 == 0 || a == 0)));
        int edge = a > b ? a : b, lateral = a < b ? a : b;
        if ((!base || ((y%4 == 1 || y%4 == 2) && lateral%4 == 2 && edge > 2)) && !core) return LM_AIR;
        if (!base) return LM_STEEL;
        if (y == 29 || (base == LM_BRASS && lateral == 0)) return LM_BRASS;
        if (edge == lateral || y%4 == 0 || lateral%4 == 0) return LM_STEEL;
        return LM_GLASS;
    }
    case 3: { /* Half-timbered hall, tile gables and a freestanding brick flue. */
        if (a > 10 || b > 10 || y > 25) return LM_AIR;
        int roof = 18-a;
        if (x >= 5 && x <= 8 && z >= 1 && z <= 4 &&
            (x == 5 || x == 8 || z == 1 || z == 4))
            return y >= 24 || (y+x+z)%7 == 0 ? LM_ASH : LM_RUST;
        if (y == roof) return (z+y+12)%4 == 0 ? LM_RUST : LM_TILE;
        if (y == roof-1 && a%3 < 2) return LM_TIMBER;
        if (y >= roof) return LM_AIR;
        int side_wall = a >= 2 && a <= 9 && b <= 9 &&
            (((a == 2 || a == 9) && (b%4 < 3 || y < 3)) ||
             b >= 8 || b%3 == 1 || y < 2);
        int gable = (b == 8 || b == 9) && (a >= 2 || y >= 7);
        if (!side_wall && !gable) return LM_AIR;
        if (y < 2) return LM_ASH;
        if (y == 4 || y == 8 || a == b || (y+b)%6 == 0) return LM_TIMBER;
        if (a == 9 && b%4 < 2 && y >= 5 && y <= 7) return LM_GLASS;
        return LM_PLASTER;
    }
    default: return base;
    }
}
