// Fine-cell distances are mirrored around the seam between coordinates 0 and 1.
static inline int landmark_east(int kind, int x, int y, int z, int base)
{
    int a = x > 0 ? x - 1 : -x;
    int b = z > 0 ? z - 1 : -z;
    int edge = a > b ? a : b;
    if (kind == 7) {
        // Fluted copper lower piers, flying buttresses and an open belfry.
        if (b <= 1 && ((y >= 6 && y < 24 && a <= 2) ||
                       (y < 14 && a >= 3 && a <= 4))) return LM_COPPER;
        if (base == LM_AIR) return LM_AIR;
        if (y > 26 && y < 32 && a == 1 && b == 1) return LM_AIR;
        if (y > 3 && y < 12 && edge >= 6 && a + b == 10) return LM_AIR;
        if (y > 12 && y < 22 && a == 2 && b >= 3 && y % 5 != 0) return LM_AIR;
        if (y == 5 || y == 12 || y == 22 || y == 28) return LM_BRASS;
        if (a == b || a + b == 8) return LM_TURQUOISE;
        return base;
    }
    if (kind == 8) {
        // Flared greaves frame a passage under the breastplate. The pauldrons
        // and helmet taper to keep the upper mass over the legs.
        if (a > 6 || b > 2 || y > 21) return LM_AIR;
        if (y < 8) {
            if (a < 2 || a > 4 || (b == 2 && a == 4 && y >= 2)) return LM_AIR;
            if (y < 2) return LM_SLATE;
            return y == 2 || (y == 6 && a != 3) ? LM_BRASS : LM_BRONZE;
        }
        if (y == 8) {
            if ((a >= 2 && a <= 4 && b < 2) || (a < 2 && b == 0)) return LM_BRASS;
            return LM_AIR;
        }
        if (y < 15) {
            if (a > 4 && a <= 6 && b == 0 && y >= 11 && y < 14)
                return y == 12 ? LM_BRASS : LM_BRONZE;
            if (a > 4 || (b > 0 && !(a >= 2 && b == 1))) return LM_AIR;
            return y == 10 || (z <= 0 && a + y == 15) ? LM_BRASS : LM_BRONZE;
        }
        if (y < 17) {
            if (a <= 2 && (b == 0 || (a == 1 && b == 1))) return LM_BRASS;
            return LM_AIR;
        }
        if (y < 20) {
            if (a > 1 || (b > 0 && !(a == 0 && b == 1 && y == 17))) return LM_AIR;
            return y == 18 && z == 0 ? LM_SLATE : LM_BRASS;
        }
        return a == 0 && b == 0 ? LM_RUST : LM_AIR;
    }
    // The necropolis has stepped pilasters, recessed masonry joints, and a
    // gold keystone above each end of the processional tunnel.
    if (base == LM_AIR) return LM_AIR;
    if (y >= 7 && y % 4 == 1 && a == b && a >= 3) return LM_AIR;
    if (y >= 6 && y < 20 && y % 4 == 1 && (a+b) % 4 == 1 && edge > 3) return LM_AIR;
    if (y < 6 && a == 7 && b >= 9 && y % 3 != 0) return LM_AIR;
    if (y < 6 && b == 7 && a >= 9 && y % 3 != 0) return LM_AIR;
    if (a <= 1 && y == 6 && b >= 6) return LM_BRASS;
    if (y >= 4 && y % 4 == 3) return LM_LIMESTONE;
    if ((a + 2*b + 3*(y/2)) % 9 == 0 && base != LM_BRASS) return LM_OCHRE;
    return base;
}
