static inline int landmark_dome_shell(int a, int b, int y)
{
    int edge = a > b ? a : b;
    // Octagonal drum with arched windows, a ribbed stone cupola, and a copper lantern.
    if (a > 10 || b > 10 || y > 23) return LM_AIR;
    int radius = y < 9 ? 10 : y < 12 ? 9 : y < 14 ? 8 :
                 y < 16 ? 7 : y == 16 ? 6 : y == 17 ? 5 : y == 18 ? 4 : 2;
    int diagonal = radius + (radius+1)/2;
    if (edge > radius || a+b > diagonal) return LM_AIR;
    if (y < 7 && a <= 2) return LM_AIR;
    if ((y == 7 || y == 8) && a <= 1) return LM_AIR;
    if (y >= 20) {
        if (y == 23) return LM_BRASS;
        if (y == 20 || y == 22 || a == 2 || b == 2) return LM_COPPER;
        return LM_GLASS;
    }
    int rib = a <= 1 || b <= 1 || a == b;
    if (edge < radius-1-rib && a+b < diagonal-1-rib) return LM_AIR;
    if (y >= 3 && y <= 6 && a >= 8 && (b == 2 || (b == 3 && y < 6)))
        return LM_AIR;
    if (y == 0 || y == 8 || y == 9 || y == 18) return LM_LIMESTONE;
    return rib ? LM_LIMESTONE : LM_CREAM;
}

// Center paired fine cells on the centerline of the original authored cell.
static inline int landmark_classical(int kind, int x, int y, int z)
{
    int a = x <= 0 ? -x : x - 1;
    int b = z <= 0 ? -z : z - 1;
    int edge = a > b ? a : b;
    if (kind == 4) {
        int shell = landmark_dome_shell(a,b,y);
        if (shell != LM_AIR) return shell;
        // Carry the lantern on four piers, joined over the walk-through opening.
        if (a < 2 && y < 4) return LM_AIR;
        if (!((a < 5 && b < 6) || (a == b && a > 1))) return LM_AIR;
        for (int roof = y+1; roof <= 23; ++roof)
            if (landmark_dome_shell(a,b,roof) != LM_AIR) return LM_LIMESTONE;
        return LM_AIR;
    }
    if (kind == 5) {
        // Carved column shafts, a stepped triangular pediment and a banded copper rotunda.
        if (a > 8 || z < -14 || z > 11 || y > 17) return LM_AIR;
        if (a < 2 && y < 3) return LM_AIR;
        if (z <= -6) {
            int pier = abs(a-3) < abs(a-7) ? abs(a-3) : abs(a-7);
            if (y < 6 && (pier == 0 || (pier == 1 &&
                (y <= 1 || y == 5 || (z >= -12 && z <= -8)))))
                return y <= 1 || y == 5 ? LM_CREAM : LM_LIMESTONE;
            if (y >= 6 && y <= 7+(8-a)/2 && (z >= -10 || z <= -13 || y == 6))
                return y == 6 || y == 7+(8-a)/2 ? LM_CREAM : LM_OCHRE;
        }
        if (z < -7) return LM_AIR;
        int rear = z <= 2 ? 2-z : z-3;
        edge = a > rear ? a : rear;
        int radius = y <= 5 ? 8 : 8-(y-5)*8/12;
        int diagonal = radius+(radius+1)/2;
        if (edge > radius || a+rear > diagonal) return LM_AIR;
        if (edge < radius-2 && a+rear < diagonal-2 && (a > 3 || rear > 3))
            return LM_AIR;
        if (z >= 3 && a >= 6 && (rear == 2 || rear == 3) && y >= 2 && y <= 4)
            return LM_AIR;
        if (y > 5) return y == 13 || y >= 16 ? LM_BRASS : LM_COPPER;
        return y == 0 || y == 5 ? LM_CREAM : LM_LIMESTONE;
    }
    if (kind == 6) {
        // Rounded voussoirs, broad masonry piers, and raised lips on the aqueduct channel.
        if (a > 34 || b > 4 || y > 17) return LM_AIR;
        int arch = (a+10)%20-10;
        arch = abs(arch);
        const int soffit[] = {12,12,11,11,10,9,7};
        int opening = arch < 7 ? soffit[arch] : 0;
        if (y < opening) return LM_AIR;
        if (y > 14 && b < 3) return LM_AIR;
        if (y > 15 && b == 3) return LM_AIR;
        if (y == 14 && b < 3) return LM_TURQUOISE;
        if (y == 13 || y >= 15 || (arch < 7 && y <= opening+1))
            return arch <= 1 && y <= opening+1 ? LM_CREAM : LM_LIMESTONE;
        if (y < 10 && arch >= 7 && b == 4 && (arch == 7 || arch == 8) && y%4 != 0)
            return LM_AIR;
        return (a + (y%4 >= 2 ? 3 : 0))%7 == 0 && y%2 == 0 ? LM_OCHRE : LM_SAND;
    }
    return LM_AIR;
}
