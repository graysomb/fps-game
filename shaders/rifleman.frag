#version 330

in vec3 normal;
in vec3 viewPosition;
in vec4 color;
flat in int surface;
flat in int paintChannel;

uniform mat4 matView;
uniform vec4 colDiffuse;
uniform vec4 statusTint;
uniform int emissionOnly;
uniform vec3 rolePalette[4];
out vec4 finalColor;

void main() {
    vec3 pigment = color.rgb;
    if (paintChannel > 0) {
        const float originalPeak[4] = float[4](220.0, 213.0, 255.0, 247.0);
        int channel = paintChannel - 1;
        float facet = max(pigment.r, max(pigment.g, pigment.b)) * 255.0 / originalPeak[channel];
        pigment = rolePalette[channel] * facet;
    }
    vec3 base = pigment * colDiffuse.rgb;
    vec3 n = normalize(normal);
    float key = max(dot(n, normalize(vec3(-0.4, 0.8, -0.5))), 0.0);
    float fill = max(dot(n, normalize(vec3(0.7, 0.35, 0.6))), 0.0);
    vec3 lit = base * (0.48 + 0.52 * key + 0.18 * fill);
    vec3 viewNormal = normalize(mat3(matView) * n);
    float rim = pow(1.0 - clamp(dot(viewNormal, normalize(-viewPosition)), 0.0, 1.0), 2.4);

    // The angular cyan face shield and the side-mounted status lights use separate gains.
    if (emissionOnly != 0) {
        if (surface == 0) discard;
        finalColor = vec4(base * (surface == 2 ? 0.88 : 0.40), 1.0);
        return;
    }
    if (surface == 1) lit = base * (0.68 + 0.28 * key) + pigment * rim * 0.37;
    if (surface == 2) lit = base * 1.24;
    lit = mix(lit, statusTint.rgb, statusTint.a * (0.15 + 0.47 * rim));
    float warning = smoothstep(0.72, 0.95, statusTint.a) * rim;
    lit += mix(statusTint.rgb, vec3(1.0), 0.35) * warning * 0.44;
    finalColor = vec4(lit, color.a * colDiffuse.a);
}
