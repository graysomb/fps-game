#version 330

in vec3 viewPosition;
in vec3 viewNormal;
in vec3 localPosition;
in vec2 faceUV;
in vec3 pigment;
flat in int surface;

uniform vec2 motion;
uniform vec4 statusTint;
out vec4 finalColor;

float highlight(vec3 n, vec3 eye, vec3 light, float tightness) {
    return pow(max(dot(n, normalize(light + eye)), 0.0), tightness);
}

void main() {
    if (surface == 0) {
        vec2 p = localPosition.xz;
        float center = 0.016 * sin(p.y * 24.0 - motion.x * 4.5);
        float body = length(vec2((p.x - center) / 0.206, (p.y + 0.048) / 0.289));
        float tail = length(vec2((p.x + 0.029 * sin(p.y * 14.0)) / 0.092,
                                 (p.y - 0.205) / mix(0.178, 0.288, motion.y)));
        float seam = max(0.21 - abs(body - tail), 0.0);
        float edge = min(body, tail) - seam * seam * 1.19;
        edge += 0.066 * sin(p.y * 30.0 + p.x * 22.0) * sin(p.y * 17.0 - motion.x * 3.0);
        float width = max(fwidth(edge), 0.012);
        float alpha = 0.91 * (1.0 - smoothstep(1.0 - width, 1.0 + width, edge));
        if (alpha <= 0.0) discard;
        float ripple = 0.5 + 0.5 * sin(p.y * 57.0 + p.x * 13.0 - motion.x * 7.0);
        float sheen = (1.0 - smoothstep(0.014, 0.095, abs(edge - 0.81))) * pow(ripple, 4.0);
        vec3 gel = mix(vec3(0.16, 0.033, 0.071), vec3(0.34, 0.060, 0.105), smoothstep(0.22, 1.0, edge));
        gel += vec3(0.47, 0.24, 0.28) * sheen;
        finalColor = vec4(gel, alpha);
        return;
    }

    vec3 n = normalize(viewNormal);
    vec3 key = normalize(vec3(-0.53, 0.78, 0.47));
    if (surface == 3) {
        finalColor = vec4(pigment * (0.68 + 0.32 * max(dot(n, key), 0.0)), 1.0);
        return;
    }

    vec3 eye = normalize(-viewPosition);
    vec3 fill = normalize(vec3(0.71, 0.40, -0.45));
    float light = 0.43 + 0.48 * max(dot(n, key), 0.0) + 0.16 * max(dot(n, fill), 0.0);
    float rim = pow(1.0 - clamp(dot(n, eye), 0.0, 1.0), 2.4);
    vec3 paint = pigment * light;

    vec2 edgeUV = min(faceUV, 1.0 - faceUV);
    float edge = min(edgeUV.x, edgeUV.y);
    float width = max(fwidth(edge), 0.002);
    float rimBand = 1.0 - smoothstep(0.022 - width, 0.022 + width, edge);
    float voxel = fract(sin(dot(floor(localPosition * 106.0), vec3(17.7, 48.1, 27.3))) * 43758.54);
    paint *= 0.94 + 0.09 * voxel;
    paint = mix(paint, vec3(0.62, 0.52, 0.45) * light, rimBand * smoothstep(0.50, 0.93, voxel) * 0.56);
    paint += vec3(0.25, 0.20, 0.16) * highlight(n, eye, key, 30.0) * 0.27;

    paint = mix(paint, statusTint.rgb, statusTint.a * (0.12 + 0.45 * rim));
    // Carry the old shield's bright lower band across the new surface.
    float band = 1.0 - smoothstep(0.009, 0.017, abs(localPosition.y + 0.061));
    paint += statusTint.rgb * band * smoothstep(0.63, 0.93, statusTint.a) * 0.78;
    finalColor = vec4(paint, 1.0);
}
