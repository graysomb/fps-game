#version 330

in vec2 localPosition;
uniform vec2 motion;
out vec4 finalColor;

void main() {
    vec2 p = localPosition;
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
}
