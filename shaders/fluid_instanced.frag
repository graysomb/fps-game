#version 330

in vec3 fragPosition;
in vec3 fragNormal;

uniform vec3 viewPos;
uniform int uSurfaceMode;

out vec4 finalColor;
uniform float celebrationWhite;

void main()
{
    vec3 normal = normalize(fragNormal);
    vec3 viewDirection = normalize(viewPos - fragPosition);
    float fresnelBase = clamp(1.0 - dot(normal, viewDirection), 0.0, 1.0);
    float fresnel = fresnelBase * fresnelBase;
    float light = 0.35 + 0.65 * max(dot(normal, normalize(vec3(-0.35, 0.85, 0.4))), 0.0);
    vec3 deepColor = mix(vec3(0.035, 0.24, 0.52),vec3(.95,.96,1),celebrationWhite);
    vec3 rimColor = mix(vec3(0.42, 0.82, 1.0),vec3(1),celebrationWhite);
    light = mix(light, 0.75 + 0.25 * light, celebrationWhite);
    vec3 color = mix(deepColor * light, rimColor, fresnel * 0.75);
    float alpha = (uSurfaceMode != 0) ? (0.82 + 0.16 * fresnel) : 1.0;
    finalColor = vec4(color, alpha);
}
