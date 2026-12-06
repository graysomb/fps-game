#version 330
in vec2 fragTexCoord;
uniform sampler2D texture0;
out vec4 finalColor;

void main() {
    vec3 horizon = texture(texture0, fragTexCoord).rgb;
    vec3 zenith = vec3(0.29, 0.42, 0.55);
    finalColor = vec4(mix(zenith, horizon, smoothstep(0.0, 0.20, fragTexCoord.y)), 1.0);
}
