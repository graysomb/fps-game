#version 330

in vec3 vertexPosition;
in vec3 vertexNormal;
in vec2 vertexTexCoord;
in vec4 vertexColor;

uniform mat4 mvp;
uniform mat4 matModel;
uniform mat4 matNormal;
uniform mat4 matView;

out vec3 viewPosition;
out vec3 viewNormal;
out vec3 localPosition;
out vec2 faceUV;
out vec3 pigment;
flat out int surface;

void main() {
    surface = int(vertexTexCoord.x);
    viewPosition = (matView * matModel * vec4(vertexPosition, 1.0)).xyz;
    viewNormal = mat3(matView) * mat3(matNormal) * vertexNormal;
    localPosition = vertexPosition;
    faceUV = vec2(fract(vertexTexCoord.x) * 4.0, vertexTexCoord.y);
    pigment = vertexColor.rgb;
    gl_Position = mvp * vec4(vertexPosition, 1.0);
}
