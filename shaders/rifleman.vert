#version 330

in vec3 vertexPosition;
in vec3 vertexNormal;
in vec4 vertexColor;
in vec2 vertexTexCoord;

uniform mat4 mvp;
uniform mat4 matNormal;
uniform mat4 matModel;
uniform mat4 matView;

out vec3 normal;
out vec3 viewPosition;
out vec4 color;
flat out int surface;
flat out int paintChannel;

void main() {
    normal = normalize(vec3(matNormal * vec4(vertexNormal, 0.0)));
    viewPosition = (matView * matModel * vec4(vertexPosition, 1.0)).xyz;
    color = vertexColor;
    surface = int(vertexTexCoord.x);
    paintChannel = int(vertexTexCoord.y);
    gl_Position = mvp * vec4(vertexPosition, 1.0);
}
