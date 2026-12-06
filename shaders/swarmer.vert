#version 330

in vec3 vertexPosition;

uniform mat4 mvp;

out vec2 localPosition;

void main() {
    localPosition = vertexPosition.xz;
    gl_Position = mvp * vec4(vertexPosition, 1.0);
}
