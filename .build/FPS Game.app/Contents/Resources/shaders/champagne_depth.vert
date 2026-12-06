#version 330
in vec3 vertexPosition;
in vec3 vertexNormal;
in mat4 instanceTransform;
uniform mat4 matView;
uniform mat4 matProjection;
out vec3 eyePosition;
out vec3 eyeNormal;
out float foam;
void main(){
 vec4 world=instanceTransform*vec4(vertexPosition,1);world.w=1;
 eyePosition=(matView*world).xyz;
 eyeNormal=normalize(mat3(matView)*mat3(instanceTransform)*vertexNormal);
 foam=instanceTransform[0][3];
 gl_Position=matProjection*vec4(eyePosition,1);
}
