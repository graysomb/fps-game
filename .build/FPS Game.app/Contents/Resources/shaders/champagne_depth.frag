#version 330
in vec3 eyePosition;
in vec3 eyeNormal;
in float foam;
uniform int thicknessPass;
uniform sampler2D sceneDepth;
uniform vec4 screen;
out vec4 finalColor;
void main(){
 float d=texture(sceneDepth,gl_FragCoord.xy/screen.xy).r*2-1;
 float solid=2*screen.z*screen.w/(screen.w+screen.z-d*(screen.w-screen.z));
 if(-eyePosition.z>solid+.015)discard;
 float thickness=.11*max(.1,abs(eyeNormal.z));
 finalColor=thicknessPass!=0?vec4(thickness,0,0,1):vec4(-eyePosition.z,foam,thickness,1);
}
