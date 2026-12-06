#version 330
in vec2 fragTexCoord;
uniform sampler2D texture0;
uniform sampler2D fluidDepth;
uniform sampler2D fluidThickness;
uniform sampler2D sceneDepth;
uniform vec4 settings;
out vec4 finalColor;
vec3 viewPosition(vec2 uv,float z){return vec3((uv*2-1)*vec2(settings.x,1)*settings.y*z,-z);}
void main(){
 vec4 base=texture(texture0,fragTexCoord),fluid=texture(fluidDepth,fragTexCoord);
 if(fluid.a<.5){finalColor=base;return;}
 float d=texture(sceneDepth,fragTexCoord).r*2-1;
 float solid=2*settings.z*settings.w/(settings.w+settings.z-d*(settings.w-settings.z));
 if(fluid.r>solid+.015){finalColor=base;return;}
 vec3 p=viewPosition(fragTexCoord,fluid.r);
 vec3 normal=normalize(cross(dFdx(p),dFdy(p)));if(normal.z<0)normal=-normal;
 float foam=clamp(fluid.g,0,1);
 float thick=texture(fluidThickness,fragTexCoord).r;
 float fresnel=pow(1-max(0,dot(normal,normalize(-p))),3);
 float diffuse=.65+.35*max(dot(normal,normalize(vec3(-.3,.8,.5))),0);
 float highlight=pow(max(dot(reflect(normalize(vec3(.3,-.8,-.5)),normal),normalize(-p)),0),45);
 vec3 yellow=vec3(1.0,.86,.35)*diffuse;
 vec3 white=vec3(.96,.98,1)*(.86+.14*diffuse);
 vec3 color=mix(yellow,white,foam)+vec3(highlight*.4+fresnel*.22);
 float alpha=mix(clamp(.16+thick*.8+fresnel*.2,.16,.52),.98,foam);
 finalColor=vec4(mix(base.rgb,color,alpha),1);
}
