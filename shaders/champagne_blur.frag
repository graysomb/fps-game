#version 330
in vec2 fragTexCoord;
uniform sampler2D texture0;
uniform vec2 axis;
out vec4 finalColor;
void main(){
 vec4 center=texture(texture0,fragTexCoord);
 if(center.a<.5){finalColor=vec4(0);return;}
 vec4 sum=vec4(0);float weight=0;
 for(int i=-4;i<=4;i++){
  vec4 v=texture(texture0,fragTexCoord+axis*float(i));
  float delta=(v.r-center.r)/.10;
  float w=exp(-float(i*i)/8.0-delta*delta*2)*step(.5,v.a);
  sum+=v*w;weight+=w;
 }
 finalColor=sum/max(weight,.00001);finalColor.a=1;
}
