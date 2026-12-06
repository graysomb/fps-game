#version 330
in vec2 fragTexCoord;
in vec4 fragColor;
out vec4 finalColor;
uniform sampler2D texture0;
uniform vec4 colDiffuse;
uniform float progress;
uniform float fade;
uniform float seed;
void main(){
    vec4 rat=texture(texture0,fragTexCoord)*fragColor*colDiffuse;
    vec2 grid=fragTexCoord*vec2(22.0,26.0),cell=floor(grid);
    float order=fract(sin(dot(cell,vec2(12.9898,78.233))+seed)*43758.5453);
    float replaced=step(order,progress);
    vec2 p=(fract(grid)-.5)/vec2(.30,.40);
    float ring=1.0-smoothstep(.12,.32,abs(length(p)-.78));
    float slash=(1.0-smoothstep(.08,.19,abs(p.x+p.y*.55)))*step(length(p),.85);
    float glyph=max(ring,slash);
    if(progress>=1.0)replaced=1.0;
    if(progress<=0.0)replaced=0.0;
    vec4 zero=vec4(.005,.009,.014,rat.a*glyph*(1.0-fade));
    finalColor=mix(rat,zero,replaced);
}
