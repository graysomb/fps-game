#version 330

in vec2 fragTexCoord;
in vec4 fragColor;
out vec4 finalColor;
uniform float waterTime;

float hash(vec2 p) {
    vec3 q=fract(vec3(p.xyx)*0.1031);
    q+=dot(q,q.yzx+33.33);
    return fract((q.x+q.y)*q.z);
}

float noise(vec2 p) {
    vec2 i=floor(p), f=fract(p);
    f=f*f*(3.0-2.0*f);
    return mix(mix(hash(i),hash(i+vec2(1,0)),f.x),
               mix(hash(i+vec2(0,1)),hash(i+vec2(1,1)),f.x),f.y);
}

void main() {
    vec2 p=fragTexCoord;
    float t=waterTime;
    if(fragColor.r<0.4) {
        // Broad eddies carry thinner ribbons downstream. Slow bank water curls at the edges.
        vec2 flow=vec2(p.x,p.y+4.2*t);
        float eddy=noise(flow*vec2(.32,.20))+.45*noise(flow*.68);
        vec2 streak=flow*vec2(2.8,.75)+vec2(eddy*2.8,eddy);
        float ripples=noise(streak)+.35*noise(streak*2.6+vec2(0,t*.4));
        float chute=min(abs(p.x),abs(abs(p.x)-9.));
        float boil=exp(-chute*chute*.18-abs(p.y-22.6)*.19);
        float crossWave=noise(p*vec2(3.5,6.8)+vec2(t,-1.5*t)+eddy);
        float chop=noise(streak*5.2+crossWave);
        float foam=smoothstep(.91,1.16,ripples+.22*crossWave+.36*boil)*
                   (.3+.7*chop);
        vec3 base=mix(vec3(.085,.19,.22),vec3(.30,.48,.51),clamp(eddy*.85,0.,1.));
        vec3 surface=mix(base,vec3(.78,.85,.86),foam*(.60+.38*boil));
        float glints=smoothstep(.78,.93,crossWave+.14*ripples)*chop;
        finalColor=vec4(surface+vec3(.09,.10,.11)*glints+.045*ripples,1.);
    } else if(fragColor.r<.8) {
        float edge=noise(vec2(p.x*5.,p.y*2.-t*7.));
        if(abs(p.x)>.94+.06*edge) discard;
        vec2 flow=vec2(p.x*24.,p.y*.85-t*4.);
        float folds=noise(flow+vec2(.55*noise(flow*.3),0));
        float filaments=noise(flow*vec2(4.,2.2))*.32;
        vec3 sheet=mix(vec3(.36,.57,.61),vec3(.92,.96,.96),
                       smoothstep(.17,1.12,folds+filaments+.09*edge));
        finalColor=vec4(sheet,1.);
    } else {
        float mist=noise(p*vec2(7.,3.)+vec2(.3*t,-2.*t))*.65+
                   noise(p*vec2(16.,8.)+vec2(-t,-3.*t))*.35;
        float opacity=(1.-p.y)*(1.-smoothstep(.58,1.,abs(p.x)))*
                      smoothstep(.13,.65,mist-.37*p.y);
        if(opacity<.025) discard;
        finalColor=vec4(.80,.88,.89,opacity*.72);
    }
}
