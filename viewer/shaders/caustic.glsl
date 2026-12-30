// src/goz/goz.wgsl gzIris. The relief, pigment, limbus, grey ring, pupil
// and AO are already part of the substrate in native/eyes/eyeball.cpp.
float irisRandom(ivec2 cell) {
    uvec2 q=uvec2(cell)*1664525u+1013904223u;
    q.x+=q.y*1664525u;
    q.y+=q.x*1664525u;
    q^=q>>16u;
    q.x+=q.y*1664525u;
    return float((q.x^(q.x>>16u))&0xffffffu)/16777215.;
}
float irisNoise(vec2 p) {
    ivec2 i=ivec2(floor(p));
    vec2 f=fract(p);
    f=f*f*(3.-2.*f);
    return 2.*mix(mix(irisRandom(i),irisRandom(i+ivec2(1,0)),f.x),
                  mix(irisRandom(i+ivec2(0,1)),irisRandom(i+1),f.x),f.y)-1.;
}

// Invert the quadratic meniscus from siviAg in native/eyes/lids.cpp.
// The first 7 rows of 192 vertices are preserved through trimming. Their
// middle control point lies exactly 0.03 mm below the upper rear margin.
vec2 lidControl(uint base,uint column) {
    uint i=13u*(base+column);
    return 2.*read2(i+13u*576u)-.5*(read2(i)+read2(i+13u*1152u))+vec2(0.,.00003);
}
float distanceToUpperLid(Surface iris,vec3 centre) {
    for(uint k=iris.meshIndex+1u;k<uint(meshes.length());++k) {
        uvec4 m=meshes[k];
        if(m.z!=2u || m.w<1344u || m.w>2688u) continue;
        if(distance(read3(13u*m.x),centre)>.025) continue;
        uint a=96u,b=191u;
        bool ascending=lidControl(m.x,a).x<lidControl(m.x,b).x;
        for(int i=0;i<7 && b-a>1u;++i) {
            uint c=(a+b)/2u;
            if((lidControl(m.x,c).x<iris.p.x)==ascending) a=c;
            else b=c;
        }
        vec2 l=lidControl(m.x,a),r=lidControl(m.x,b);
        float t=abs(r.x-l.x)>1e-9 ? clamp((iris.p.x-l.x)/(r.x-l.x),0.,1.) : 0.;
        return max(0.,1000.*(mix(l.y,r.y,t)-iris.p.y));
    }
    // No meniscus in a scene exported without the eyelid overlays.
    return 32.;
}

vec3 irisLight(Surface cap,Surface iris,vec3 r,vec2 xi) {
    uvec4 mesh=meshes[cap.meshIndex];
    // Use the diameters of the final corneal ring. The shading normals
    // include tear ripples and cannot be used as an optical reference.
    if(iris.material!=2u || iris.roughness<.5 || mesh.w<513u) {
        vec3 di,gi;
        light(iris,-r,xi,di,gi);
        return di;
    }
    if(iris.uv.y==0.) return iris.albedo;
    uint base=13u*(mesh.x+mesh.w-512u);
    vec3 X=normalize(read3(base)-read3(base+256u*13u));
    vec3 Y=normalize(read3(base+128u*13u)-read3(base+384u*13u));
    vec3 Z=normalize(cross(X,Y));
    mat3 frame=mat3(X,cross(Z,X),Z);
    vec3 centre=read3(13u*mesh.x)-.0126*Z;
    vec3 q=transpose(frame)*((iris.p-centre)*1000.);
    vec3 N=transpose(frame)*iris.n;
    float radius=length(q.xy);
    vec2 radial=radius>1e-6 ? q.xy/radius : vec2(1.,0.);
    vec3 camera=pc.eye.xyz-centre;
    vec3 key=studioLamp(0).m-centre;
    float side=sign(key.x);
    float psi=.6*max(0.,atan(camera.x,max(camera.z,.001))*side-.3);
    float cp=cos(psi),sp=-side*sin(psi);
    float front=clamp(psi/.3,0.,1.);
    float pixel=2000.*pc.up.w*length(camera)/float(pc.frame.z);
    vec3 irradiance=vec3(0.);
    for(int i=0;i<3;++i) {
        Softbox box=studioLamp(i);
        vec3 centreRay=box.m-centre;
        vec3 normal=normalize(cross(box.u,box.v));
        float area=length(box.u)*length(box.v);
        vec3 weighted=vec3(0.);
        float T=0.;
        // The original integrates four quadrants for the key and two
        // opposing quadrants for fill and rim. Progressive sampling inside
        // each stratum resolves shadows from the actual lids and lashes.
        int stepSize=i==0 ? 1 : 3;
        for(int j=0;j<4;j+=stepSize) {
            vec2 cell=vec2(j&1,j>>1);
            vec2 sampleUV=cell+fract(xi+float(j)*vec2(.381966,.618034))-1.;
            vec3 hv=centreRay+box.u*sampleUV.x+box.v*sampleUV.y;
            float r2=dot(hv,hv);
            vec3 l0=hv*inversesqrt(r2);
            vec3 worldL=i==0 ? vec3(l0.x*cp+l0.z*sp,l0.y,l0.z*cp-l0.x*sp) : l0;
            vec3 l=transpose(frame)*worldL;
            if(l.z<.03) continue;
            float Ed=area*abs(dot(normal,l0))/r2*float(1+stepSize)*.5;
            vec2 az=normalize(l.xy+vec2(1.e-5,0.));
            mat2 axis=mat2(az,vec2(-az.y,az.x));
            vec2 m=transpose(axis)*q.xy;
            float layer=(degrees(acos(min(1.,l.z)))/88.*15.+.5)/16.;
            vec3 k=textureLod(causticMap,vec3(m/12.8+.5,layer),0.).rgb;
            vec2 xy=axis*k.yz;
            float gr2=min(dot(xy,xy),36.);
            vec3 g=vec3(xy,12.6-gr2/(7.8+sqrt(7.8*7.8-.8*gr2)));
            vec3 entry=centre+.001*(frame*g);
            // Split the shadow query at the 9 mm boundary from hazir.wgsl.
            // The minimum transmitted fraction applies to the lids only.
            float lid=visibility(entry,worldL,.009);
            float faceVis=visibility(entry+worldL*.009,worldL,sqrt(r2)-.009);
            if(i==0) faceVis=mix(faceVis,max(faceVis,.6),front);
            float v=max(.13,lid)*Ed*k.x*(1.+.18*smoothstep(3.4,5.,radius)*
                    smoothstep(.1,.9,-dot(radial,az)));
            float root=.34*smoothstep(4.,5.6,radius)*Ed*l.z;
            T+=faceVis*(v+root);
            weighted+=faceVis*(unitOr(g-q,l)*v+l*root);
        }
        if(T<=0.) continue;
        vec3 incident=unitOr(weighted,vec3(0.,0.,1.));
        float slope=clamp(dot(N,incident),0.,1.)/max(incident.z,.35);
        float relief=1.;
        if(pixel<.08) {
            // Resolve the same short shadow path on the tessellated relief.
            float reach=.000266/max(.35,incident.z);
            relief=mix(.15,1.,visibility(iris.p+iris.ng*.000006,frame*incident,reach));
        }
        irradiance+=box.radiance*(.76*T*mix(1.,slope,.66)*relief);
    }
    vec2 keyAxis=normalize((transpose(frame)*normalize(key)).xy+vec2(1e-5,0.));
    float hl=smoothstep(3.,4.4,radius)*(1.-smoothstep(4.6,5.5,radius))*
             smoothstep(.35,1.,-dot(radial,keyAxis))*(.8+.5*irisNoise(q.xy*1.5+8.));
    float d=distanceToUpperLid(iris,centre);
    vec3 upper=(1.-vec3(.24,.31,.36)*exp(-d/1.9))*
               (1.-vec3(.42,.54,.60)*exp(-d*d/(1.25*1.25)));
    vec3 dim=vec3(.875,.87,.855)*(1.-vec3(.14,.26,.26)*exp(-d*d/9.))*
             (1.-vec3(.12,.12,.03)*(1.-smoothstep(-4.,.5,(iris.p.y-centre.y)*1000.)));
    return iris.albedo*upper*dim*(1.+hl*vec3(.34,.42,.42))*irradiance*(1./L_PI+.02);
}
