// Native ray-query version of the default studio. Coordinates are in metres.
// The emitters use the geometry and spectral radiances of STUDYO(HEYKEL) in
// src/cizici/studyo.ts, including the brighter inner 55% of each rectangle.
const float L_PI = 3.141592653589793;
const vec3 L_TARGET = vec3(0., -.01, .05);
const vec3 L_LUMA = vec3(.2126,.7152,.0722);
bool bodyFrame() { return pc.angles.w > -10.; }

struct Softbox { vec3 m,u,v,radiance; };

// Evaluating these unrotated boxes once avoids evaluating the 31-wavelength
// lamp spectra at every hit. Radiance = isikRengi(T) * E / cepheE.
const Softbox boxes[3] = Softbox[3](
    Softbox(vec3(-.660453262,.876597868,.733919373),
            vec3(.449587375,0.,.434161482), vec3(.497443663,.767921387,-.515117992),
            vec3(3.855444216,4.006788518,4.262967683)),
    Softbox(vec3(1.639823499,.429992377,.135939508),
            vec3(.094204721,0.,-1.797533163), vec3(-.310157211,1.159110992,-.016254651),
            vec3(.328273986,.341160282,.362972803)),
    Softbox(vec3(.969418971,.625586700,-.735020004),
            vec3(-.094398059,0.,-.116571894), vec3(-.246971818,.623704567,.199993835),
            vec3(3.063561222,3.124834453,3.226136126)));

Softbox studioLamp(int i) {
    float yaw = pc.angles.x;
    float rim = yaw > 0. ? yaw - 20.*min(1.,yaw/30.) : .825*yaw + .35*min(0.,yaw+60.);
    vec2 angle = radians(vec2(i==2 ? rim : (i==1 ? .85 : .8)*yaw,
                           vec3(.2,.5,1.)[i]*pc.angles.y));
    vec2 c=cos(angle), s=sin(angle);
    // don() rotates about x then y, keeping the lamp axes perpendicular.
    mat3 R=mat3(c.x,0.,-s.x, -s.x*s.y,c.y,-c.x*s.y, s.x*c.y,s.y,c.x*c.y);
    Softbox b=boxes[i];
    // Only the full-length camera has a floor and a wider studio. Enlarge
    // each emitter and its distance together to retain its angular size.
    float scale=bodyFrame() ? 2.15 : 1.;
    vec3 centre=L_TARGET + (bodyFrame() ? vec3(0.,.19*pc.angles.w,0.) : vec3(0.));
    return Softbox(centre + R*(b.m-L_TARGET)*scale, R*b.u*scale, R*b.v*scale, b.radiance);
}

// siper() in golge.wgsl. The black flag in front of the strip softbox
// tilts back above the cheekbone. It only clips rays to the rim lamp.
float stripFlag(vec3 p, vec3 u) {
    float edge=.052+.0008*max(0.,-pc.angles.x)+.6*max(0.,p.y-.02);
    return 1.-smoothstep(edge-.01,edge+.01,dot(normalize(u),L_TARGET-p));
}

// temel.wgsl: camera-facing curtain 1.5 m behind the subject. S.fon is
// divided by exposure in cizici.ts, before the lens and film operators.
vec3 studioBackdrop(vec3 o, vec3 d, vec3 forward, vec3 right, vec3 up) {
    float t = (dot(L_TARGET-o,forward)+1.5)/max(.05,dot(d,forward));
    vec3 q=o+t*d-L_TARGET;
    vec2 r=(vec2(dot(q,right),dot(q,up))-vec2(.44,-.144))/vec2(.74,.50);
    if(bodyFrame()) r=vec2(.7*r.x,.55*r.y+.48);
    return vec3(.974,1.,1.091)*(.0164+.0309*exp(-dot(r,r)))/pc.angles.z;
}
vec3 studioRoom(vec3 d) {
    return (6.3/pc.angles.z)*mix(vec3(.0204,.0199,.0192),vec3(.0329,.0345,.0378),
                                 smoothstep(0.,1.,-d.z));
}

// Differential solid angle and incident radiance for a uniform area sample.
// Progressive samples replace the browser's 4x4 / 4x2 / 2x4 shadow atlas.
vec3 lampSample(Softbox b, int i, vec2 xi, vec3 p, out vec3 L, out float dist) {
    vec2 uv=2.*xi-1.;
    vec3 delta=b.m-p+uv.x*b.u+uv.y*b.v;
    float d2=max(1e-10,dot(delta,delta));
    dist=sqrt(d2);
    L=delta/dist;
    float intensity=all(lessThan(abs(uv),vec2(.55))) ? 1. : .65;
    float dw=4.*max(0.,dot(cross(b.u,b.v),L))/d2;
    return b.radiance*(intensity*dw*(i==2 ? stripFlag(p,b.u) : 1.));
}

float lampVisibility(Surface s,vec3 L,float dist) {
    vec3 bias=s.ng*.00001;
    if (s.material==3u) {
        // The fibre model already accounts for light travelling through
        // this cylinder. Start on its illuminated side for TT and TRT.
        vec3 radial=L-dot(L,s.tangent)*s.tangent;
        if (dot(radial,s.ng)<0.) bias=.000135*radial*inversesqrt(max(1e-8,dot(radial,radial)));
    }
    return visibility(s.p+bias,L,dist);
}

// Direct diffuse at the first indirect hit. Draw one rectangle with
// probabilities proportional to HEYKEL's illuminances, then remap xi.y.
vec3 bounceLight(Surface s, vec2 xi) {
    float r=xi.y*1.27;
    int i=r<1. ? 0 : (r<1.13 ? 1 : 2);
    float probability=vec3(1.,.13,.14)[i];
    xi.y=(r-vec3(0.,1.,1.13)[i])/probability;
    vec3 L;
    float dist;
    vec3 E=lampSample(studioLamp(i),i,xi,s.p,L,dist);
    float nl=max(0.,dot(L,s.n));
    if (nl<=0. || E.g<=0.) return vec3(0.);
    return s.albedo*E*(nl*1.27/(L_PI*probability)*lampVisibility(s,L,dist));
}

float lightFresnel(float f0,float cosine) {
    float t=clamp(1.-cosine,0.,1.);
    return f0+(1.-f0)*t*t*t*t*t;
}

// GGX times the incident cosine, with correlated Smith masking. temel.wgsl.
float lightGGX(float nl,float nv,float nh,float alpha) {
    float a2=alpha*alpha;
    float d=nh*nh*(a2-1.)+1.;
    float g=.5/(nl*sqrt(a2+(1.-a2)*nv*nv)+nv*sqrt(a2+(1.-a2)*nl*nl));
    return a2/(L_PI*d*d)*g*nl;
}

// yuzey.wgsl: sebum, two lobe widths, dry shoulder falloff, and the
// independently sharpened specular normal. Deep furrows keep their slope.
struct Lobes { vec2 alpha; float share, f0; };
Lobes skinLobes(Surface s) {
    float oil=.5*smoothstep(.1,.9,s.oil);
    float a=.92*s.roughness*s.roughness;
    float share=mix(mix(.34+.3*s.oil,.8,oil),.95,s.film);
    float dry=smoothstep(.125,.155,-s.p.y);
    vec2 aa=vec2(a*(.92-.27*oil),min(a+.16,.7));
    return Lobes(clamp(aa+.1*dry,.01,.75),share,s.f0*(1.-.45*dry));
}

float skinGGX(Surface s,Lobes m,vec3 L,vec3 V,float temple) {
    vec3 slope=s.n-s.ng;
    float pe=mix(mix(1.6,1.15,s.film),1.,smoothstep(.08,.24,length(slope)));
    vec3 n=normalize(s.ng+slope*pe*(1.-.45*temple));
    float nl=dot(n,L);
    if (nl<=0.) return 0.;
    vec3 H=normalize(L+V);
    float nv=max(dot(n,V),.02), nh=clamp(dot(n,H),0.,1.);
    vec2 a=min(sqrt(m.alpha*m.alpha+.02*temple),vec2(.75));
    return lightFresnel(m.f0,dot(V,H))*mix(lightGGX(nl,nv,nh,a.y),
                                          lightGGX(nl,nv,nh,a.x),m.share);
}

// Ayva: sparse vellus scattering, limited at the silhouette by 40 mm
// curvature. The rendered strands take over below 70 microns per pixel.
float peachLight(float nl,float nv,float c) {
    float v=sqrt(nv*nv+.03), q=1.16-.8*c;
    float phase=.9*.84/(4.*L_PI*q*sqrt(q));
    return nl/(nl+v)*(1.-exp(-.02*(1./nl+1./v)))*phase;
}

vec4 skinRandom(ivec2 i) {
    uvec2 q=uvec2(i);
    uvec4 a=uvec4(q.x,q.x+1u,q.x,q.x+1u), b=uvec4(q.yy,q.yy+1u);
    uvec4 h=(a*0x9E3779B1u)^(b*0x85EBCA77u+0x27D4EB2Fu);
    h=((h^(h>>15u))*0x2C1B3C6Du)^(9u*0xC2B2AE3Du);
    return vec4(((h^(h>>13u))*0x297A2D39u)>>8u)/16777216.;
}
float skinNoise(vec2 p) {
    vec4 h=skinRandom(ivec2(floor(p)));
    vec2 f=fract(p);
    f=f*f*(3.-2.*f);
    return mix(mix(h.x,h.y,f.x),mix(h.z,h.w,f.x),f.y);
}
float peachCover(Surface s,float pixel,float nv) {
    vec2 p=s.uv*400.;
    float y=skinNoise(p*vec2(2.2,.7)+3.*skinNoise(p*.12));
    float k=skinNoise(p*.35+17.);
    float coverage=mix(1.,(.2+4.3*y*y*y)*(.25+1.5*k),clamp(1.4-pixel,0.,1.));
    float visible=min(smoothstep(.05,.07,pixel),
                      max(smoothstep(.07,.095,nv),smoothstep(.19,.23,pixel)));
    return coverage*visible*(1.-.75*smoothstep(.4,.8,s.oil));
}

// The broken band of highlights following the hairline. The coordinates,
// lobe and grain lengths below are the age-58 coefficients of alinYer,
// alinDoku and alinIsik in src/cizici/yuzey.wgsl.
float templeNoise(vec2 p,uint seed) {
    ivec2 i=ivec2(floor(p));
    vec2 f=fract(p), u=f*f*f*(f*(f*6.-15.)+10.);
    vec4 g;
    for(int k=0;k<4;++k) {
        ivec2 o=ivec2(k&1,k>>1);
        uvec2 c=uvec2(i+o);
        uint h=(c.x*0x9E3779B1u)^(c.y*0x85EBCA77u+0x27D4EB2Fu);
        h=((h^(h>>15u))*0x2C1B3C6Du)^(seed*0xC2B2AE3Du);
        float a=float(((h^(h>>13u))*0x297A2D39u)>>8u)*3.7450705e-7;
        g[k]=dot(vec2(cos(a),sin(a)),f-vec2(o));
    }
    return mix(mix(g.x,g.y,u.x),mix(g.z,g.w,u.x),u.y);
}
float templeBand(vec2 p) {
    if(p.x<222. || p.x>292. || p.y<264. || p.y>368.) return 0.;
    vec2 q=p-vec2(235.,318.), m=max(q,vec2(0.));
    float d=40.5-length(m)+2.*max(min(-q.x,6.-q.y),0.);
    float s=40.5*atan(m.x-.5*min(q.y,0.),m.y+4.)+min(q.x,0.)-min(q.y,0.);
    float a=s/40.5;
    float extent=smoothstep(-.349,.436,a)*(1.-smoothstep(.873,2.356,a));
    float e=d-4.6+smoothstep(3.,12.,d)*(3.*templeNoise(vec2(s/6.,d/3.),609u)
                                     +1.6*templeNoise(vec2(s/2.5,d/1.4),610u));
    vec3 g=vec3(min(e,0.)/7.5,max(e,0.)/6.3,max(e,0.)/23.);
    vec3 w=exp(-g*g);
    return extent*w.x*mix(w.y,w.z,.46);
}
float templeGrain(vec2 p,float pp,float band) {
    vec2 q=(p-vec2(250.,325.))/20.;
    vec4 m=vec4(q,q.x*q.x,q.x*q.y);
    vec4 n=vec4(q.y*q.y,m.z*q.x,m.z*q.y,m.w*q.y);
    float s=dot(m,vec4(12.33,-14.09,-1.27,-3.10))+dot(n,vec4(-1.77,.02,-.55,0.))+.57*n.x*q.y;
    float t=dot(m,vec4(17.69,14.89,1.89,1.85))+dot(n,vec4(2.86,-.13,-.56,-.87))+2.37*n.x*q.y;
    float g=templeNoise(vec2(s/2.2,t/1.2),617u), T=t+.5*g;
    float v=1.-smoothstep(.15,.5,pp), w=.6-.6*smoothstep(.2,.8,pp);
    float h=max(.72+1.9*(v*templeNoise(vec2(s/.60,T/.43),616u)
                      +w*templeNoise(vec2((s+.25*T)/1.4,(T-.25*s)/.8),618u)),0.);
    float k=mix(.05,.20,smoothstep(.15,1.15,band));
    float m2=1.4*(1.-smoothstep(.35,1.3,pp));
    float raw=k+(1.-k)*max(1.+m2*g,0.)*h*h/(.72*.72+.0467*1.9*1.9*(v*v+w*w));
    return max(mix(1.,raw,mix(.30,1.,smoothstep(.04,.38,band))),.03);
}
float templeLobe(vec3 N,vec3 V,vec3 p) {
    Softbox b=studioLamp(2);
    vec3 r=b.m-p;
    float u=max(length(r.xz),1e-4);
    float c=cos(.07), s=sin(.07);
    vec3 L=normalize(vec3((r.x*c+r.z*s)/u,r.y/u+.446,(r.z*c-r.x*s)/u));
    float nl=dot(N,L);
    if(nl<=0.) return 0.;
    float nh=clamp(dot(N,normalize(L+V)),0.,1.), nv=max(dot(N,V),.12);
    float a2=.43*.43, q=nh*nh*(a2-1.)+1.;
    float mask=(nv+sqrt(a2+(1.-a2)*nv*nv))*(nl+sqrt(a2+(1.-a2)*nl*nl)+1e-4);
    return 2.4*a2/(L_PI*q*q)*.0975*nl/mask*dot(b.radiance,L_LUMA)
           *(4.*length(b.u)*length(b.v))/dot(r,r);
}
void templeReflection(Surface s,vec3 V,float pixel,inout vec3 d,inout vec3 r) {
    vec2 p=400.*s.uv;
    float band=templeBand(p);
    if(band<=.004) return;
    float pp=pixel/sqrt(max(dot(s.ng,V),.12));
    float ek=.12*smoothstep(258.,268.,p.x)*smoothstep(312.,332.,p.y)
            *(1.-smoothstep(346.,360.,p.y));
    float scale=band*(1.-.9*smoothstep(.156,.60,normalize(pc.eye.xyz).x));
    float t=scale*templeGrain(p,pp,band)*(ek+templeLobe(normalize(mix(s.ng,s.n,.7)),V,s.p));
    t/=pow(1.+t*t*t/(1.6*1.6*1.6),1./3.);
    float k=1.-.20*smoothstep(0.,.22,scale*(ek+templeLobe(s.ng,V,s.p)));
    d*=k;
    r=r*k+t*vec3(1.,.995,.965);
}

// Measured nostril chart from yuzey.wgsl. This is attenuation along the
// nasal passage, in addition to visibility from the actual recess.
float nostril(vec2 uv) {
    vec2 p=400.*vec2(abs(uv.x-.5)-.02408,uv.y-.55117);
    float r=length(p);
    if (r>6.5) return 1.;
    const float radius[16]=float[16](5.,4.6,3.7,3.4,3.5,3.7,3.9,4.2,4.7,5.,4.7,3.9,3.4,3.2,3.3,3.8);
    float a=r==0. ? 0. : (atan(p.y,p.x)/(2.*L_PI)+1.)*16.;
    int i=int(floor(a));
    float path=16.*(.94-r/mix(radius[i%16],radius[(i+1)%16],fract(a)));
    float t=max(path-1.,0.)/2.6;
    return mix(.035,1.,exp(-t*sqrt(t)));
}

// golge.wgsl / gorus.wgsl measure the path in mm from the first surface
// visible to the lamp to the shaded point. Trace that path backwards from
// the lamp. Limiting it to the closest exit from the ear would allow light
// to pass through the rest of the skull on the shadow side.
float tissuePath(vec3 p,vec3 L,float dist) {
    rayQueryEXT ray;
    rayQueryInitializeEXT(ray,world,gl_RayFlagsOpaqueEXT,1u,p+dist*L,.000004,-L,dist);
    while(rayQueryProceedEXT(ray)) {}
    if(rayQueryGetIntersectionTypeEXT(ray,true)==gl_RayQueryCommittedIntersectionNoneEXT) return 0.;
    return max(0.,1000.*(dist-rayQueryGetIntersectionTEXT(ray,true)));
}
vec3 tissueTransmission(Surface s,vec3 L,float dist,float gn,bool ear) {
    float d=tissuePath(s.p,L,dist), g=abs(gn)*min(1.,1.4*s.thin);
    bool lip=s.p.y<-.042;
    vec3 deep;
    if(ear) {
        deep=vec3(.055,.013,.009)*exp(-.10*d)*smoothstep(2.,5.,d);
    } else if(lip) {
        deep=vec3(.085,.017,.015)*exp(-.96*(1.-exp(-d/8.)))*
             smoothstep(.3,2.,d)*(1.-smoothstep(15.,40.,d));
    } else {
        float gain=mix(.12,1.,clamp((s.thin-.94)/.05,0.,1.));
        deep=gain*vec3(.072,.0149,.0086)*exp(-.045*d)*smoothstep(4.,10.,d);
    }
    if(gn<0.) {
        if(ear && s.thin>1.004) {
            float wall=12.*clamp(2.-s.thin,0.,1.);
            float w=max(.55*wall,1.5);
            float e=wall/max(-gn,.35);
            deep+=vec3(.22,.085,.060)*exp(-vec3(.32,.95,1.05)*w)
                 *(1.-smoothstep(5.,7.,w))*(1.-smoothstep(10.5,12.,wall))
                 *(1.-smoothstep(e+3.,e+9.,d));
        } else if(!ear) {
            float w=max(d,lip?5.:4.);
            deep+=vec3(.47,.74,.40)*exp(-vec3(.89,2.27,3.)*w)*(1.-smoothstep(7.,9.,w));
        }
    }
    return (g/L_PI)*deep;
}

// Chiang's four fibre lobes as used by src/kil/kil.wgsl. We have actual
// triangles and ray hits, so sample the rectangular lights directly and
// apply the longitudinal model without its point-light angular broadening.
const float FIBRE_ETA=1.55;
float fibreFresnel(float c) {
    float g=sqrt(1.-(1.-c*c)/(FIBRE_ETA*FIBRE_ETA));
    float a=(FIBRE_ETA*c-g)/(FIBRE_ETA*c+g), b=(c-FIBRE_ETA*g)/(c+FIBRE_ETA*g);
    return .5*(a*a+b*b);
}
float fibreLogistic(float x,float width) {
    x=abs(x-2.*L_PI*round(x/(2.*L_PI)));
    float e=exp(-x/width), p=1./(1.+exp(-L_PI/width));
    return e/(width*(1.+e)*(1.+e)*(2.*p-1.));
}
float fibreLnI0(float x) {
    if (x>12.) return x-.5*log(2.*L_PI*x)+1./(8.*x)+1./(16.*x*x);
    float t=1., sum=1., q=.25*x*x;
    for (int i=1; i<16; ++i) {
        t*=q/float(i*i);
        sum+=t;
    }
    return log(sum);
}
float fibreM(float si,float ci,float so,float co,float v) {
    float e=fibreLnI0(ci*co/v)-si*so/v;
    if (v<=.1) return exp(e-1./v+.6931+log(.5/v));
    return exp(e)/(v*(exp(1./v)-exp(-1./v)));
}
vec4 fibreLongitudinal(float si,float ci,float so,float co,float grey) {
    const vec3 A=.0436*vec3(2.,-1.,-4.);
    const float bm=.18;
    const float sd=.726*bm+.812*bm*bm+3.7*pow(bm,20.);
    const float v=sd*sd;
    vec3 s=so*cos(A)-co*sin(A), c=abs(co*cos(A)+so*sin(A));
    return vec4(fibreM(si,ci,s.x,c.x,v),fibreM(si,ci,s.y,c.y,.25*v),
                fibreM(si,ci,s.z,c.z,4.*v),fibreM(si,ci,so,co,4.*v+.6*grey));
}

// Reflectance integrated by native/hair/colour.cpp PigmentTable for
// grey=0 and grey=1. Undo only this part of the vertex colour. The original
// root, tip, white beard and tuft variation remains in the gain.
float fibreAlbum(float sa,float grey) {
    const float lut[32]=float[32](
        1.,.92398417,.73239553,.50254893,.30071604,.15755036,.07244302,.02926123,
        .01039687,.00325852,.00091006,.00023306,.00004719,.00001078,.00001078,.00001078,
        1.,.92394853,.73238963,.50255340,.30069974,.15755625,.07243999,.02925687,
        .01039905,.00325878,.00090669,.00023454,.00005174,.00001319,.00001002,.00001002);
    float z=15.*sqrt(clamp(sa/8.,0.,1.));
    int j=min(14,int(z)), base=j+int(grey)*16;
    return mix(lut[base],lut[base+1],z-float(j));
}

struct Fibre {
    vec3 sigmaA, gain;
    float grey, width;
    bool beard;
};
Fibre fibreInit(Surface s) {
    // UV carries the two original pigments after boyTonu(). X below
    // zero marks a grey fibre, with (-1,0) reserved for peach fuzz and
    // values at or below -2 for the glinting white beard (akS).
    vec2 p=s.uv;
    bool fuzz=abs(p.x+1.)<1e-5 && abs(p.y)<1e-6;
    float grey=p.x<0. && !fuzz ? 1. : 0.;
    bool beard=p.x<=-2.;
    if (grey>0.) p.x=(beard?-2.:-1.)-p.x;
    vec3 sigmaA=fuzz ? vec3(.01,.015,.025) :
        p.x*vec3(.419,.697,1.37)+max(p.y,0.)*vec3(.187,.4,1.05)+max(-p.y,0.)*vec3(1.,1.04,1.12);
    vec3 album=vec3(fibreAlbum(sigmaA.x,grey),fibreAlbum(sigmaA.y,grey),fibreAlbum(sigmaA.z,grey));
    float b=mix(.3,.55,grey);
    float width=.6267*(.265*b+1.194*b*b+5.372*pow(b,22.));
    // hairReflectance explicitly removed the scale reflection from the
    // integrated colour. Restore it to both hemispherical estimates before
    // computing gains for the complete response (R, TT, TRT, remainder).
    // In dark melanin the transmitted blue component alone tends to zero.
    vec3 gain=mix(s.albedo,vec3(1.),s.f0)/mix(album,vec3(1.),s.f0);
    return Fibre(sigmaA,gain,grey,sqrt(width*width+.0091),beard);
}

vec3 fibreBSDF(Fibre f,vec3 T,vec3 L,vec3 V) {
    float si=clamp(dot(T,L),-.999,.999), so=clamp(dot(T,V),-.999,.999);
    float ci=sqrt(1.-si*si), co=sqrt(1.-so*so);
    vec3 Vd=(V-so*T)/co, Ld=(L-si*T)/ci;
    float phi=atan(dot(Ld,cross(T,Vd)),dot(Ld,Vd));
    vec4 M=fibreLongitudinal(si,ci,so,co,f.grey);
    float et=sqrt(FIBRE_ETA*FIBRE_ETA-so*so)/co;
    float ct=sqrt(1.-so*so/(FIBRE_ETA*FIBRE_ETA));
    vec3 sum=vec3(0.);
    // NpOrt across the projected width, using the original seven-point cap.
    for(int i=0;i<7;++i) {
        float h=(float(i)-3.)/3.5;
        float sg=h/et, gt=asin(sg), go=asin(h);
        vec3 tr=exp(f.sigmaA*(-2.*sqrt(1.-sg*sg)/ct));
        float F=fibreFresnel(co*sqrt(1.-h*h));
        vec3 a1=(1.-F)*(1.-F)*tr;
        vec3 a2=a1*tr*F;
        vec3 a3=a2*F*tr/max(1.-F*tr,vec3(1e-4));
        float oz=.42*f.grey*(1.-smoothstep(.5,.9,abs(h)));
        sum+=M.x*F*fibreLogistic(phi+2.*go,f.width)
            +M.y*(1.-oz)*a1*fibreLogistic(phi-(2.*gt-2.*go+L_PI),f.width)
            +M.z*a2*fibreLogistic(phi-(4.*gt-2.*go+2.*L_PI),f.width)
            +M.w*(a3+oz*a1)/(2.*L_PI);
    }
    vec3 intensity=sum/7.;
    if(f.beard) {
        float glint=(dot(T,normalize(L+V))+.04)/.16;
        intensity+=.09*exp(-glint*glint);
    }
    return f.gain*intensity;
}

// Two nonzero spherical harmonic bands of the fibre ambient in kil/ek.ts.
// Keep this dimmer than the room seen by skin. The lower hemisphere
// receives light from the cheek (K.deri), not the curtain.
vec3 fibreAmbient(vec3 n) {
    return (vec3(.0235,.02355,.02385)-(2./3.)*n.z*vec3(.0066,.0077,.0098))/pc.angles.z;
}
bool hit(vec3 o,vec3 d,float tMin,float tMax,uint mask,out Surface s);
vec3 fibreBelow(Surface s,vec3 V) {
    Surface below;
    if(hit(s.p,-V,.000004,.04,1u,below)) return below.ng;
    return s.ng;
}

// The specular lobe of a tear film is narrower than the area-light
// sampling grid. Intersect the reflection with the softboxes directly.
// gzYansiL/gzKutu in src/goz/goz.wgsl, using the mature eye calibration.
float eyeHash(ivec2 p) {
    uvec2 q=uvec2(p)*1664525u+1013904223u;
    q.x+=q.y*1664525u; q.y+=q.x*1664525u;
    q^=q>>16u; q.x+=q.y*1664525u;
    return float((q.x^(q.x>>16u))&0xffffffu)/16777215.;
}
float eyeNoise(vec2 p) {
    ivec2 i=ivec2(floor(p));
    vec2 a=fract(p); a=a*a*(3.-2.*a);
    return 2.*mix(mix(eyeHash(i), eyeHash(i+ivec2(1,0)),a.x),
                  mix(eyeHash(i+ivec2(0,1)),eyeHash(i+1),a.x),a.y)-1.;
}
float eyeBox(vec2 uv,vec2 width) {
    vec2 a=abs(uv);
    float ks=length(max(a-.62,vec2(0.)))/.38;
    float w=1.6*max(width.x,width.y);
    vec2 inner=1.-smoothstep(vec2(.25),vec2(.95),a);
    float grain=1.+.16*eyeNoise(uv*vec2(2.1,2.9)+17.)+.10*eyeNoise(uv*vec2(4.6,5.3)+41.);
    return (1.-smoothstep(1.-w,1.+w,ks))*(.65+.35*inner.x*inner.y)*grain;
}
vec3 eyeReflection(Surface s,vec3 V,float pixel) {
    vec3 r=reflect(-V,s.n);
    float side=sign(studioLamp(0).m.x);
    float angle=atan(pc.eye.x,max(pc.eye.z,.001))*side;
    float ky=1.75*max(0.,angle-.12), off=clamp(-(angle+.122),0.,.26);
    float shift=(ky+.67*(angle+.122)+.55*off)*side;
    vec3 r0=normalize(vec3(r.x*cos(shift)+r.z*sin(shift),
                       r.y+.3*min(1.,ky)+.10*smoothstep(0.,.17,off),
                       r.z*cos(shift)-r.x*sin(shift)));
    bool left=s.p.x>0.;
    float f=smoothstep(.02,.20,off);
    float kb=mix(left?1.12:1.,left?1.04:1.6,f);
    vec2 scale=vec2(kb,.5+.5*kb);
    vec2 position=vec2(-.55,.13)/scale+vec2(left?.17*(1.-f):0.,0.);
    vec3 result=vec3(0.);
    for(int i=0;i<3;++i) {
        Softbox b=studioLamp(i);
        vec3 plane=cross(b.u,b.v);
        vec3 ray=i==0?r0:r;
        float k=dot(ray,plane);
        if(k<=1e-6) continue;
        float t=dot(b.m-s.p,plane)/k;
        if(t<=0.) continue;
        vec3 h=s.p+t*ray-b.m;
        vec2 halfSize=vec2(length(b.u),length(b.v));
        vec2 uv=vec2(dot(h,b.u),dot(h,b.v))/halfSize;
        float a=i==0?.24:0.;
        uv=mat2(cos(a),sin(a),-sin(a),cos(a))*uv/halfSize;
        vec3 tint=vec3(1.);
        if(i==0) {
            uv=uv*vec2(left?1.46:1.28,1.40)*(1.+.9*min(1.,ky))/scale-position;
            tint=vec3(1.48,1.68,1.90)*(1.-.45*min(1.,ky))*mix(1.,.74,f);
        }
        vec2 w=clamp(s.roughness*s.roughness*t/halfSize,vec2(i==0?.08:.004),vec2(.9));
        float flux=mix(eyeBox(uv,w),eyeBox(uv,clamp(.12*t/halfSize,.004,.9)),.03);
        if(flux<=0.) continue;
        // Occlusion by the actual lid and lash geometry.
        result+=b.radiance*tint*flux*lampVisibility(s,r,t);
    }
    result*=mix(1.72,left?1.86:1.22,smoothstep(.09,.24,pixel));
    float c=clamp(dot(s.n,V),0.,1.);
    float g=sqrt(1.336*1.336-1.+c*c);
    float a=(g-c)/(g+c), b=(c*(g+c)-1.)/(c*(g-c)+1.);
    return (result+studioRoom(r))*(.5*a*a*(1.+b*b));
}

// giysi.wgsl: short cotton pile plus the yarn's dielectric reflection.
vec3 clothReflection(float nl,float nv,float nh,float vh,vec3 albedo,float alpha) {
    vec3 kr=mix(vec3(.055),.225*sqrt(albedo),.45);
    float pile=2.*max(1.-nh*nh,1e-4)/L_PI;
    return kr*(nl*pile/(4.*(nl+nv-nl*nv))+.5*lightFresnel(.045,vh)*lightGGX(nl,nv,nh,alpha)/.075);
}

void light(Surface s,vec3 V,vec2 xi,out vec3 diffuseLight,out vec3 specularLight) {
    diffuseLight=vec3(0.);
    specularLight=vec3(0.);
    float pixel=2000.*pc.up.w*distance(pc.eye.xyz,s.p)/float(pc.frame.z);
    if(s.material==5u) {
        specularLight=eyeReflection(s,V,pixel);
        return;
    }
    bool skin=s.material==8u || s.material==1u;
    bool mapped=s.material==8u;
    bool hair=s.material==3u;
    bool cloth=s.material==4u;
    bool wet=s.material==2u && s.roughness<.20;
    float nv=max(.02,dot(s.n,V));
    float gv=clamp(dot(s.ng,V),0.,1.);
    float alpha=max(.01,s.roughness*s.roughness);
    Lobes lobes=skinLobes(s);
    float peach=mapped ? peachCover(s,pixel,gv) : 0.;
    float temple=mapped ? 1.-smoothstep(.72,1.,length((400.*s.uv-vec2(272.,308.))/vec2(47.,72.))) : 0.;
    bool ear=mapped && s.thin>.5 && abs(s.uv.x-.5)>.2;
    vec3 through=vec3(0.), fibreN=vec3(0.), lower=vec3(0.);
    Fibre strand;
    if(hair) {
        strand=fibreInit(s);
        fibreN=fibreBelow(s,V);
        lower=fibreAmbient(fibreN);
    }
    if(wet && s.f0>0.) specularLight=eyeReflection(s,V,pixel)*(s.f0/.020686);
    for(int i=0;i<3;++i) {
        vec3 L;
        float dist;
        vec2 u=fract(xi+float(i)*vec2(.38196601125,.61803398875));
        vec3 E=lampSample(studioLamp(i),i,u,s.p,L,dist);
        float gn=dot(s.ng,L);
        if(E.g<=0.) continue;
        if(s.thin>.0001) through+=E*tissueTransmission(s,L,dist,gn,ear);
        if(!hair && gn<=0.) continue;
        if(ear) E*=mix(.75,1.,smoothstep(-.2,.02,L.x*sign(s.p.x)));
        E*=lampVisibility(s,L,dist);
        if(E.g<=0.) continue;
        if(hair) {
            specularLight+=E*fibreBSDF(strand,s.tangent,L,V);
            lower+=E*(max(dot(fibreN,L),0.)/L_PI);
            continue;
        }
        float nl=max(0.,dot(s.n,L));
        if(skin) {
            diffuseLight+=s.albedo*(E/L_PI)*(nl*(1.-lobes.f0));
            specularLight+=E*(skinGGX(s,lobes,L,V,i==2 ? temple : 0.)+
                              peach*peachLight(gn,gv,dot(L,-V)));
        } else if(nl>0.) {
            vec3 H=normalize(V+L);
            float nh=clamp(dot(s.n,H),0.,1.), vh=dot(V,H);
            if(cloth) {
                float wrap=max(0.,dot(normalize(s.ng+.35*L),L));
                diffuseLight+=s.albedo*(E/L_PI)*mix(nl,wrap,.14);
                specularLight+=E*clothReflection(nl,max(.04,nv),nh,vh,s.albedo,max(.42,alpha));
            } else {
                diffuseLight+=s.albedo*(E/L_PI)*nl;
                if(!wet && s.f0>0.) {
                    specularLight+=E*lightFresnel(s.f0,vh)*lightGGX(nl,nv,nh,alpha);
                }
            }
        }
    }
    if(hair) {
        vec3 upper=fibreAmbient(normalize(fibreN+.5*V));
        upper*=mix(vec3(1.),vec3(1.7,1.15,.9),clamp(.45-.9*fibreN.y,0.,1.));
        if(strand.beard) specularLight*=1.+.6*smoothstep(.2,.7,fibreN.x);
        diffuseLight=(strand.beard?.45:.5)*s.albedo*(upper+vec3(.381,.22,.159)*lower);
    }
    if(mapped) {
        if(ear) {
            through/=1.+12.*through.r;
            specularLight*=.3+.7*smoothstep(0.,.65,gv);
        }
        diffuseLight+=through;
        float cavity=nostril(s.uv);
        diffuseLight*=cavity;
        specularLight*=cavity;
        if(temple>0.) {
            float yd=max(dot(diffuseLight,L_LUMA),1e-5);
            float yp=max(dot(specularLight,L_LUMA),1e-6);
            float t=.065+.30*yd, a=max(yp-t,0.);
            float y=min(yp,t)+a/(1.+a/.22);
            vec3 tint=mix(vec3(1.),diffuseLight/yd,.25*smoothstep(0.,t,yp));
            specularLight*=mix(vec3(1.),(y/yp)*tint,temple);
        }
        templeReflection(s,V,pixel,diffuseLight,specularLight);
    }
}
