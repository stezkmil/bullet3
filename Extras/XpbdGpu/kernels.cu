// Contact/TGS integration adapted from PhysX softBodyGM.cu/deformableUtils.cuh.
// Copyright (c) 2001-2004 NovodeX AG. All rights reserved.
// Copyright (c) 2004-2008 AGEIA Technologies, Inc. All rights reserved.
// Copyright (c) 2008-2026 NVIDIA CORPORATION & AFFILIATES. All rights reserved.
// SPDX-License-Identifier: Apache-2.0
// Modified for Bullet: standalone POD storage, colored batches, CUDA kernels without PhysX dependencies.
// The StVK material projection below is derived from PositionBasedDynamics (MIT); see its separate license.

struct V { float x,y,z; };
struct Node { V p; float w; V v; float damping; V pLow,vLow; };
struct Tet { int n[4]; float rest[9]; float volume,young,poisson,damping; V restEdges[3],restEdgeLow[3]; };
struct M { V c[3]; };
// FP32 range reduction and polynomials avoid libdevice's FP64 large-angle path and SFU roundoff near zero.
__device__ void solverSinCos(float angle,float& sine,float& cosine)
{
    float x=remainderf(angle,6.283185307179586f);
    int quadrant=int(rintf(x*.6366197723675814f));
    x=fmaf(-float(quadrant),1.570796251296997f,x);
    x=fmaf(-float(quadrant),7.549789415861596e-8f,x);
    float z=x*x;
    float s=fmaf(z,-2.50521084e-8f,2.75573192e-6f);
    s=fmaf(z,s,-1.98412701e-4f);s=fmaf(z,s,8.33333377e-3f);s=fmaf(z,s,-1.66666672e-1f);
    s=fmaf(x*z,s,x);
    float c=fmaf(z,-2.75573143e-7f,2.48015876e-5f);
    c=fmaf(z,c,-1.38888892e-3f);c=fmaf(z,c,4.16666679e-2f);c=fmaf(z,c,-.5f);c=fmaf(z,c,1.f);
    switch(quadrant&3)
    {
        case 0:sine=s;cosine=c;break;
        case 1:sine=c;cosine=-s;break;
        case 2:sine=-s;cosine=-c;break;
        default:sine=-c;cosine=s;break;
    }
}
__device__ float solverSin(float angle) { float s,c;solverSinCos(angle,s,c);return s; }
__device__ float solverCos(float angle) { float s,c;solverSinCos(angle,s,c);return c; }
__device__ V operator+(V a,V b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
__device__ V operator-(V a,V b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
__device__ V operator*(V a,float b) { return {a.x*b,a.y*b,a.z*b}; }
__device__ float dot(V a,V b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
// FP32 accuracy: TwoSum carries rounding remainders through every incremental node update.
__device__ void compensatedAdd(float& high,float& low,float increment)
{
    float sum=high+increment,v=sum-high;
    float error=(high-(sum-v))+(increment-v)+low;
    high=sum+error;low=(sum-high)+error;
}
__device__ void compensatedAdd(V& high,V& low,V increment)
{
    compensatedAdd(high.x,low.x,increment.x);compensatedAdd(high.y,low.y,increment.y);compensatedAdd(high.z,low.z,increment.z);
}
__device__ void addPosition(Node& n,V dx) { compensatedAdd(n.p,n.pLow,dx); }
__device__ void addVelocity(Node& n,V dv) { compensatedAdd(n.v,n.vLow,dv); }
__device__ V positionDifference(Node a,Node b) { return (a.p-b.p)+(a.pLow-b.pLow); }
__device__ V nodePosition(Node n) { return n.p+n.pLow; }
__device__ V nodeVelocity(Node n) { return n.v+n.vLow; }
__device__ V velocityDifference(Node a,Node b) { return (a.v-b.v)+(a.vLow-b.vLow); }
__device__ V cross(V a,V b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
__device__ V mul(M a,V b) { return a.c[0]*b.x+a.c[1]*b.y+a.c[2]*b.z; }
__device__ M mul(M a,M b) { return {mul(a,b.c[0]),mul(a,b.c[1]),mul(a,b.c[2])}; }
__device__ M gradient(M tensor,M rest)
{
    return {{mul(tensor,V{rest.c[0].x,rest.c[1].x,rest.c[2].x}),
             mul(tensor,V{rest.c[0].y,rest.c[1].y,rest.c[2].y}),
             mul(tensor,V{rest.c[0].z,rest.c[1].z,rest.c[2].z})}};
}
// Euler conventions from Bullet btGeneric6DofSpring2Constraint.cpp (zlib license).
__device__ float btGetMatrixElem(const M& m,int i) { V c=m.c[i/3];return i%3==0?c.x:(i%3==1?c.y:c.z); }
__device__ bool matrixToEulerXYZ(const M& mat, float* xyz)
{
	// rot =  cy*cz          -cy*sz           sy
	//        cz*sx*sy+cx*sz  cx*cz-sx*sy*sz -cy*sx
	//       -cx*cz*sy+sx*sz  cz*sx+cx*sy*sz  cx*cy

	float fi = btGetMatrixElem(mat, 2);
	if (fi < float(1.0f))
	{
		if (fi > float(-1.0f))
		{
			xyz[0] = atan2f(-btGetMatrixElem(mat, 5), btGetMatrixElem(mat, 8));
			xyz[1] = asinf(btGetMatrixElem(mat, 2));
			xyz[2] = atan2f(-btGetMatrixElem(mat, 1), btGetMatrixElem(mat, 0));
			return true;
		}
		else
		{
			// WARNING.  Not unique.  XA - ZA = -atan2f(r10,r11)
			xyz[0] = -atan2f(btGetMatrixElem(mat, 3), btGetMatrixElem(mat, 4));
			xyz[1] = -1.57079632679489661923f;
			xyz[2] = float(0.0f);
			return false;
		}
	}
	else
	{
		// WARNING.  Not unique.  XAngle + ZAngle = atan2f(r10,r11)
		xyz[0] = atan2f(btGetMatrixElem(mat, 3), btGetMatrixElem(mat, 4));
		xyz[1] = 1.57079632679489661923f;
		xyz[2] = 0.0f;
	}
	return false;
}

__device__ bool matrixToEulerXZY(const M& mat, float* xyz)
{
	// rot =  cy*cz          -sz           sy*cz
	//        cy*cx*sz+sx*sy  cx*cz        sy*cx*sz-cy*sx
	//        cy*sx*sz-cx*sy  sx*cz        sy*sx*sz+cx*cy

	float fi = btGetMatrixElem(mat, 1);
	if (fi < float(1.0f))
	{
		if (fi > float(-1.0f))
		{
			xyz[0] = atan2f(btGetMatrixElem(mat, 7), btGetMatrixElem(mat, 4));
			xyz[1] = atan2f(btGetMatrixElem(mat, 2), btGetMatrixElem(mat, 0));
			xyz[2] = asinf(-btGetMatrixElem(mat, 1));
			return true;
		}
		else
		{
			xyz[0] = -atan2f(-btGetMatrixElem(mat, 6), btGetMatrixElem(mat, 8));
			xyz[1] = float(0.0f);
			xyz[2] = 1.57079632679489661923f;
			return false;
		}
	}
	else
	{
		xyz[0] = atan2f(-btGetMatrixElem(mat, 6), btGetMatrixElem(mat, 8));
		xyz[1] = 0.0f;
		xyz[2] = -1.57079632679489661923f;
	}
	return false;
}

__device__ bool matrixToEulerYXZ(const M& mat, float* xyz)
{
	// rot =  cy*cz+sy*sx*sz  cz*sy*sx-cy*sz  cx*sy
	//        cx*sz           cx*cz           -sx
	//        cy*sx*sz-cz*sy  sy*sz+cy*cz*sx  cy*cx

	float fi = btGetMatrixElem(mat, 5);
	if (fi < float(1.0f))
	{
		if (fi > float(-1.0f))
		{
			xyz[0] = asinf(-btGetMatrixElem(mat, 5));
			xyz[1] = atan2f(btGetMatrixElem(mat, 2), btGetMatrixElem(mat, 8));
			xyz[2] = atan2f(btGetMatrixElem(mat, 3), btGetMatrixElem(mat, 4));
			return true;
		}
		else
		{
			xyz[0] = 1.57079632679489661923f;
			xyz[1] = -atan2f(-btGetMatrixElem(mat, 1), btGetMatrixElem(mat, 0));
			xyz[2] = float(0.0f);
			return false;
		}
	}
	else
	{
		xyz[0] = -1.57079632679489661923f;
		xyz[1] = atan2f(-btGetMatrixElem(mat, 1), btGetMatrixElem(mat, 0));
		xyz[2] = 0.0f;
	}
	return false;
}

__device__ bool matrixToEulerYZX(const M& mat, float* xyz)
{
	// rot =  cy*cz   sy*sx-cy*cx*sz   cx*sy+cy*sz*sx
	//        sz           cz*cx           -cz*sx
	//        -cz*sy  cy*sx+cx*sy*sz   cy*cx-sy*sz*sx

	float fi = btGetMatrixElem(mat, 3);
	if (fi < float(1.0f))
	{
		if (fi > float(-1.0f))
		{
			xyz[0] = atan2f(-btGetMatrixElem(mat, 5), btGetMatrixElem(mat, 4));
			xyz[1] = atan2f(-btGetMatrixElem(mat, 6), btGetMatrixElem(mat, 0));
			xyz[2] = asinf(btGetMatrixElem(mat, 3));
			return true;
		}
		else
		{
			xyz[0] = float(0.0f);
			xyz[1] = -atan2f(btGetMatrixElem(mat, 7), btGetMatrixElem(mat, 8));
			xyz[2] = -1.57079632679489661923f;
			return false;
		}
	}
	else
	{
		xyz[0] = float(0.0f);
		xyz[1] = atan2f(btGetMatrixElem(mat, 7), btGetMatrixElem(mat, 8));
		xyz[2] = 1.57079632679489661923f;
	}
	return false;
}

__device__ bool matrixToEulerZXY(const M& mat, float* xyz)
{
	// rot =  cz*cy-sz*sx*sy    -cx*sz   cz*sy+cy*sz*sx
	//        cy*sz+cz*sx*sy     cz*cx   sz*sy-cz*xy*sx
	//        -cx*sy              sx     cx*cy

	float fi = btGetMatrixElem(mat, 7);
	if (fi < float(1.0f))
	{
		if (fi > float(-1.0f))
		{
			xyz[0] = asinf(btGetMatrixElem(mat, 7));
			xyz[1] = atan2f(-btGetMatrixElem(mat, 6), btGetMatrixElem(mat, 8));
			xyz[2] = atan2f(-btGetMatrixElem(mat, 1), btGetMatrixElem(mat, 4));
			return true;
		}
		else
		{
			xyz[0] = -1.57079632679489661923f;
			xyz[1] = float(0.0f);
			xyz[2] = -atan2f(btGetMatrixElem(mat, 2), btGetMatrixElem(mat, 0));
			return false;
		}
	}
	else
	{
		xyz[0] = 1.57079632679489661923f;
		xyz[1] = float(0.0f);
		xyz[2] = atan2f(btGetMatrixElem(mat, 2), btGetMatrixElem(mat, 0));
	}
	return false;
}

__device__ bool matrixToEulerZYX(const M& mat, float* xyz)
{
	// rot =  cz*cy   cz*sy*sx-cx*sz   sz*sx+cz*cx*sy
	//        cy*sz   cz*cx+sz*sy*sx   cx*sz*sy-cz*sx
	//        -sy          cy*sx         cy*cx

	float fi = btGetMatrixElem(mat, 6);
	if (fi < float(1.0f))
	{
		if (fi > float(-1.0f))
		{
			xyz[0] = atan2f(btGetMatrixElem(mat, 7), btGetMatrixElem(mat, 8));
			xyz[1] = asinf(-btGetMatrixElem(mat, 6));
			xyz[2] = atan2f(btGetMatrixElem(mat, 3), btGetMatrixElem(mat, 0));
			return true;
		}
		else
		{
			xyz[0] = float(0.0f);
			xyz[1] = 1.57079632679489661923f;
			xyz[2] = -atan2f(btGetMatrixElem(mat, 1), btGetMatrixElem(mat, 2));
			return false;
		}
	}
	else
	{
		xyz[0] = float(0.0f);
		xyz[1] = -1.57079632679489661923f;
		xyz[2] = atan2f(-btGetMatrixElem(mat, 1), -btGetMatrixElem(mat, 2));
	}
	return false;
}


struct Spring { int node;V target;float stiffness,damping,maxForce; };
extern "C" __global__ void predict(Node* nodes,const V* force,V* accumulated,int count,float dt,V gravity,float forceDt,
    const Spring* springs,int springCount)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    Node p=nodes[i];if(p.w==0) return;
    addVelocity(p,(p.v+p.vLow)*expm1f(-p.damping*dt)+force[i]*(p.w*forceDt)+gravity*dt);
    for(int j=0;j<springCount;++j) if(springs[j].node==i)
    {
        Spring s=springs[j];
        // Compliant attachment: backward-Euler spring and isotropic damping, capped elastic force.
        float a=1.f+dt*p.w*s.damping;
        V elastic=(((s.target-p.p)-p.pLow)*a-(p.v+p.vLow)*dt)*(s.stiffness/(a+dt*dt*p.w*s.stiffness));
        float length=sqrtf(dot(elastic,elastic));
        if(length>s.maxForce) elastic=elastic*(s.maxForce/length);
        p.v=((p.v+p.vLow)+elastic*(dt*p.w))*(1.f/a);p.vLow={0,0,0};
    }
    V dx=(p.v+p.vLow)*dt;addPosition(p,dx);accumulated[i]=accumulated[i]+dx;nodes[i]=p;
}
// Split Rayleigh viscosity from elasticity. Damping acts on the accepted velocity,
// before adding this increment's external impulse; it therefore vanishes at static equilibrium.
// Six orthonormal symmetric strain modes diagonalize the isotropic constitutive tensor.
extern "C" __global__ void dampTets(Node* nodes,const Tet* tets,int begin,int count,float dt)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    Tet t=tets[begin+i];if(t.damping<=0) return;
    Node p[4];for(int j=0;j<4;++j) p[j]=nodes[t.n[j]];
    M rest={{{t.rest[0],t.rest[1],t.rest[2]},{t.rest[3],t.rest[4],t.rest[5]},{t.rest[6],t.rest[7],t.rest[8]}}};
    M f=mul(M{{positionDifference(p[1],p[0]),positionDifference(p[2],p[0]),positionDifference(p[3],p[0])}},rest);
    float mu=t.young/(2*(1+t.poisson)),lambda=t.young*t.poisson/((1+t.poisson)*(1-2*t.poisson));
    const float a=0.57735026918962576451f,b=0.70710678118654752440f,c=0.40824829046386301637f;
    M modes[6]={{{{a,0,0},{0,a,0},{0,0,a}}},{{{b,0,0},{0,-b,0},{0,0,0}}},
        {{{c,0,0},{0,c,0},{0,0,-2*c}}},{{{0,b,0},{b,0,0},{0,0,0}}},
        {{{0,0,b},{0,0,0},{b,0,0}}},{{{0,0,0},{0,0,b},{0,b,0}}}};
    for(int mode=0;mode<6;++mode)
    {
        M g=gradient(mul(f,modes[mode]),rest);
        V grad[4]={(g.c[0]+g.c[1]+g.c[2])*-1,g.c[0],g.c[1],g.c[2]};
        // FP32 accuracy: relative velocities cancel uniform translation before the dot products.
        float weight=0,rate=0;
        for(int j=0;j<4;++j) { weight+=p[j].w*dot(grad[j],grad[j]);if(j) rate+=dot(grad[j],velocityDifference(p[j],p[0])); }
        float viscosity=t.damping*t.volume*(2*mu+(mode==0?3*lambda:0))*dt;
        float impulse=-viscosity*rate/(1+viscosity*weight);
        for(int j=0;j<4;++j) addVelocity(p[j],grad[j]*(p[j].w*impulse));
    }
    for(int j=0;j<4;++j) {nodes[t.n[j]].v=p[j].v;nodes[t.n[j]].vLow=p[j].vLow;}
}
// StVK energy XPBD, following PositionBasedDynamics XPBD::solve_FEMTetraConstraint.
// See LICENSE-PositionBasedDynamics.txt. Each pass advances time, so its multiplier starts at zero.
extern "C" __global__ void solveTets(Node* nodes,const Tet* tets,V* accumulated,int begin,int count,float dt)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    Tet t=tets[begin+i];Node p[4];for(int j=0;j<4;++j) p[j]=nodes[t.n[j]];
    M rest={{{t.rest[0],t.rest[1],t.rest[2]},{t.rest[3],t.rest[4],t.rest[5]},{t.rest[6],t.rest[7],t.rest[8]}}};
    M f=mul(M{{positionDifference(p[1],p[0]),positionDifference(p[2],p[0]),positionDifference(p[3],p[0])}},rest);
    // StVK cannot distinguish a reflection from rest. Penalize signed volumes below 5% of rest.
    const float minimumJ=.05f;
    M cofactor={{cross(f.c[1],f.c[2]),cross(f.c[2],f.c[0]),cross(f.c[0],f.c[1])}};
    float J=dot(f.c[0],cofactor.c[0]);
    if(J<minimumJ)
    {
        M g=gradient(cofactor,rest);
        V grad[4]={(g.c[0]+g.c[1]+g.c[2])*-1,g.c[0],g.c[1],g.c[2]};
        float weight=0;for(int j=0;j<4;++j) weight+=p[j].w*dot(grad[j],grad[j]);
        // Fully collapsed elements have no volume gradient; never divide by zero.
        if(weight>0)
        {
            // Match the longitudinal modulus; compliance avoids an impulsive hard projection on recovery.
            float stiffness=t.young*(1-t.poisson)/((1+t.poisson)*(1-2*t.poisson));
            float multiplier=(minimumJ-J)/(weight+1/(stiffness*t.volume*dt*dt));
            for(int j=0;j<4;++j)
            {
                V dx=grad[j]*(p[j].w*multiplier);
                addPosition(p[j],dx);addVelocity(p[j],dx*(1/dt));
                nodes[t.n[j]]=p[j];accumulated[t.n[j]]=accumulated[t.n[j]]+dx;
            }
            f=mul(M{{positionDifference(p[1],p[0]),positionDifference(p[2],p[0]),positionDifference(p[3],p[0])}},rest);
        }
    }
    // FP32 accuracy: form small strain from displacement gradients, not F^T F minus identity.
    M displacement;
    for(int j=0;j<3;++j)
        displacement.c[j]=((p[j+1].p-p[0].p)-t.restEdges[j])+((p[j+1].pLow-p[0].pLow)-t.restEdgeLow[j]);
    M h=mul(displacement,rest),strain;
    for(int j=0;j<3;++j)
    {
        V row={j==0?h.c[0].x:(j==1?h.c[0].y:h.c[0].z),
               j==0?h.c[1].x:(j==1?h.c[1].y:h.c[1].z),j==0?h.c[2].x:(j==1?h.c[2].y:h.c[2].z)};
        strain.c[j]=(h.c[j]+row+V{dot(h.c[0],h.c[j]),dot(h.c[1],h.c[j]),dot(h.c[2],h.c[j])})*.5f;
    }
    float mu=1/(2*(1+t.poisson)),lambda=t.poisson/((1+t.poisson)*(1-2*t.poisson));
    float trace=strain.c[0].x+strain.c[1].y+strain.c[2].z;
    float norm=0;for(int j=0;j<3;++j) norm+=dot(strain.c[j],strain.c[j]);
    float c2=2*t.volume*(mu*norm+.5f*lambda*trace*trace);
    if(c2<=0) return;
    M stress;for(int j=0;j<3;++j) stress.c[j]=strain.c[j]*(2*mu);
    stress.c[0].x+=lambda*trace;stress.c[1].y+=lambda*trace;stress.c[2].z+=lambda*trace;
    M g=gradient(mul(f,stress),rest);for(int j=0;j<3;++j) g.c[j]=g.c[j]*t.volume;
    V grad[4]={(g.c[0]+g.c[1]+g.c[2])*-1,g.c[0],g.c[1],g.c[2]};
    float weight=0;
    for(int j=0;j<4;++j) weight+=p[j].w*dot(grad[j],grad[j]);
    // Algebraically eliminate sqrtf(2U) from the XPBD constraint and its gradient.
    // No dimensional epsilon: valid small tetrahedra must retain their stiffness.
    float denominator=weight+c2/(t.young*dt*dt);
    if(denominator<=0) return;
    float multiplier=-c2/denominator;
    for(int j=0;j<4;++j)
    {
        V dx=grad[j]*(p[j].w*multiplier);
        addPosition(p[j],dx);addVelocity(p[j],dx*(1/dt));
        nodes[t.n[j]]=p[j];accumulated[t.n[j]]=accumulated[t.n[j]]+dx;
    }
}
// Medium uses float material arithmetic in a local frame; accepted positions,
// integration, contact response and correction accumulation use single precision.
namespace FastMaterial {
struct V { float x,y,z; };
struct Node { V p; float w; V v; float damping; };
struct Tet { int n[4]; float rest[9]; float volume,young,poisson,damping; };
struct M { V c[3]; };
struct Q { float x,y,z,w; };
__device__ V operator+(V a,V b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
__device__ V operator-(V a,V b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
__device__ V operator*(V a,float b) { return {a.x*b,a.y*b,a.z*b}; }
__device__ float dot(V a,V b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
__device__ V cross(V a,V b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
__device__ V mul(M a,V b) { return a.c[0]*b.x+a.c[1]*b.y+a.c[2]*b.z; }
__device__ M mul(M a,M b) { return {mul(a,b.c[0]),mul(a,b.c[1]),mul(a,b.c[2])}; }
__device__ M rotation(Q q)
{
    return {{{1-2*(q.y*q.y+q.z*q.z),2*(q.x*q.y+q.z*q.w),2*(q.x*q.z-q.y*q.w)},
             {2*(q.x*q.y-q.z*q.w),1-2*(q.x*q.x+q.z*q.z),2*(q.y*q.z+q.x*q.w)},
             {2*(q.x*q.z+q.y*q.w),2*(q.y*q.z-q.x*q.w),1-2*(q.x*q.x+q.y*q.y)}}};
}
__device__ Q extract(M f,Q q,int iterations)
{
    for(int k=0;k<iterations;++k)
    {
        M r=rotation(q);
        V omega=(cross(r.c[0],f.c[0])+cross(r.c[1],f.c[1])+cross(r.c[2],f.c[2]))*
            (1.f/(fabsf(dot(r.c[0],f.c[0])+dot(r.c[1],f.c[1])+dot(r.c[2],f.c[2]))+1.e-6f));
        float angle=sqrtf(dot(omega,omega));
        if(angle<1.e-6f) break;
        V a=omega*(solverSin(angle*.5f)/angle), b={q.x,q.y,q.z};
        float w=solverCos(angle*.5f);
        V c=a*q.w+b*w+cross(a,b);
        q={c.x,c.y,c.z,w*q.w-dot(a,b)};
        float s=rsqrtf(q.x*q.x+q.y*q.y+q.z*q.z+q.w*q.w);
        q={q.x*s,q.y*s,q.z*s,q.w*s};
    }
    return q;
}
__device__ M gradient(M tensor,M rest)
{
    return {{mul(tensor,V{rest.c[0].x,rest.c[1].x,rest.c[2].x}),
             mul(tensor,V{rest.c[0].y,rest.c[1].y,rest.c[2].y}),
             mul(tensor,V{rest.c[0].z,rest.c[1].z,rest.c[2].z})}};
}
__device__ void constrain(const Node* p,M tensor,M rest,float C,float compliance,float damping,float invDt,V* correction)
{
    M g=gradient(tensor,rest);
    V grad[4]={(g.c[0]+g.c[1]+g.c[2])*-1.f,g.c[0],g.c[1],g.c[2]};
    float weight=0,rate=0;
    for(int j=0;j<4;++j) { weight+=p[j].w*dot(grad[j],grad[j]);if(j) rate+=dot(grad[j],p[j].v-p[0].v); }
    float denominator=(1+damping*invDt)*weight+compliance;
    if(denominator<1.e-15f) return;
    float dl=(-C-damping*rate)/denominator;
    for(int j=0;j<4;++j) correction[j]=correction[j]+grad[j]*(dl*p[j].w);
}

__device__ Tet loadTet(const ::Tet& t)
{
    Tet result;for(int i=0;i<4;++i)result.n[i]=t.n[i];
    for(int i=0;i<9;++i)result.rest[i]=float(t.rest[i]);
    result.volume=float(t.volume);result.young=float(t.young);result.poisson=float(t.poisson);result.damping=float(t.damping);return result;
}
__device__ void loadNodes(const ::Node* nodes,const Tet& t,Node* p)
{
    const ::Node origin=nodes[t.n[0]];
    for(int j=0;j<4;++j)
    {
        const ::Node n=nodes[t.n[j]];
        const ::V relative=::positionDifference(n,origin);
        p[j]={{relative.x,relative.y,relative.z},float(n.w),
              {n.v.x+n.vLow.x,n.v.y+n.vLow.y,n.v.z+n.vLow.z},float(n.damping)};
    }
}
__device__ void solveFastTet(::Node* nodes,const ::Tet* tets,Q* rotations,int i,float stepDt,int first)
{
    float dt=float(stepDt);Tet t=loadTet(tets[i]);Node p[4];loadNodes(nodes,t,p);
    M rest={{{t.rest[0],t.rest[1],t.rest[2]},{t.rest[3],t.rest[4],t.rest[5]},{t.rest[6],t.rest[7],t.rest[8]}}};
    M edges={{p[1].p-p[0].p,p[2].p-p[0].p,p[3].p-p[0].p}};
    M f=mul(edges,rest);
    Q q=extract(f,rotations[i],first?100:4);rotations[i]=q;M r=rotation(q);
    M tensor;float c2=1.e-18f;
    for(int j=0;j<3;++j) { tensor.c[j]=f.c[j]-r.c[j];c2+=dot(tensor.c[j],tensor.c[j]); }
    float c=sqrtf(c2);for(int j=0;j<3;++j) tensor.c[j]=tensor.c[j]*(1.f/c);
    float mu=t.young/(2*(1+t.poisson));float invDt=1.f/dt;
    V correction[4]={{0,0,0},{0,0,0},{0,0,0},{0,0,0}};
    constrain(p,tensor,rest,c,invDt*invDt/(2*mu*t.volume),0,invDt,correction);
    if(t.poisson>0)
    {
        // Preserve sub-ULP shape corrections when constructing the volume constraint.
        for(int j=0;j<3;++j) edges.c[j]=edges.c[j]+(correction[j+1]-correction[0]);
        f=mul(edges,rest);
        tensor={{cross(f.c[1],f.c[2]),cross(f.c[2],f.c[0]),cross(f.c[0],f.c[1])}};
        float lambda=t.young*t.poisson/((1+t.poisson)*(1-2*t.poisson));
        constrain(p,tensor,rest,dot(f.c[0],tensor.c[0])-1,invDt*invDt/(lambda*t.volume),0,invDt,correction);
    }
    for(int j=0;j<4;++j)
    {
        ::V dx={correction[j].x,correction[j].y,correction[j].z};
        ::addPosition(nodes[t.n[j]],dx);
        ::addVelocity(nodes[t.n[j]],::operator*(dx,1.f/stepDt));
    }
}
extern "C" __global__ void solveFastTets(::Node* nodes,const ::Tet* tets,Q* rotations,int begin,int count,float stepDt,int first)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i<count) solveFastTet(nodes,tets,rotations,begin+i,stepDt,first);
}
extern "C" __global__ void dampFastTets(::Node* nodes,const ::Tet* tets,int begin,int count,float stepDt)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    float dt=float(stepDt);Tet t=loadTet(tets[begin+i]);if(t.damping<=0) return;
    Node p[4];loadNodes(nodes,t,p);V correction[4]={};
    M rest={{{t.rest[0],t.rest[1],t.rest[2]},{t.rest[3],t.rest[4],t.rest[5]},{t.rest[6],t.rest[7],t.rest[8]}}};
    M f=mul(M{{p[1].p-p[0].p,p[2].p-p[0].p,p[3].p-p[0].p}},rest);
    float mu=t.young/(2*(1+t.poisson)),lambda=t.young*t.poisson/((1+t.poisson)*(1-2*t.poisson));
    const float a=0.57735026918962576451f,b=0.70710678118654752440f,c=0.40824829046386301637f;
    M modes[6]={{{{a,0,0},{0,a,0},{0,0,a}}},{{{b,0,0},{0,-b,0},{0,0,0}}},
        {{{c,0,0},{0,c,0},{0,0,-2*c}}},{{{0,b,0},{b,0,0},{0,0,0}}},
        {{{0,0,b},{0,0,0},{b,0,0}}},{{{0,0,0},{0,0,b},{0,b,0}}}};
    for(int mode=0;mode<6;++mode)
    {
        M g=gradient(mul(f,modes[mode]),rest);
        V grad[4]={(g.c[0]+g.c[1]+g.c[2])*-1,g.c[0],g.c[1],g.c[2]};
        // FP32 accuracy: relative velocities cancel uniform translation before the dot products.
        float weight=0,rate=0;
        for(int j=0;j<4;++j) { weight+=p[j].w*dot(grad[j],grad[j]);if(j) rate+=dot(grad[j],p[j].v-p[0].v); }
        float viscosity=t.damping*t.volume*(2*mu+(mode==0?3*lambda:0))*dt;
        float impulse=-viscosity*rate/(1+viscosity*weight);
        for(int j=0;j<4;++j) { V dv=grad[j]*(p[j].w*impulse);p[j].v=p[j].v+dv;correction[j]=correction[j]+dv; }
    }
    for(int j=0;j<4;++j) ::addVelocity(nodes[t.n[j]],::V{correction[j].x,correction[j].y,correction[j].z});
}
}
extern "C" __global__ void initializeCopies(const Node* nodes,Node* copies,const int* active,int count,int lanes)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count*lanes) return;
    int node=i%count,used=0;for(int lane=0;lane<lanes;++lane) used+=active[lane*count+node];
    // Split physical mass between active copies so their averaged impulses conserve momentum.
    Node copy=nodes[node];copy.w*=used;copies[i]=copy;
}
extern "C" __global__ void averageCopies(Node* nodes,const Node* copies,const int* active,V* accumulated,int count,int lanes,float dt,int positions)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count||nodes[i].w==0) return;
    V delta={0,0,0};int used=0;
    for(int lane=0;lane<lanes;++lane) if(active[lane*count+i]) { delta=delta+velocityDifference(copies[lane*count+i],nodes[i]);++used; }
    if(used) { delta=delta*(1.f/used);addVelocity(nodes[i],delta);if(positions) { V dx=delta*dt;addPosition(nodes[i],dx);accumulated[i]=accumulated[i]+dx; } }
}
extern "C" __global__ void settle(Node* nodes,const V* accumulated,int count,float dt,float speed,float damping,int begin,int end,int* failure)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    Node p=nodes[i];
    if(!isfinite(p.pLow.x)||!isfinite(p.pLow.y)||!isfinite(p.pLow.z)||!isfinite(p.vLow.x)||!isfinite(p.vLow.y)||!isfinite(p.vLow.z)||!isfinite(p.p.x)||!isfinite(p.p.y)||!isfinite(p.p.z)||!isfinite(p.v.x)||!isfinite(p.v.y)||!isfinite(p.v.z)) atomicExch(failure,1);
    if(p.w>0)
    {
        V average=accumulated[i]*(1.f/dt);
        // PhysX's default per-iteration force mode disables final velocity averaging.
        if(i>=begin&&i<end&&dot(average,average)<speed*speed)
        {float factor=fmaxf(0.f,1-damping*dt);p.v=p.v*factor;p.vLow=p.vLow*factor;}
    }
    nodes[i]=p;
}
struct Target { int node;V position; };
extern "C" __global__ void startDrive(Node* nodes,const Target* targets,V* start,int count,float dt)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    Target t=targets[i];start[i]=nodes[t.node].p;nodes[t.node].w=0;nodes[t.node].v=(t.position-start[i])*(1.f/dt);nodes[t.node].vLow={0,0,0};
}
extern "C" __global__ void drive(Node* nodes,const Target* targets,const V* start,V* accumulated,int count,float fraction,float increment)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    Target t=targets[i];V travel=t.position-start[i];
    nodes[t.node].p=start[i]+travel*fraction;nodes[t.node].pLow={0,0,0};
    accumulated[t.node]=accumulated[t.node]+travel*increment;
}
extern "C" __global__ void releaseDrive(Node* nodes,const Target* targets,const float* masses,int count)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    int node=targets[i].node;nodes[node].w=masses[node];
}

// Generalized rigid mass and point Jacobians follow PhysX's rigid/deformable
// attachment formulation. State and arithmetic use single precision here.
struct Q { float x,y,z,w; };
struct Rigid { V p;Q q;V v,omega;float w;V invI,force,torque;float damping,angularDamping;V pLow; };
struct Endpoint { int rigid;int nodes[4];float weights[4];V point,pointLow; };
struct Attachment { Endpoint a,b;float compliance; };
struct JointAxis { float lower,upper,stiffness,damping,equilibrium,velocity,maxForce,servoTarget,bounce,stopERP,stopCFM,motorERP,motorCFM;int flags; };
struct Joint { int bodies[2];V points[2];Q orientations[2];JointAxis axes[6];int rotationOrder; };
__device__ Q qmul(Q a,Q b)
{
    V u={a.x,a.y,a.z},v={b.x,b.y,b.z};V c=u*b.w+v*a.w+cross(u,v);
    return {c.x,c.y,c.z,a.w*b.w-dot(u,v)};
}
__device__ Q qconj(Q q) { return {-q.x,-q.y,-q.z,q.w}; }
__device__ V rotate(Q q,V v) { V u={q.x,q.y,q.z};return v+cross(u,cross(u,v)+v*q.w)*2.f; }
__device__ Q advance(Q q,V delta)
{
    float angle=sqrtf(dot(delta,delta));float scale=angle>1.e-12f?solverSin(angle*.5f)/angle:.5f;
    Q r=qmul(Q{delta.x*scale,delta.y*scale,delta.z*scale,solverCos(angle*.5f)},q);
    float norm=sqrtf(r.x*r.x+r.y*r.y+r.z*r.z+r.w*r.w);
    return {r.x/norm,r.y/norm,r.z/norm,r.w/norm};
}
__device__ V inverseInertia(Rigid r,V v)
{
    V local=rotate(qconj(r.q),v);return rotate(r.q,V{local.x*r.invI.x,local.y*r.invI.y,local.z*r.invI.z});
}
__device__ V angularMomentum(Rigid r)
{
    V v=rotate(qconj(r.q),r.omega);
    return rotate(r.q,V{r.invI.x>0?v.x/r.invI.x:0,r.invI.y>0?v.y/r.invI.y:0,r.invI.z>0?v.z/r.invI.z:0});
}
extern "C" __global__ void predictRigids(Rigid* bodies,int count,float dt,V gravity)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    Rigid r=bodies[i];if(r.w==0) {compensatedAdd(r.p,r.pLow,r.v*dt);r.q=advance(r.q,r.omega*dt);bodies[i]=r;return;}
    r.v=r.v*expf(-r.damping*dt)+(r.force*r.w+gravity)*dt;
    V L=angularMomentum(r)*expf(-r.angularDamping*dt)+r.torque*dt;
    // Midpoint orientation keeps torque-free motion from explicitly amplifying spin.
    Rigid mid=r;V omega=inverseInertia(r,L);
    for(int j=0;j<3;++j) {mid.q=advance(r.q,omega*(dt*.5f));omega=inverseInertia(mid,L);}
    compensatedAdd(r.p,r.pLow,r.v*dt);r.q=advance(r.q,omega*dt);r.omega=inverseInertia(r,L);bodies[i]=r;
}

__device__ Rigid* activeRigids;
__device__ Rigid* startRigids;
__device__ V* rigidImpulse;
__device__ V* rigidTorqueImpulse;
__device__ int* rigidReferences;
extern "C" __global__ void bindRigids(Rigid* bodies,Rigid* start,V* impulses,V* torques,int* references)
{
    if(blockIdx.x||threadIdx.x) return;
    activeRigids=bodies;startRigids=start;rigidImpulse=impulses;rigidTorqueImpulse=torques;rigidReferences=references;
}
struct Map { int nodes[4];float weights[4];V offset;int body; };
__device__ int rigidIndex(Map m) { return m.nodes[0]<-1?-2-m.nodes[0]:-1; }
__device__ V rigidPosition(Map m) { Rigid r=activeRigids[rigidIndex(m)];return (r.p+rotate(r.q,m.offset))+r.pLow; }
// Host-static bodies are uploaded as zero-mass, zero-velocity rigids; for contact discovery they stay
// static surfaces, so their vertices are not queried and their faces still receive vertex contacts.
__device__ bool movingRigid(Map m)
{
    if(rigidIndex(m)<0) return false;
    Rigid r=activeRigids[rigidIndex(m)];return r.w>0||dot(r.v,r.v)>0||dot(r.omega,r.omega)>0;
}
__device__ V rigidDelta(Map m)
{
    Rigid a=activeRigids[rigidIndex(m)],b=startRigids[rigidIndex(m)];
    return (a.p-b.p)+(a.pLow-b.pLow)+rotate(a.q,m.offset)-rotate(b.q,m.offset);
}
__device__ V rigidVelocity(Map m)
{
    Rigid r=activeRigids[rigidIndex(m)];return r.v+cross(r.omega,rotate(r.q,m.offset));
}
__device__ float rigidWeight(Map m,V axis)
{
    if(rigidIndex(m)<0) return 0;Rigid r=activeRigids[rigidIndex(m)];V j=cross(rotate(r.q,m.offset),axis);
    return r.w+dot(j,inverseInertia(r,j));
}
__device__ V rigidResponse(Map m,V impulse)
{
    if(rigidIndex(m)<0) return {0,0,0};
    Rigid r=activeRigids[rigidIndex(m)];V arm=rotate(r.q,m.offset);
    return (impulse*r.w+cross(inverseInertia(r,cross(arm,impulse)),arm))*rigidReferences[rigidIndex(m)];
}
struct Tri { int v[3];int part,index; };
__device__ bool sharedSupport(Map a,Map b)
{
    for(int i=0;i<4;++i) if(a.nodes[i]>=0) for(int j=0;j<4;++j) if(a.nodes[i]==b.nodes[j]) return true;
    return false;
}
__device__ bool adjacentPoint(Map a,Tri b,const Map* maps)
{
    for(int i=0;i<3;++i) if(sharedSupport(a,maps[b.v[i]])) return true;return false;
}
struct Bvh { int left,right,parent,triangle,body; };
struct Box { V low,high; };
__device__ V minimum(V a,V b) { return {fminf(a.x,b.x),fminf(a.y,b.y),fminf(a.z,b.z)}; }
__device__ V maximum(V a,V b) { return {fmaxf(a.x,b.x),fmaxf(a.y,b.y),fmaxf(a.z,b.z)}; }
// subset, when given, lists the vertices to update; frozen vertices keep their positions.
extern "C" __global__ void skin(const Node* nodes,const Map* maps,V* positions,const int* subset,int count)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;if(subset) i=subset[i];
    Map m=maps[i];V p=m.offset;
    for(int j=0;j<4;++j) if(m.nodes[j]>=0) p=p+nodePosition(nodes[m.nodes[j]])*m.weights[j];
    positions[i]=rigidIndex(m)>=0?rigidPosition(m):p;
}
// Speculative contacts: each surface vertex's predicted displacement during the next substep.
// Contacts found along it keep their positive gap and stay inactive until it closes.
extern "C" __global__ void speculate(const Node* nodes,const Map* maps,V* motion,const int* subset,int count,float dt,V gravity)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;if(subset) i=subset[i];
    Map m=maps[i];V v={0,0,0};bool dynamic=false;
    if(rigidIndex(m)>=0) { v=rigidVelocity(m);dynamic=activeRigids[rigidIndex(m)].w>0; }
    else for(int j=0;j<4;++j) if(m.nodes[j]>=0) { v=v+nodeVelocity(nodes[m.nodes[j]])*m.weights[j];dynamic|=nodes[m.nodes[j]].w>0; }
    if(dynamic) v=v+gravity*dt;
    motion[i]=v*dt;
}
__device__ float motionLength(V d) { return sqrtf(dot(d,d)); }
__device__ float triangleMotion(const V* motion,Tri t)
{
    return fmaxf(motionLength(motion[t.v[0]]),fmaxf(motionLength(motion[t.v[1]]),motionLength(motion[t.v[2]])));
}
// Box of a moving point over the substep: its current and predicted positions.
__device__ Box sweptPoint(V p,V d) { return {minimum(p,p+d),maximum(p,p+d)}; }
__device__ Box merge(Box a,Box b) { return {minimum(a.low,b.low),maximum(a.high,b.high)}; }
__device__ Box sweptTriangle(const V* positions,const V* motion,Tri t)
{
    return merge(sweptPoint(positions[t.v[0]],motion[t.v[0]]),
        merge(sweptPoint(positions[t.v[1]],motion[t.v[1]]),sweptPoint(positions[t.v[2]],motion[t.v[2]])));
}
// Each refit adds two arrivals to a node with two refitted children, so the second sees an odd count and
// counts need no reset. need, when given, holds a node's moving children; one moving child never waits.
extern "C" __global__ void refit(const V* positions,const Tri* tris,const Bvh* tree,const int* leaves,Box* boxes,int* ready,int count,const V* motion,
    const unsigned char* need)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    int index=leaves[i];Tri t=tris[tree[index].triangle];
    // Swept boxes: a triangle's box covers its path to the predicted end of the substep.
    boxes[index]=sweptTriangle(positions,motion,t);
    __threadfence();
    int parent=tree[index].parent;
    while(parent>=0)
    {
        if((!need||need[parent]==2)&&(atomicAdd(ready+parent,1)&1)==0) return;
        Box a=boxes[tree[parent].left],b=boxes[tree[parent].right];
        boxes[parent]={minimum(a.low,b.low),maximum(a.high,b.high)};
        __threadfence();parent=tree[parent].parent;
    }
}
__device__ V closestWeights(V p,V a,V b,V c)
{
    V ab=b-a,ac=c-a,ap=p-a;float d1=dot(ab,ap),d2=dot(ac,ap);
    if(d1<=0&&d2<=0) return {1,0,0};
    V bp=p-b;float d3=dot(ab,bp),d4=dot(ac,bp);
    if(d3>=0&&d4<=d3) return {0,1,0};
    float vc=d1*d4-d3*d2;
    if(vc<=0&&d1>=0&&d3<=0) { float v=d1/(d1-d3);return {1-v,v,0}; }
    V cp=p-c;float d5=dot(ab,cp),d6=dot(ac,cp);
    if(d6>=0&&d5<=d6) return {0,0,1};
    float vb=d5*d2-d1*d6;
    if(vb<=0&&d2>=0&&d6<=0) { float w=d2/(d2-d6);return {1-w,0,w}; }
    float va=d3*d6-d5*d4;
    if(va<=0&&(d4-d3)>=0&&(d5-d6)>=0) { float w=(d4-d3)/((d4-d3)+(d5-d6));return {0,1-w,w}; }
    float inv=1.f/(va+vb+vc);return {1-(vb+vc)*inv,vb*inv,vc*inv};
}
__device__ void add(V* p,V v) { atomicAdd(&p->x,v.x);atomicAdd(&p->y,v.y);atomicAdd(&p->z,v.z); }
struct Contact { int vertex,triangle;V bary,normal;int triangleA;V baryA;Map simA,simB;float bias;int prepared;float impulse;int state;V tangentImpulse;float friction; };
static_assert(sizeof(Contact)==176,"Contact allocation size");
__device__ V mappedPosition(const Node* nodes,Map m)
{
    if(rigidIndex(m)>=0) return rigidPosition(m);
    V p=m.offset;for(int j=0;j<4;++j) if(m.nodes[j]>=0) p=p+nodePosition(nodes[m.nodes[j]])*m.weights[j];return p;
}
__device__ int contactSupport(Contact contact,const Map* maps,const Tri* tris,int* ids,float* weights)
{
    if(contact.prepared==1)
    {
        Map support[2]={contact.simA,contact.simB};int used=0;
        for(int j=0;j<2;++j) for(int k=0;k<4;++k)
        {
            int id=support[j].nodes[k];if(id<0) continue;float w=support[j].weights[k]*(j?-1.f:1.f);
            int slot=0;while(slot<used&&ids[slot]!=id) ++slot;
            if(slot==used) { ids[used]=id;weights[used++]=0; }weights[slot]+=w;
        }
        return used;
    }
    Tri t=tris[contact.triangle];int used=0;
    int a[3]={contact.vertex,contact.vertex,contact.vertex};V baryA={1,0,0};
    if(contact.triangleA>=0) { Tri ta=tris[contact.triangleA];for(int j=0;j<3;++j) a[j]=ta.v[j];baryA=contact.baryA; }
    Map support[6]={maps[a[0]],maps[a[1]],maps[a[2]],maps[t.v[0]],maps[t.v[1]],maps[t.v[2]]};
    float factor[6]={baryA.x,baryA.y,baryA.z,-contact.bary.x,-contact.bary.y,-contact.bary.z};
    for(int j=0;j<6;++j) for(int k=0;k<4;++k)
    {
        int id=support[j].nodes[k];if(id<0) continue;
        float w=support[j].weights[k]*factor[j];int slot=0;while(slot<used&&ids[slot]!=id) ++slot;
        if(slot==used) { ids[used]=id;weights[used++]=0; }weights[slot]+=w;
    }
    return used;
}
__device__ V mappedDelta(const V* accumulated,Map m)
{
    if(rigidIndex(m)>=0) return rigidDelta(m);
    V delta={0,0,0};for(int j=0;j<4;++j) if(m.nodes[j]>=0) delta=delta+accumulated[m.nodes[j]]*m.weights[j];return delta;
}
__device__ V sourceTriangleDelta(Contact contact,const V* accumulated,const Map* maps,const Tri* tris)
{
    if(contact.triangleA<0) return mappedDelta(accumulated,maps[contact.vertex]);
    Tri t=tris[contact.triangleA];
    return mappedDelta(accumulated,maps[t.v[0]])*contact.baryA.x+
        mappedDelta(accumulated,maps[t.v[1]])*contact.baryA.y+mappedDelta(accumulated,maps[t.v[2]])*contact.baryA.z;
}
__device__ V targetTriangleDelta(Contact contact,const V* accumulated,const Map* maps,const Tri* tris)
{
    Tri t=tris[contact.triangle];
    return mappedDelta(accumulated,maps[t.v[0]])*contact.bary.x+
        mappedDelta(accumulated,maps[t.v[1]])*contact.bary.y+mappedDelta(accumulated,maps[t.v[2]])*contact.bary.z;
}
__device__ float separation(Contact contact,const Node* nodes,const V* accumulated,const Map* maps,const Tri* tris)
{
    // PhysX tracks contact motion using accumulated displacement, avoiding the
    // loss of small corrections when subtracting rounded world positions.
    if(contact.prepared) return dot((contact.prepared>=2?sourceTriangleDelta(contact,accumulated,maps,tris):mappedDelta(accumulated,contact.simA))-
        (contact.prepared==3?targetTriangleDelta(contact,accumulated,maps,tris):mappedDelta(accumulated,contact.simB)),contact.normal)+contact.bias;
    Tri t=tris[contact.triangle];
    V point;
    if(contact.triangleA<0) point=mappedPosition(nodes,maps[contact.vertex]);
    else { Tri a=tris[contact.triangleA];point=mappedPosition(nodes,maps[a.v[0]])*contact.baryA.x+mappedPosition(nodes,maps[a.v[1]])*contact.baryA.y+mappedPosition(nodes,maps[a.v[2]])*contact.baryA.z; }
    V delta=point-mappedPosition(nodes,maps[t.v[0]])*contact.bary.x-
        mappedPosition(nodes,maps[t.v[1]])*contact.bary.y-mappedPosition(nodes,maps[t.v[2]])*contact.bary.z;
    return dot(delta,contact.normal);
}
__device__ bool pairDisabled(int a,int b,const unsigned long long* pairs,int count,const int* selfBodies,int selfBodyCount,const int2* filters,int filterCount)
{
    if(a<0||b<0) return false; // A mixed BVH branch must still be traversed.
    if(a!=b&&filterCount)
    {
        if(a>=filterCount||b>=filterCount) return true;
        if(!(filters[a].x&filters[b].y)||!(filters[b].x&filters[a].y)) return true;
    }
    if(a==b) {int lo=0,hi=selfBodyCount;while(lo<hi){int m=lo+(hi-lo)/2;if(selfBodies[m]<a)lo=m+1;else hi=m;}return lo==selfBodyCount||selfBodies[lo]!=a;}
    if(a>b) { int t=a;a=b;b=t; }
    unsigned long long key=(static_cast<unsigned long long>(a)<<32)|static_cast<unsigned int>(b);
    int lo=0,hi=count;
    while(lo<hi) { int mid=lo+(hi-lo)/2;if(pairs[mid]<key) lo=mid+1;else hi=mid; }
    return lo<count&&pairs[lo]==key;
}
// Pairs a vertex-face test may reject at any time; only adjacency never changes and is applied to candidate lists.
__device__ __forceinline__ bool vertexCandidate(const Map* maps,const Map& point,bool incidentVertex,int body,const Tri& t)
{
    if(point.body==body&&adjacentPoint(point,t,maps)) return false;
    // Triangle witnesses alone do not constrain every corner of a broad contact patch.
    if(incidentVertex)
    {
        bool moving=movingRigid(maps[t.v[0]]);for(int k=0;k<3;++k) for(int j=0;j<4;++j) moving|=maps[t.v[k]].nodes[j]>=0;
        if(moving) return false;
    }
    return true;
}
// Vertex-face test of one leaf, shared by the tree search and the listed candidates.
__device__ __forceinline__ void testVertexFace(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const V* motion,
    Contact* cache,int* contactCount,int capacity,int* failure,float margin,int vertex,const Map& point,V p,bool incidentVertex,int body,int triangle)
{
    Tri t=tris[triangle];
    if(!vertexCandidate(maps,point,incidentVertex,body,t)) return;
    V a=positions[t.v[0]],b=positions[t.v[1]],c=positions[t.v[2]];
    V normal=cross(b-a,c-a);float length2=dot(normal,normal);if(length2<1.e-20f) return;
    normal=normal*rsqrtf(length2);
    if(incidentVertex)
    {
        // Supplemental face contacts must not extend the face past a hole's rim.
        // Edge contacts are already handled by the triangle-pair narrowphase.
        V u=b-a,v=c-a,q=p-a;float uu=dot(u,u),uv=dot(u,v),vv=dot(v,v);
        float denominator=uu*vv-uv*uv;
        if(denominator<=0) return;
        float w1=(dot(q,u)*vv-dot(q,v)*uv)/denominator;
        float w2=(dot(q,v)*uu-dot(q,u)*uv)/denominator;
        if(w1<-1.e-6f||w2<-1.e-6f||w1+w2>1.f+1.e-6f) return;
    }
    V bary=closestWeights(p,a,b,c);
    V delta=p-(a*bary.x+b*bary.y+c*bary.z);float d2=dot(delta,delta);
    const float reach=margin+motionLength(motion[vertex])+triangleMotion(motion,t);if(d2>reach*reach) return;
    float signedDistance=sqrtf(d2)*(dot(delta,normal)>=0?1.f:-1.f);
    bool dynamic=movingRigid(point)||movingRigid(maps[t.v[0]]);
    for(int j=0;j<4;++j) if(point.nodes[j]>=0 && nodes[point.nodes[j]].w>0) dynamic=true;
    for(int k=0;k<3;++k) for(int j=0;j<4;++j) if(maps[t.v[k]].nodes[j]>=0 && nodes[maps[t.v[k]].nodes[j]].w>0) dynamic=true;
    if(!dynamic) return;
    // Behind a one-sided face, edge distance must not introduce a tangential attraction.
    // Interior witnesses use the face normal; rounded barycentrics otherwise create false friction.
    if(d2>1.e-16f && signedDistance>0 && fminf(bary.x,fminf(bary.y,bary.z))<=1.e-6f)
        normal=delta*(1.f/signedDistance);
    int slot=atomicAdd(contactCount,1);
    if(slot>=capacity) { atomicExch(failure,4);return; }
    cache[slot]={vertex,triangle,bary,normal,-1,{1,0,0}};
    bool material=incidentVertex;for(int j=0;j<4;++j) if(point.weights[j]<0) material=false;
    if(material) cache[slot].state=16; // Retain a non-extrapolated vertex's material embedding.
}
// ranges: with candidate lists, the queries they cover are left to testVertexCandidates.
extern "C" __global__ void discoverContacts(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,
    const Bvh* tree,const Box* boxes,Contact* cache,int* contactCount,int capacity,int count,float margin,int* failure,const int* incident,
    const unsigned long long* disabledPairs,int disabledPairCount,const int* selfBodies,int selfBodyCount,const int2* filters,int filterCount,const V* motion,
    const int* subset,const int2* ranges)
{
    int vertex=blockIdx.x*blockDim.x+threadIdx.x;if(vertex>=count||(ranges&&ranges[vertex].y>=0)) return;if(subset) vertex=subset[vertex];
    Map point=maps[vertex];V p=positions[vertex];const bool incidentVertex=incident[vertex]!=0;
    // Boxes are already swept by the triangles' motion; the query sweeps the vertex along its own.
    const Box query=sweptPoint(p,motion[vertex]);
    bool movingPoint=movingRigid(point);for(int j=0;j<4;++j) movingPoint|=point.nodes[j]>=0;
    if(incidentVertex&&!movingPoint) return;
    // Static vertices are queried too: narrow pegs must also collide against dynamic faces.
    int stack[64],top=0;stack[top++]=0;
    while(top)
    {
        int index=stack[--top];Bvh node=tree[index];Box box=boxes[index];
        if(pairDisabled(node.body,point.body,disabledPairs,disabledPairCount,selfBodies,selfBodyCount,filters,filterCount) ||
           query.high.x<box.low.x-margin||query.high.y<box.low.y-margin||query.high.z<box.low.z-margin||
           query.low.x>box.high.x+margin||query.low.y>box.high.y+margin||query.low.z>box.high.z+margin) continue;
        if(node.triangle<0)
        {
            if(top>61) { atomicExch(failure,2);return; }
            stack[top++]=node.left;stack[top++]=node.right;continue;
        }
        testVertexFace(nodes,maps,positions,tris,motion,cache,contactCount,capacity,failure,margin,vertex,point,p,incidentVertex,node.body,node.triangle);
    }
}
// Candidate lists: every few substeps a search with the margin grown by a skin lists each query's leaves; the substeps
// in between test only those, until a surface point's swept segment has moved half the skin since (decideSearch).
// searchState: rebuild now, listed candidates, lists valid, overflowed queries, largest shift (float bits).
constexpr int listedLeaves=32;
__device__ __forceinline__ bool boxesApart(const Box& a,const Box& b,float margin)
{
    return a.high.x<b.low.x-margin||a.high.y<b.low.y-margin||a.high.z<b.low.z-margin||
        a.low.x>b.high.x+margin||a.low.y>b.high.y+margin||a.low.z>b.high.z+margin;
}
// Stores one query's candidates; a query with too many keeps searching the tree.
__device__ void listCandidates(const int* found,int foundCount,bool overflow,int2* ranges,int query,int* candidates,int capacity,int* searchState)
{
    int start=0;
    if(!overflow&&foundCount)
    {
        start=atomicAdd(searchState+1,foundCount);
        if(start+foundCount>capacity) overflow=true;
        else for(int i=0;i<foundCount;++i) candidates[start+i]=found[i];
    }
    if(overflow) atomicAdd(searchState+3,1);
    ranges[query]=overflow?make_int2(0,-1):make_int2(start,foundCount);
}
// Lists the leaves within the margin grown by the skin of a box query, apart from those adjacency always excludes.
template<class Adjacent>
__device__ __forceinline__ void listLeaves(const Bvh* tree,const Box* boxes,const Box& query,int body,float margin,int* failure,
    const unsigned long long* disabledPairs,int disabledPairCount,const int* selfBodies,int selfBodyCount,const int2* filters,int filterCount,
    int2* ranges,int queryIndex,int* candidates,int candidateCapacity,int* searchState,const Adjacent& adjacent)
{
    int found[listedLeaves],foundCount=0;bool overflow=false;
    int stack[64],top=0;stack[top++]=0;
    while(top)
    {
        int index=stack[--top];Bvh node=tree[index];
        if(pairDisabled(node.body,body,disabledPairs,disabledPairCount,selfBodies,selfBodyCount,filters,filterCount)||
           boxesApart(query,boxes[index],margin)) continue;
        if(node.triangle<0)
        {
            if(top>61) { atomicExch(failure,2);return; }
            stack[top++]=node.left;stack[top++]=node.right;continue;
        }
        if(body==node.body&&adjacent(node.triangle)) continue;
        if(foundCount<listedLeaves) found[foundCount++]=index;else { overflow=true;break; }
    }
    listCandidates(found,foundCount,overflow,ranges,queryIndex,candidates,candidateCapacity,searchState);
}
struct VertexAdjacent
{
    const Map* maps;const Tri* tris;const Map& point;
    __device__ bool operator()(int triangle) const { return adjacentPoint(point,tris[triangle],maps); }
};
extern "C" __global__ void listVertexCandidates(const Map* maps,const V* positions,const Tri* tris,const Bvh* tree,const Box* boxes,int count,
    float margin,int* failure,const unsigned long long* disabledPairs,int disabledPairCount,const int* selfBodies,int selfBodyCount,
    const int2* filters,int filterCount,const V* motion,const int* subset,int2* ranges,int* candidates,int candidateCapacity,int* searchState,float skin)
{
    const int query=blockIdx.x*blockDim.x+threadIdx.x;if(query>=count||!searchState[0]) return;
    const int vertex=subset?subset[query]:query;const Map point=maps[vertex];
    listLeaves(tree,boxes,sweptPoint(positions[vertex],motion[vertex]),point.body,margin+skin,failure,disabledPairs,disabledPairCount,
        selfBodies,selfBodyCount,filters,filterCount,ranges,query,candidates,candidateCapacity,searchState,VertexAdjacent{maps,tris,point});
}
// A listed leaf is tested where the tree search would reach it: its swept box, as refit computes it, is in reach.
extern "C" __global__ void testVertexCandidates(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const Bvh* tree,
    Contact* cache,int* contactCount,int capacity,int count,float margin,int* failure,const int* incident,const V* motion,const int* subset,
    const int2* ranges,const int* candidates)
{
    const int query=blockIdx.x*blockDim.x+threadIdx.x;if(query>=count) return;
    const int2 range=ranges[query];if(range.y<=0) return;
    const int vertex=subset?subset[query]:query;
    const Map point=maps[vertex];const V p=positions[vertex];const bool incidentVertex=incident[vertex]!=0;
    bool movingPoint=movingRigid(point);for(int j=0;j<4;++j) movingPoint|=point.nodes[j]>=0;
    if(incidentVertex&&!movingPoint) return;
    const Box queryBox=sweptPoint(p,motion[vertex]);
    for(int i=0;i<range.y;++i)
    {
        const Bvh node=tree[candidates[range.x+i]];
        if(boxesApart(queryBox,sweptTriangle(positions,motion,tris[node.triangle]),margin)) continue;
        testVertexFace(nodes,maps,positions,tris,motion,cache,contactCount,capacity,failure,margin,vertex,point,p,incidentVertex,node.body,node.triangle);
    }
}
// Largest shift of any moving surface point's swept segment since the lists were built.
extern "C" __global__ void measureShift(const V* positions,const V* motion,const int* moving,int count,const V* built,int* searchState)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    float shift=0;
    if(i<count)
    {
        const int v=moving[i];const V p=positions[v],start=p-built[2*i],end=p+motion[v]-built[2*i+1];
        shift=sqrtf(fmaxf(dot(start,start),dot(end,end)));
        if(!(shift<3.402823466e38f)) shift=3.402823466e38f;
    }
    for(int offset=16;offset;offset/=2) shift=fmaxf(shift,__shfl_down_sync(0xffffffff,shift,offset));
    if((threadIdx.x&31)==0&&shift>0) atomicMax(reinterpret_cast<unsigned*>(searchState+4),__float_as_uint(shift));
}
// A listed pair stays complete while the query's and the leaf's swept boxes each moved at most half the skin.
extern "C" __global__ void decideSearch(int* searchState,float skin)
{
    if(threadIdx.x) return;
    const bool rebuild=!searchState[2]||2*__uint_as_float(unsigned(searchState[4]))>skin;
    searchState[0]=rebuild;searchState[4]=0;
    if(rebuild) {searchState[1]=0;searchState[2]=1;searchState[3]=0;}
}
extern "C" __global__ void recordSearch(const V* positions,const V* motion,const int* moving,int count,V* built,const int* searchState)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count||!searchState[0]) return;
    const int v=moving[i];built[2*i]=positions[v];built[2*i+1]=positions[v]+motion[v];
}
__device__ float clamp01(float x) { return fminf(1.f,fmaxf(0.f,x)); }
__device__ V corner(int i) { return {i==0?1.f:0.f,i==1?1.f:0.f,i==2?1.f:0.f}; }
// Adapted from PhysX distanceSegmentSegment.cuh; guard division for parallel edges.
__device__ void edgeParameters(V p,V d,V q,V e,float& s,float& t)
{
    V r=p-q;float a=dot(d,d),b=dot(d,e),c=dot(d,r),f=dot(e,r),ee=dot(e,e);
    float denominator=a*ee-b*b;
    float seed=denominator>1.e-6f?clamp01((b*f-c*ee)/denominator):.5f;
    t=clamp01((b*seed+f)*(ee>1.e-6f?1.f/ee:0.f));
    s=clamp01((b*t-c)*(a>1.e-6f?1.f/a:0.f));
}
__device__ V trianglePoint(const V* a,V w) { return a[0]*w.x+a[1]*w.y+a[2]*w.z; }
__device__ void closestCandidate(const V* a,const V* b,V wa,V wb,float& distance,V& bestA,V& bestB)
{
    V delta=trianglePoint(a,wa)-trianglePoint(b,wb);float d=dot(delta,delta);
    if(d<distance) { distance=d;bestA=wa;bestB=wb; }
}
__device__ float triangleWitnessRoundoff(const V* a,const V* b)
{
    float scale=0;
    for(int i=0;i<3;++i)
    {
        scale=fmaxf(scale,fmaxf(fabsf(a[i].x),fmaxf(fabsf(a[i].y),fabsf(a[i].z))));
        scale=fmaxf(scale,fmaxf(fabsf(b[i].x),fmaxf(fabsf(b[i].y),fabsf(b[i].z))));
    }
    // Reconstructing the same intersection from two FP32 triangles need not give identical points.
    return 8.f*1.1920928955078125e-7f*scale;
}
__device__ void edgeFaceCandidate(const V* a,const V* b,int i,bool reverse,float tolerance,float& distance,V& bestA,V& bestB)
{
    int j=(i+1)%3;V normal=cross(b[1]-b[0],b[2]-b[0]),edge=a[j]-a[i];
    float denominator=dot(edge,normal);if(fabsf(denominator)<1.e-16f) return;
    float t=dot(b[0]-a[i],normal)/denominator;if(t<0||t>1) return;
    V p=a[i]+edge*t,wb=closestWeights(p,b[0],b[1],b[2]);
    V d=p-trianglePoint(b,wb);if(dot(d,d)>tolerance*tolerance) return;
    V wa=corner(i)*(1-t)+corner(j)*t;
    if(reverse) closestCandidate(b,a,wb,wa,distance,bestA,bestB);
    else closestCandidate(a,b,wa,wb,distance,bestA,bestB);
}
__device__ float closestTriangleWeights(const V* a,const V* b,V& wa,V& wb)
{
    float best=3.402823466e38f,tolerance=triangleWitnessRoundoff(a,b);wa=wb=corner(0);
    for(int k=0;k<3;++k)
    {
        closestCandidate(a,b,corner(k),closestWeights(a[k],b[0],b[1],b[2]),best,wa,wb);
        closestCandidate(a,b,closestWeights(b[k],a[0],a[1],a[2]),corner(k),best,wa,wb);
        edgeFaceCandidate(a,b,k,false,tolerance,best,wa,wb);edgeFaceCandidate(b,a,k,true,tolerance,best,wa,wb);
        for(int j=0;j<3;++j)
        {
            float u,v;edgeParameters(a[k],a[(k+1)%3]-a[k],b[j],b[(j+1)%3]-b[j],u,v);
            closestCandidate(a,b,corner(k)*(1-u)+corner((k+1)%3)*u,corner(j)*(1-v)+corner((j+1)%3)*v,best,wa,wb);
        }
    }
    return best;
}
__device__ bool movingTriangle(Tri t,const Map* maps,const Node* nodes)
{
    if(rigidIndex(maps[t.v[0]])>=0) return activeRigids[rigidIndex(maps[t.v[0]])].w>0;
    for(int i=0;i<3;++i) for(int j=0;j<4;++j)
        if(maps[t.v[i]].nodes[j]>=0&&nodes[maps[t.v[i]].nodes[j]].w>0) return true;
    return false;
}
// Candidate metric adapted from PhysX triangletriangle.cuh (Apache-2.0).
// Keep signed SAT separation separate from the narrowphase witness distance.
__device__ float triangleSeparation(const V* a,const V* b,V an,V bn,float tolerance)
{
    float sep=fminf(dot(an,b[0]-a[0]),fminf(dot(an,b[1]-a[0]),dot(an,b[2]-a[0])));
    sep=fmaxf(sep,fminf(dot(bn,a[0]-b[0]),fminf(dot(bn,a[1]-b[0]),dot(bn,a[2]-b[0]))));
    if(sep>tolerance) return sep;
    V ae[3]={a[1]-a[0],a[2]-a[0],a[2]-a[1]};
    V be[3]={b[1]-b[0],b[2]-b[0],b[2]-b[1]};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j)
    {
        V axis=cross(ae[i],be[j]);float n2=dot(axis,axis);
        if(n2<=1.e-5f) continue;
        axis=axis*rsqrtf(n2);
        float alo=dot(axis,a[0]),ahi=alo,blo=dot(axis,b[0]),bhi=blo;
        for(int k=1;k<3;++k)
        {
            float ap=dot(axis,a[k]),bp=dot(axis,b[k]);
            alo=fminf(alo,ap);ahi=fmaxf(ahi,ap);blo=fminf(blo,bp);bhi=fmaxf(bhi,bp);
        }
        sep=fmaxf(sep,fmaxf(blo-ahi,alo-bhi));
        if(sep>tolerance) return sep;
    }
    return sep;
}
__device__ __forceinline__ bool adjacentTriangles(const Map* maps,const Tri& ta,const Tri& tb)
{
    bool adjacent=false;for(int k=0;k<3;++k) adjacent|=adjacentPoint(maps[ta.v[k]],tb,maps);
    return adjacent;
}
// Triangle-pair test of one leaf, shared by the tree search and the listed candidates; keeps the four closest pairs.
__device__ __forceinline__ void testTrianglePair(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const V* motion,float margin,
    int indexA,const Tri& ta,int body,const V* a,V an,float motionA,int bodyB,int triangle,Contact* best,float* distances,int& found)
{
    Tri tb=tris[triangle];bool dynamicB=movingTriangle(tb,maps,nodes);
    if(body==bodyB&&adjacentTriangles(maps,ta,tb)) return;
    // Volume vertex contacts cannot cover crossings between triangle edges.
    if(dynamicB&&triangle<indexA) return;
    V b[3]={positions[tb.v[0]],positions[tb.v[1]],positions[tb.v[2]]};
    V bn=cross(b[1]-b[0],b[2]-b[0]);float n2=dot(bn,bn);if(n2<1.e-20f) return;
    if(!dynamicB&&dot((a[0]+a[1]+a[2])*(1.f/3.f)-b[0],bn)<0) return;
    bn=bn*rsqrtf(n2);
    const float reach=margin+motionA+triangleMotion(motion,tb);
    float separation=triangleSeparation(a,b,an,bn,reach);
    if(separation>=reach) return;
    V wa=corner(0),wb=corner(0),normal=bn;
    // Keep the four closest; replace the farthest only once all four slots hold candidates.
    int slot;
    if(found<4) slot=found++;
    else { slot=0;for(int j=1;j<4;++j) if(distances[j]>distances[slot]) slot=j;if(separation>=distances[slot]) return; }
    best[slot]={ta.v[0],triangle,wb,normal,indexA,wa};distances[slot]=separation;
}
// ranges: with candidate lists, the queries they cover are left to testTriangleCandidates.
extern "C" __global__ void discoverTriangleContacts(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,
    const Bvh* tree,const Box* boxes,Contact* cache,int* contactCount,int capacity,int count,float margin,int* failure,
    const unsigned long long* disabledPairs,int disabledPairCount,const int* selfBodies,int selfBodyCount,const int2* filters,int filterCount,const V* motion,
    const int* subset,const int2* ranges)
{
    int indexA=blockIdx.x*blockDim.x+threadIdx.x;if(indexA>=count||(ranges&&ranges[indexA].y>=0)) return;if(subset) indexA=subset[indexA];
    Tri ta=tris[indexA];if(!movingTriangle(ta,maps,nodes)) return;
    const float motionA=triangleMotion(motion,ta);
    V a[3]={positions[ta.v[0]],positions[ta.v[1]],positions[ta.v[2]]};
    V an=cross(a[1]-a[0],a[2]-a[0]);if(dot(an,an)<1.e-20f) return;
    an=an*rsqrtf(dot(an,an));
    Box bound=sweptTriangle(positions,motion,ta);
    int body=maps[ta.v[0]].body,stack[64],top=0;stack[top++]=0;
    Contact best[4];float distances[4]={0,0,0,0};int found=0;
    while(top)
    {
        int index=stack[--top];Bvh node=tree[index];Box box=boxes[index];
        if(pairDisabled(node.body,body,disabledPairs,disabledPairCount,selfBodies,selfBodyCount,filters,filterCount)||bound.high.x<box.low.x-margin||bound.low.x>box.high.x+margin||
            bound.high.y<box.low.y-margin||bound.low.y>box.high.y+margin||bound.high.z<box.low.z-margin||bound.low.z>box.high.z+margin) continue;
        if(node.triangle<0)
        {
            if(top>61) { atomicExch(failure,2);return; }
            stack[top++]=node.left;stack[top++]=node.right;continue;
        }
        testTrianglePair(nodes,maps,positions,tris,motion,margin,indexA,ta,body,a,an,motionA,node.body,node.triangle,best,distances,found);
    }
    for(int i=0;i<found;++i)
    {
        int slot=atomicAdd(contactCount,1);if(slot>=capacity) { atomicExch(failure,4);continue; }cache[slot]=best[i];
    }
}
struct TriangleAdjacent
{
    const Map* maps;const Tri* tris;const Tri& ta;
    __device__ bool operator()(int triangle) const { return adjacentTriangles(maps,ta,tris[triangle]); }
};
extern "C" __global__ void listTriangleCandidates(const Map* maps,const V* positions,const Tri* tris,const Bvh* tree,const Box* boxes,int count,
    float margin,int* failure,const unsigned long long* disabledPairs,int disabledPairCount,const int* selfBodies,int selfBodyCount,
    const int2* filters,int filterCount,const V* motion,const int* subset,int2* ranges,int* candidates,int candidateCapacity,int* searchState,float skin)
{
    const int query=blockIdx.x*blockDim.x+threadIdx.x;if(query>=count||!searchState[0]) return;
    const Tri ta=tris[subset?subset[query]:query];
    listLeaves(tree,boxes,sweptTriangle(positions,motion,ta),maps[ta.v[0]].body,margin+skin,failure,disabledPairs,disabledPairCount,
        selfBodies,selfBodyCount,filters,filterCount,ranges,query,candidates,candidateCapacity,searchState,TriangleAdjacent{maps,tris,ta});
}
extern "C" __global__ void testTriangleCandidates(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const Bvh* tree,
    Contact* cache,int* contactCount,int capacity,int count,float margin,int* failure,const V* motion,const int* subset,
    const int2* ranges,const int* candidates)
{
    const int query=blockIdx.x*blockDim.x+threadIdx.x;if(query>=count) return;
    const int2 range=ranges[query];if(range.y<=0) return;
    const int indexA=subset?subset[query]:query;
    Tri ta=tris[indexA];if(!movingTriangle(ta,maps,nodes)) return;
    const float motionA=triangleMotion(motion,ta);
    V a[3]={positions[ta.v[0]],positions[ta.v[1]],positions[ta.v[2]]};
    V an=cross(a[1]-a[0],a[2]-a[0]);if(dot(an,an)<1.e-20f) return;
    an=an*rsqrtf(dot(an,an));
    const Box bound=sweptTriangle(positions,motion,ta);const int body=maps[ta.v[0]].body;
    Contact best[4];float distances[4]={0,0,0,0};int found=0;
    for(int i=0;i<range.y;++i)
    {
        const Bvh node=tree[candidates[range.x+i]];
        if(boxesApart(bound,sweptTriangle(positions,motion,tris[node.triangle]),margin)) continue;
        testTrianglePair(nodes,maps,positions,tris,motion,margin,indexA,ta,body,a,an,motionA,node.body,node.triangle,best,distances,found);
    }
    for(int i=0;i<found;++i)
    {
        int slot=atomicAdd(contactCount,1);if(slot>=capacity) { atomicExch(failure,4);continue; }cache[slot]=best[i];
    }
}
// Adapted from PhysX SbSbMeshTreeTraverser exact-surface path: one nearest
// signed contact per source collision vertex and target deformable volume.
extern "C" __global__ void discoverVolumeContacts(const Map* maps,const V* positions,const Tri* tris,const Bvh* tree,
    const Box* boxes,const int* incident,const int* volumeBodies,int volumeCount,int vertexCount,
    Contact* cache,int* contactCount,int capacity,float margin,int* failure,const unsigned long long* disabledPairs,int disabledPairCount,const int* selfBodies,int selfBodyCount,const int2* filters,int filterCount,
    const int* subset)
{
    int job=blockIdx.x*blockDim.x+threadIdx.x;
    if(job>=vertexCount*volumeCount) return;
    int vertex=job%vertexCount,target=volumeBodies[job/vertexCount];if(subset) vertex=subset[vertex];
    int source=maps[vertex].body;
    if(!incident[vertex]||pairDisabled(source,target,disabledPairs,disabledPairCount,selfBodies,selfBodyCount,filters,filterCount)) return;
    bool sourceVolume=false;for(int j=0;j<volumeCount;++j) sourceVolume|=volumeBodies[j]==source;
    if(!sourceVolume) return;
    V p=positions[vertex];int stack[64],top=0;stack[top++]=0;
    float best=margin*margin;Contact result={};result.triangle=-1;
    while(top)
    {
        int index=stack[--top];Bvh node=tree[index];Box box=boxes[index];
        if((node.body>=0&&node.body!=target)||p.x<box.low.x-margin||p.x>box.high.x+margin||
            p.y<box.low.y-margin||p.y>box.high.y+margin||p.z<box.low.z-margin||p.z>box.high.z+margin) continue;
        if(node.triangle<0)
        {
            if(top>61) { atomicExch(failure,2);return; }
            stack[top++]=node.left;stack[top++]=node.right;continue;
        }
        Tri t=tris[node.triangle];
        if(source==target&&adjacentPoint(maps[vertex],t,maps)) continue;
        V a=positions[t.v[0]],b=positions[t.v[1]],c=positions[t.v[2]];
        V n=cross(b-a,c-a);float area=dot(n,n);if(area<=0||!isfinite(area)) continue;
        V bary=closestWeights(p,a,b,c),delta=p-(a*bary.x+b*bary.y+c*bary.z);
        float d2=dot(delta,delta);if(d2>=best) continue;
        float length=sqrtf(d2),side=dot(delta,n)<0?-1.f:1.f;
        V normal=length>1.e-10f?delta*(side/length):n*rsqrtf(area);
        result={vertex,node.triangle,bary,normal,-1,{1,0,0}};result.state=16;best=d2;
    }
    if(result.triangle>=0)
    {
        int slot=atomicAdd(contactCount,1);if(slot>=capacity) { atomicExch(failure,4);return; }cache[slot]=result;
    }
}
// Frozen surface parts (rigids with no inverse mass and no velocity) keep their positions, motion and boxes,
// so each substep updates and queries only these subsets; the discovery kernels would skip frozen elements anyway.
// counts: moving vertices, queried vertices, volume vertices, moving leaves. Without fill, only counts.
extern "C" __global__ void partitionVertices(const Map* maps,const int* incident,const int* frozen,const int* volumeBodies,int volumeCount,int count,
    int* moving,int* queried,int* volume,int* counts,int fill)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    const Map m=maps[i];const bool still=rigidIndex(m)>=0&&frozen[rigidIndex(m)];
    if(!still) {int slot=atomicAdd(counts,1);if(fill) moving[slot]=i;}
    if(!still||!incident[i]) {int slot=atomicAdd(counts+1,1);if(fill) queried[slot]=i;}
    bool inVolume=false;for(int j=0;j<volumeCount;++j) inVolume|=volumeBodies[j]==m.body;
    if(inVolume&&incident[i]) {int slot=atomicAdd(counts+2,1);if(fill) volume[slot]=i;}
}
// Also marks moving leaves and their ancestors in marks.
extern "C" __global__ void partitionLeaves(const Map* maps,const Tri* tris,const Bvh* tree,const int* leaves,const int* frozen,int count,
    int* movingLeaves,int* movingTriangles,int* marks,int* counts,int fill)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    const int leaf=leaves[i],triangle=tree[leaf].triangle;const Map m=maps[tris[triangle].v[0]];
    if(rigidIndex(m)>=0&&frozen[rigidIndex(m)]) return;
    const int slot=atomicAdd(counts+3,1);if(!fill) return;
    movingLeaves[slot]=leaf;movingTriangles[slot]=triangle;
    for(int n=leaf;n>=0&&atomicExch(marks+n,1)==0;n=tree[n].parent) {}
}
extern "C" __global__ void countMovingChildren(const Bvh* tree,const int* marks,unsigned char* need,int count)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    const Bvh node=tree[i];need[i]=node.triangle<0&&marks[i]?(unsigned char)(marks[node.left]+marks[node.right]):0;
}
// One warp per pair, preserving the cooperative layout of PhysX's GJK/EPA.
extern "C" __global__ void refineTriangleContacts(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,
    Contact* cache,const int* contactCount,int capacity,float margin,int* failure,const V* motion)
{
    struct Scratch { physx::PxVec3 a[4],b[4];schlock::GjkCachedData cached;schlock::GjkOutput output;physx::squawk::EpaScratch epa; };
    __shared__ __align__(16) unsigned char storage[4*sizeof(Scratch)];
    Scratch& s=reinterpret_cast<Scratch*>(storage)[threadIdx.y];
    int count=min(*contactCount,capacity);
    for(int i=blockIdx.x*blockDim.y+threadIdx.y;i<count;i+=gridDim.x*blockDim.y)
    {
        Contact c=cache[i];if(c.triangleA<0) continue;
        Tri ta=tris[c.triangleA],tb=tris[c.triangle];
        const float reach=margin+triangleMotion(motion,ta)+triangleMotion(motion,tb);
        if(threadIdx.x<3)
        {
            V a=positions[ta.v[threadIdx.x]],b=positions[tb.v[threadIdx.x]];
            s.a[threadIdx.x]={float(a.x),float(a.y),float(a.z)};s.b[threadIdx.x]={float(b.x),float(b.y),float(b.z)};
        }
        if(threadIdx.x==0) { s.cached.size=0;s.a[3]=s.b[3]=physx::PxVec3(0); }
        __syncwarp();
        auto dir=(s.a[0]+s.a[1]+s.a[2]-s.b[0]-s.b[1]-s.b[2])*(1.f/3.f);
        if(dir.magnitudeSquared()==0) dir={1,0,0};
        const float ratio=1.f-.000225f;
        auto result=physx::squawk::gjk(s.a,3,s.b,3,dir,reach,ratio,s.output,s.cached);
        __syncwarp();
        if(result!=schlock::GjkResult::eDISTANT && (result!=schlock::GjkResult::eCLOSE||s.output.closestPointDir.dot(s.output.direction)<.999f))
        {
            result=physx::squawk::epa(s.epa,s.a,3,s.b,3,&s.cached,ratio,1.e-6f,s.output);
            __syncwarp();
            if(s.output.degenerate)
            {
                if(threadIdx.x==0) s.cached.size=0;__syncwarp();
                physx::squawk::gjk(s.a,3,s.b,3,physx::PxVec3(0,1,0),reach,ratio,s.output,s.cached);
                __syncwarp();
                result=physx::squawk::epa(s.epa,s.a,3,s.b,3,&s.cached,ratio,1.e-6f,s.output);
            }
        }
        __syncwarp();
        if(threadIdx.x==0)
        {
            if(result==schlock::GjkResult::eDISTANT) c.state=4;
            else
            {
                auto n=s.output.direction.getNormalized();V normal={-n.x,-n.y,-n.z};
                auto pa=s.output.closestPointA,pb=s.output.closestPointB;
                if(!isfinite(n.x)||!isfinite(n.y)||!isfinite(n.z)||!isfinite(pa.x)||!isfinite(pa.y)||!isfinite(pa.z)||
                    !isfinite(pb.x)||!isfinite(pb.y)||!isfinite(pb.z))
                {
                    c.state|=32; // Complete singular triangle witnesses in a separate kernel.
                }
                else if(!movingTriangle(tb,maps,nodes)&&dot(normal,cross(positions[tb.v[1]]-positions[tb.v[0]],positions[tb.v[2]]-positions[tb.v[0]]))<0) c.state=4;
                else
                {
                    c.normal=normal;
                    // GJK's second witness is reconstructed from its distance bound;
                    // retain it exactly for the PhysX contact-to-tet remapping.
                    c.simA.offset={pa.x,pa.y,pa.z};c.simB.offset={pb.x,pb.y,pb.z};c.state|=8;
                    c.baryA=closestWeights({pa.x,pa.y,pa.z},positions[ta.v[0]],positions[ta.v[1]],positions[ta.v[2]]);
                    c.bary=closestWeights({pb.x,pb.y,pb.z},positions[tb.v[0]],positions[tb.v[1]],positions[tb.v[2]]);
                }
            }
            cache[i]=c;
        }
        __syncwarp();
    }
}
extern "C" __global__ void completeTriangleContacts(const V* positions,const Tri* tris,Contact* cache,const int* contactCount,int capacity,float margin,int* failure,const V* motion)
{
    int count=min(*contactCount,capacity);
    for(int i=blockIdx.x*blockDim.x+threadIdx.x;i<count;i+=blockDim.x*gridDim.x)
    {
        if(!(cache[i].state&32)) continue;
        Contact c=cache[i];c.state&=~32;Tri ta=tris[c.triangleA],tb=tris[c.triangle];
        // EPA can have a singular witness for intersecting zero-thickness triangles.
        // Keeping this rare geometric fallback separate preserves the GJK kernel's register budget.
        V a[3]={positions[ta.v[0]],positions[ta.v[1]],positions[ta.v[2]]};
        V b[3]={positions[tb.v[0]],positions[tb.v[1]],positions[tb.v[2]]};
        float d2=closestTriangleWeights(a,b,c.baryA,c.bary);
        if(!isfinite(d2)||!isfinite(dot(c.normal,c.normal))) {atomicExch(failure,1);c.state=4;}
        else
        {
            c.simA.offset=trianglePoint(a,c.baryA);c.simB.offset=trianglePoint(b,c.bary);c.state|=8;
            const float reach=margin+triangleMotion(motion,ta)+triangleMotion(motion,tb);
            if(d2>reach*reach) c.state|=4;
        }
        cache[i]=c;
    }
}
__device__ bool remapContactPoint(V point,int body,const Node* nodes,const Tet* tets,const int* tetBodies,int tetCount,
    int triangle,const int* offsets,const int* candidates,Map& result)
{
    float best=3.402823466e38f;bool found=false;
    const int faces[4][3]={{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    int begin=triangle<0?0:offsets[triangle],end=triangle<0?tetCount:offsets[triangle+1];
    for(int candidate=begin;candidate<end;++candidate)
    {
        int i=triangle<0?candidate:candidates[candidate];
        if(tetBodies[i]!=body) continue;
        Tet tet=tets[i];V x[4];for(int j=0;j<4;++j) x[j]=nodePosition(nodes[tet.n[j]]);
        V u=x[1]-x[0],v=x[2]-x[0],w=x[3]-x[0],q=point-x[0];float det=dot(u,cross(v,w));
        if(fabsf(det)>1.e-16f)
        {
            float b[4];b[1]=dot(q,cross(v,w))/det;b[2]=dot(u,cross(q,w))/det;b[3]=dot(u,cross(v,q))/det;b[0]=1-b[1]-b[2]-b[3];
            if(b[0]>=0&&b[1]>=0&&b[2]>=0&&b[3]>=0)
            {
                result={{tet.n[0],tet.n[1],tet.n[2],tet.n[3]},{b[0],b[1],b[2],b[3]},{0,0,0},body};return true;
            }
        }
        for(int face=0;face<4;++face)
        {
            int a=faces[face][0],b=faces[face][1],c=faces[face][2];V n=cross(x[b]-x[a],x[c]-x[a]);if(dot(n,n)<1.e-20f) continue;
            V bc=closestWeights(point,x[a],x[b],x[c]);V delta=point-(x[a]*bc.x+x[b]*bc.y+x[c]*bc.z);float d=dot(delta,delta);
            if(d<best)
            {
                best=d;found=true;result={{tet.n[0],tet.n[1],tet.n[2],tet.n[3]},{0,0,0,0},{0,0,0},body};
                result.weights[a]=bc.x;result.weights[b]=bc.y;result.weights[c]=bc.z;
            }
        }
    }
    return found;
}
extern "C" __global__ void prepareContacts(const Node* nodes,const Tet* tets,const int* tetBodies,int tetCount,
    const int* offsets,const int* candidates,const V* accumulated,const Map* maps,const Tri* tris,Contact* cache,const int* contactCount,int capacity,
    const float* friction,int frictionCount)
{
    int count=min(*contactCount,capacity);
    for(int i=blockIdx.x*blockDim.x+threadIdx.x;i<count;i+=blockDim.x*gridDim.x)
    {
        Contact c=cache[i];if(c.state&4) continue;Tri tb=tris[c.triangle];
        V pb=mappedPosition(nodes,maps[tb.v[0]])*c.bary.x+mappedPosition(nodes,maps[tb.v[1]])*c.bary.y+mappedPosition(nodes,maps[tb.v[2]])*c.bary.z;
        V pa;bool dynamicA=false,dynamicB=false;int bodyA=maps[c.vertex].body,bodyB=maps[tb.v[0]].body;
        if(c.triangleA<0) { pa=mappedPosition(nodes,maps[c.vertex]);for(int j=0;j<4;++j) dynamicA|=maps[c.vertex].nodes[j]>=0; }
        else
        {
            Tri ta=tris[c.triangleA];pa=mappedPosition(nodes,maps[ta.v[0]])*c.baryA.x+mappedPosition(nodes,maps[ta.v[1]])*c.baryA.y+mappedPosition(nodes,maps[ta.v[2]])*c.baryA.z;
            for(int j=0;j<3;++j) for(int k=0;k<4;++k) dynamicA|=maps[ta.v[j]].nodes[k]>=0;
        }
        for(int j=0;j<3;++j) for(int k=0;k<4;++k) dynamicB|=maps[tb.v[j]].nodes[k]>=0;
        // Contact gradients must follow the embeddings that move both soft surfaces.
        bool surfaceSupport=dynamicA&&dynamicB;
        if((c.state&8)&&!surfaceSupport) { pa=c.simA.offset;pb=c.simB.offset; }
        c.simA={{-1,-1,-1,-1},{0,0,0,0},pa,bodyA};c.simB={{-1,-1,-1,-1},{0,0,0,0},pb,bodyB};
        // PhysX's rigid-volume writer remaps the rigid witness point onto the volume.
        V remapA=dynamicA&&!dynamicB?pb:pa;
        bool materialSupport=dynamicA&&!dynamicB&&c.triangleA>=0;
        if(materialSupport)
        {
            Tri ta=tris[c.triangleA];
            for(int j=0;j<3;++j) for(int k=0;k<4;++k) if(maps[ta.v[j]].weights[k]<0) materialSupport=false;
        }
        bool a=!dynamicA||materialSupport||surfaceSupport;
        if(c.state&16) { c.simA=maps[c.vertex];a=true; }
        else if(dynamicA&&!materialSupport&&!surfaceSupport) a=remapContactPoint(remapA,bodyA,nodes,tets,tetBodies,tetCount,c.triangleA,offsets,candidates,c.simA);
        bool b=!dynamicB||surfaceSupport||remapContactPoint(pb,bodyB,nodes,tets,tetBodies,tetCount,c.triangle,offsets,candidates,c.simB);
        // Keep the force on the collision triangle's material when nearby elements fold over it.
        c.prepared=surfaceSupport?3:(a&&b?(materialSupport?2:1):0);
        int rigidA=rigidIndex(maps[c.vertex]),rigidB=rigidIndex(maps[tb.v[0]]);
        if(rigidA>=0) {c.simA.nodes[0]=-2-rigidA;c.simA.offset=rotate(qconj(activeRigids[rigidA].q),pa-activeRigids[rigidA].p);}
        if(rigidB>=0) {c.simB.nodes[0]=-2-rigidB;c.simB.offset=rotate(qconj(activeRigids[rigidB].q),pb-activeRigids[rigidB].p);}
        c.impulse=0;c.state=(!(dynamicA||(rigidA>=0&&activeRigids[rigidA].w>0))||!(dynamicB||(rigidB>=0&&activeRigids[rigidB].w>0)))?1:0;
        c.tangentImpulse={0,0,0};
        c.friction=bodyA>=0&&bodyA<frictionCount&&bodyB>=0&&bodyB<frictionCount?
            fminf(10.f,friction[bodyA]*friction[bodyB]):0.f;
        c.bias=dot(pa-pb,c.normal)-dot(((materialSupport||surfaceSupport)?sourceTriangleDelta(c,accumulated,maps,tris):mappedDelta(accumulated,c.simA))-
            (surfaceSupport?targetTriangleDelta(c,accumulated,maps,tris):mappedDelta(accumulated,c.simB)),c.normal);
        cache[i]=c;
    }
}
extern "C" __global__ void countContacts(const Node* nodes,const V* accumulated,const Map* maps,const Tri* tris,Contact* cache,
    const int* contactCount,int capacity,int* references,float clearance,int velocityOnly,float dt)
{
    int count=min(*contactCount,capacity);
    for(int i=blockIdx.x*blockDim.x+threadIdx.x;i<count;i+=blockDim.x*gridDim.x)
    {
        Contact c=cache[i];if(c.state&4) continue;float C=separation(c,nodes,accumulated,maps,tris)-clearance;
        int ids[24];float weights[24];int used=contactSupport(c,maps,tris,ids,weights);
        if(velocityOnly)
        {
            V velocity={0,0,0};for(int j=0;j<used;++j) velocity=velocity+nodeVelocity(nodes[ids[j]])*weights[j];
            if(rigidIndex(c.simA)>=0) velocity=velocity+rigidVelocity(c.simA);
            if(rigidIndex(c.simB)>=0) velocity=velocity-rigidVelocity(c.simB);
            C=fmaxf(0.f,C)/dt+dot(velocity,c.normal);
        }
        if(C>=0&&!(c.state&2)&&c.impulse<=0) continue;
        if(c.state&1) cache[i].state|=2;
        // Zero-mass rigids (kinematic, static) never move, so they need no reference counts or impulses;
        // skipping them avoids atomic contention on large static bodies touched by many contacts.
        if(rigidIndex(c.simA)>=0&&activeRigids[rigidIndex(c.simA)].w>0) atomicAdd(rigidReferences+rigidIndex(c.simA),1);
        if(rigidIndex(c.simB)>=0&&activeRigids[rigidIndex(c.simB)].w>0) atomicAdd(rigidReferences+rigidIndex(c.simB),1);
        // PhysX bumpDbRefCountTet ignores barycentric contributions <= 1e-3.
        for(int j=0;j<used;++j) if(fabsf(weights[j])>1.e-3f && nodes[ids[j]].w>0) atomicAdd(references+ids[j],1);
    }
}
extern "C" __global__ void solveContacts(const Node* nodes,const V* accumulated,const Map* maps,const Tri* tris,Contact* cache,
    const int* contactCount,int capacity,const int* references,V* corrections,float clearance,int velocityOnly,float dt)
{
    int count=min(*contactCount,capacity);
    for(int i=blockIdx.x*blockDim.x+threadIdx.x;i<count;i+=blockDim.x*gridDim.x)
    {
        Contact c=cache[i];if(c.state&4) continue;float C=separation(c,nodes,accumulated,maps,tris)-clearance;
        int ids[24];float weights[24];int used=contactSupport(c,maps,tris,ids,weights);float denominator=0;
        if(velocityOnly)
        {
            V velocity={0,0,0};for(int j=0;j<used;++j) velocity=velocity+nodeVelocity(nodes[ids[j]])*weights[j];
            // Match PhysX: remove only velocity that closes the remaining gap within dt.
            if(rigidIndex(c.simA)>=0) velocity=velocity+rigidVelocity(c.simA);
            if(rigidIndex(c.simB)>=0) velocity=velocity-rigidVelocity(c.simB);
            C=fmaxf(0.f,C)/dt+dot(velocity,c.normal);
        }
        if(C>=0&&!(c.state&2)&&c.impulse<=0) continue;
        for(int j=0;j<used;++j) denominator+=weights[j]*weights[j]*nodes[ids[j]].w*references[ids[j]];
        float softWeight=denominator;
        if(rigidIndex(c.simA)>=0) denominator+=rigidWeight(c.simA,c.normal)*rigidReferences[rigidIndex(c.simA)];
        if(rigidIndex(c.simB)>=0) denominator+=rigidWeight(c.simB,c.normal)*rigidReferences[rigidIndex(c.simB)];
        if(denominator<1.e-15f) continue;
        float velocityError=velocityOnly?C:C/dt;
        float impulse=fmaxf(-velocityError/denominator,-c.impulse);
        cache[i].impulse=c.impulse+impulse;
        V deltaImpulse=c.normal*impulse;
        if(c.friction>0)
        {
            // PhysX TGS: oppose contact drift, with one Coulomb budget across all iterations.
            V relative={0,0,0};
            for(int j=0;j<used;++j)
                relative=relative+(velocityOnly?nodeVelocity(nodes[ids[j]]):accumulated[ids[j]]*(1.f/dt))*weights[j];
            if(rigidIndex(c.simA)>=0) relative=relative+(velocityOnly?rigidVelocity(c.simA):rigidDelta(c.simA)*(1.f/dt));
            if(rigidIndex(c.simB)>=0) relative=relative-(velocityOnly?rigidVelocity(c.simB):rigidDelta(c.simB)*(1.f/dt));
            V tangent=relative-c.normal*dot(relative,c.normal);
            V target=c.tangentImpulse;float tangentLength=sqrtf(dot(tangent,tangent));
            if(tangentLength>0)
            {
                V u=tangent*(1.f/tangentLength),v=cross(c.normal,u);
                V responseU=u*softWeight+rigidResponse(c.simA,u)+rigidResponse(c.simB,u);
                V responseV=v*softWeight+rigidResponse(c.simA,v)+rigidResponse(c.simB,v);
                float a=dot(u,responseU),b=dot(v,responseU),d=dot(v,responseV),det=a*d-b*b;
                if(det>0) target=target-u*(tangentLength*d/det)+v*(tangentLength*b/det);
            }
            float limit=c.friction*cache[i].impulse,length=sqrtf(dot(target,target));
            if(length>limit) target=target*(limit/length);
            deltaImpulse=deltaImpulse+target-c.tangentImpulse;
            cache[i].tangentImpulse=target;
        }
        Map ends[2]={c.simA,c.simB};
        for(int side=0;side<2;++side) if(rigidIndex(ends[side])>=0&&activeRigids[rigidIndex(ends[side])].w>0)
        {
            int id=rigidIndex(ends[side]);V impulse=deltaImpulse*(side?-1.f:1.f);
            add(rigidImpulse+id,impulse);add(rigidTorqueImpulse+id,cross(rotate(activeRigids[id].q,ends[side].offset),impulse));
        }
        V correction=deltaImpulse*(velocityOnly?1.f:dt);
        // Refcount-inflated scatter divided by max(refcount,1) at application:
        // positive counts cancel, but an unreferenced node receives no impulse.
        for(int j=0;j<used;++j) if(references[ids[j]]>0) add(corrections+ids[j],correction*(weights[j]*nodes[ids[j]].w));
    }
}
extern "C" __global__ void applyContactVelocities(Node* nodes,const V* corrections,int count)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i<count) addVelocity(nodes[i],corrections[i]);
}
extern "C" __global__ void applyContacts(Node* nodes,const V* corrections,V* accumulated,int count,float dt)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    addPosition(nodes[i],corrections[i]);addVelocity(nodes[i],corrections[i]*(1.f/dt));accumulated[i]=accumulated[i]+corrections[i];
}
extern "C" __global__ void embed(const Node* nodes,const Tet* tets,int tetCount,const V* points,Map* maps,
    int count,int begin,int end,int body,int* failure)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    V p=points[i];float best=3.402823466e38f;Map result={{-1,-1,-1,-1},{0,0,0,0},{0,0,0},body};
    const int faces[4][3]={{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    for(int t=0;t<tetCount;++t)
    {
        Tet tet=tets[t];bool eligible=true;for(int j=0;j<4;++j) if(tet.n[j]<begin||tet.n[j]>=end) eligible=false;
        if(!eligible) continue;
        V x[4];for(int j=0;j<4;++j) x[j]=nodePosition(nodes[tet.n[j]]);
        M rest={{{tet.rest[0],tet.rest[1],tet.rest[2]},{tet.rest[3],tet.rest[4],tet.rest[5]},{tet.rest[6],tet.rest[7],tet.rest[8]}}};
        V b=mul(rest,p-x[0]);float w[4]={1-b.x-b.y-b.z,b.x,b.y,b.z};
        bool inside=true;for(int j=0;j<4;++j) if(w[j]<0) inside=false;
        float distance=0;
        if(!inside)
        {
            distance=3.402823466e38f;
            for(int f=0;f<4;++f)
            {
                V a=x[faces[f][0]],b=x[faces[f][1]],c=x[faces[f][2]],bary=closestWeights(p,a,b,c);
                V d=p-(a*bary.x+b*bary.y+c*bary.z);distance=fminf(distance,dot(d,d));
            }
        }
        if(distance<best)
        {
            best=distance;for(int j=0;j<4;++j) {result.nodes[j]=tet.n[j];result.weights[j]=w[j];}
            if(inside) break;
        }
    }
    if(result.nodes[0]<0) atomicExch(failure,3);
    maps[i]=result;
}

struct EndpointPosition { V high,low; };
__device__ EndpointPosition endpointPosition(Endpoint e,const Node* nodes,const Rigid* bodies)
{
    EndpointPosition p={e.point,e.pointLow};
    if(e.rigid>=0)
    {
        Rigid r=bodies[e.rigid];V u={r.q.x,r.q.y,r.q.z};
        // Keep translation and small rotation corrections separate from the large local offset.
        compensatedAdd(p.high,p.low,cross(u,cross(u,e.point)+e.point*r.q.w)*2.f);
        compensatedAdd(p.high,p.low,rotate(r.q,e.pointLow)-e.pointLow);
        compensatedAdd(p.high,p.low,r.p);compensatedAdd(p.high,p.low,r.pLow);
    }
    else for(int j=0;j<4;++j) if(e.nodes[j]>=0)
    {
        Node n=nodes[e.nodes[j]];
        compensatedAdd(p.high,p.low,n.p*e.weights[j]);compensatedAdd(p.high,p.low,n.pLow*e.weights[j]);
    }
    return p;
}
__device__ V endpointResponse(Endpoint e,const Node* nodes,const Rigid* bodies,V impulse)
{
    if(e.rigid>=0) {Rigid r=bodies[e.rigid];V arm=rotate(r.q,e.point);return impulse*r.w+cross(inverseInertia(r,cross(arm,impulse)),arm);}
    float w=0;for(int j=0;j<4;++j) if(e.nodes[j]>=0) w+=nodes[e.nodes[j]].w*e.weights[j]*e.weights[j];return impulse*w;
}
__device__ void correctEndpoint(Endpoint e,Node* nodes,Rigid* bodies,V* accumulated,V impulse,float dt)
{
    if(e.rigid>=0)
    {
        Rigid r=bodies[e.rigid];if(r.w==0) return;
        V L=angularMomentum(r)+cross(rotate(r.q,e.point),impulse);
        V dx=impulse*(r.w*dt),angle=inverseInertia(r,cross(rotate(r.q,e.point),impulse))*dt;
        r.v=r.v+impulse*r.w;compensatedAdd(r.p,r.pLow,dx);r.q=advance(r.q,angle);r.omega=inverseInertia(r,L);bodies[e.rigid]=r;
    }
    else for(int j=0;j<4;++j) if(e.nodes[j]>=0)
    {
        int n=e.nodes[j];V dv=impulse*(nodes[n].w*e.weights[j]);addVelocity(nodes[n],dv);
        V dx=dv*dt;addPosition(nodes[n],dx);accumulated[n]=accumulated[n]+dx;
    }
}
__device__ void solveAttachment(Node* nodes,Rigid* bodies,V* accumulated,Attachment a,float dt)
{
    auto pa=endpointPosition(a.a,nodes,bodies),pb=endpointPosition(a.b,nodes,bodies);
    V error=(pa.high-pb.high)+(pa.low-pb.low);
    V axis[3]={{1,0,0},{0,1,0},{0,0,1}},columns[3];float alpha=a.compliance/(dt*dt);
    for(int j=0;j<3;++j) columns[j]=endpointResponse(a.a,nodes,bodies,axis[j])+endpointResponse(a.b,nodes,bodies,axis[j])+axis[j]*alpha;
    float det=dot(columns[0],cross(columns[1],columns[2]));if(det<=0) return;
    V impulse={-dot(error,cross(columns[1],columns[2]))/(det*dt),-dot(columns[0],cross(error,columns[2]))/(det*dt),-dot(columns[0],cross(columns[1],error))/(det*dt)};
    correctEndpoint(a.a,nodes,bodies,accumulated,impulse,dt);correctEndpoint(a.b,nodes,bodies,accumulated,impulse*-1,dt);
}
extern "C" __global__ void solveAttachments(Node* nodes,Rigid* bodies,V* accumulated,const Attachment* attachments,int begin,int count,float dt)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;solveAttachment(nodes,bodies,accumulated,attachments[begin+i],dt);
}
// All anchors on one rigid solved together: node i moves by c_i*(J_i y - e_i) and the rigid by y=(dx,dtheta),
// with (I + M^-1 sum c_i J_i^T J_i) y = M^-1 sum c_i J_i^T e_i, c_i=1/(w_i+alpha_i), J_i y = dx + dtheta x r_i.
struct AttachmentGroup { int begin,count,rigid,unused; };
__device__ V inertiaTimes(Rigid r,V v)
{
    V l=rotate(qconj(r.q),v);
    return rotate(r.q,V{r.invI.x>0?l.x/r.invI.x:0,r.invI.y>0?l.y/r.invI.y:0,r.invI.z>0?l.z/r.invI.z:0});
}
// The rigid is endpoint b; a is a node-weighted point.
__device__ void anchorTerms(const Attachment& a,const Node* nodes,const Rigid* bodies,float dt,V& error,V& arm,float& c)
{
    auto pa=endpointPosition(a.a,nodes,bodies),pb=endpointPosition(a.b,nodes,bodies);
    error=(pa.high-pb.high)+(pa.low-pb.low);arm=rotate(bodies[a.b.rigid].q,a.b.point);
    float w=0;for(int j=0;j<4;++j) if(a.a.nodes[j]>=0) w+=nodes[a.a.nodes[j]].w*a.a.weights[j]*a.a.weights[j];
    float d=w+a.compliance/(dt*dt);c=d>0?1.f/d:0;
}
extern "C" __global__ void solveRigidAnchorGroups(Node* nodes,Rigid* bodies,V* accumulated,const Attachment* anchors,const AttachmentGroup* groups,float dt)
{
    const AttachmentGroup g=groups[blockIdx.x];
    // C, R=sum c r, Q=sum c(|r|^2 I - r r^T) (xx,yy,zz,xy,xz,yz), sum c e, sum c r x e.
    double sum[16]={};
    for(int i=threadIdx.x;i<g.count;i+=blockDim.x)
    {
        V e,r;float c;anchorTerms(anchors[g.begin+i],nodes,bodies,dt,e,r,c);
        const double rr=double(dot(r,r));const V re=cross(r,e);
        sum[0]+=c;sum[1]+=double(c)*r.x;sum[2]+=double(c)*r.y;sum[3]+=double(c)*r.z;
        sum[4]+=c*(rr-double(r.x)*r.x);sum[5]+=c*(rr-double(r.y)*r.y);sum[6]+=c*(rr-double(r.z)*r.z);
        sum[7]-=double(c)*r.x*r.y;sum[8]-=double(c)*r.x*r.z;sum[9]-=double(c)*r.y*r.z;
        sum[10]+=double(c)*e.x;sum[11]+=double(c)*e.y;sum[12]+=double(c)*e.z;
        sum[13]+=double(c)*re.x;sum[14]+=double(c)*re.y;sum[15]+=double(c)*re.z;
    }
    __shared__ double warpSums[32][16];__shared__ double solution[6];
    for(int k=0;k<16;++k)
    {
        for(int offset=16;offset>0;offset/=2) sum[k]+=__shfl_down_sync(0xffffffffu,sum[k],offset);
        if((threadIdx.x&31)==0) warpSums[threadIdx.x/32][k]=sum[k];
    }
    __syncthreads();
    if(threadIdx.x==0)
    {
        for(int k=0;k<16;++k) {sum[k]=0;for(int warp=0;warp<int(blockDim.x+31)/32;++warp) sum[k]+=warpSums[warp][k];}
        const Rigid body=bodies[g.rigid];
        const double C=sum[0],R[3]={sum[1],sum[2],sum[3]};
        const double Q[3][3]={{sum[4],sum[7],sum[8]},{sum[7],sum[5],sum[9]},{sum[8],sum[9],sum[6]}};
        const double skew[3][3]={{0,-R[2],R[1]},{R[2],0,-R[0]},{-R[1],R[0],0}};
        double S[6][6]={};
        for(int i=0;i<3;++i) for(int j=0;j<3;++j)
        {
            S[i][j]=i==j?C:0;S[i][3+j]=-skew[i][j];S[3+i][j]=skew[i][j];S[3+i][3+j]=Q[i][j];
        }
        // M^-1 = diag(w I, world inverse inertia); a kinematic rigid (w==0) does not move.
        double inverseInertiaMatrix[3][3]={};
        if(body.w>0) for(int j=0;j<3;++j)
        {
            V column=inverseInertia(body,V{j==0?1.f:0.f,j==1?1.f:0.f,j==2?1.f:0.f});
            inverseInertiaMatrix[0][j]=column.x;inverseInertiaMatrix[1][j]=column.y;inverseInertiaMatrix[2][j]=column.z;
        }
        const double w=body.w>0?body.w:0;
        auto applyInverseMass=[&](const double* v,double* out)
        {
            for(int i=0;i<3;++i) out[i]=w*v[i];
            for(int i=0;i<3;++i) out[3+i]=inverseInertiaMatrix[i][0]*v[3]+inverseInertiaMatrix[i][1]*v[4]+inverseInertiaMatrix[i][2]*v[5];
        };
        double A[6][7];
        for(int j=0;j<6;++j)
        {
            double column[6],scaled[6];for(int i=0;i<6;++i) column[i]=S[i][j];
            applyInverseMass(column,scaled);for(int i=0;i<6;++i) A[i][j]=(i==j?1:0)+scaled[i];
        }
        {
            double b[6]={sum[10],sum[11],sum[12],sum[13],sum[14],sum[15]},rhs[6];applyInverseMass(b,rhs);
            for(int i=0;i<6;++i) A[i][6]=rhs[i];
        }
        for(int k=0;k<6;++k)
        {
            int pivot=k;for(int i=k+1;i<6;++i) if(fabs(A[i][k])>fabs(A[pivot][k])) pivot=i;
            if(pivot!=k) for(int j=0;j<7;++j) {double t=A[k][j];A[k][j]=A[pivot][j];A[pivot][j]=t;}
            const double inv=A[k][k]!=0?1/A[k][k]:0;
            for(int i=k+1;i<6;++i) {const double f=A[i][k]*inv;for(int j=k;j<7;++j) A[i][j]-=f*A[k][j];}
        }
        for(int k=5;k>=0;--k)
        {
            double v=A[k][6];for(int j=k+1;j<6;++j) v-=A[k][j]*solution[j];
            solution[k]=A[k][k]!=0?v/A[k][k]:0;
        }
    }
    __syncthreads();
    const V dx={float(solution[0]),float(solution[1]),float(solution[2])},dtheta={float(solution[3]),float(solution[4]),float(solution[5])};
    for(int i=threadIdx.x;i<g.count;i+=blockDim.x)
    {
        const Attachment a=anchors[g.begin+i];V e,r;float c;anchorTerms(a,nodes,bodies,dt,e,r,c);
        const V impulse=((dx+cross(dtheta,r))-e)*(c/dt);
        correctEndpoint(a.a,nodes,bodies,accumulated,impulse,dt);
    }
    __syncthreads();
    if(threadIdx.x) return;
    Rigid body=bodies[g.rigid];if(body.w==0) return;
    const V L=angularMomentum(body)+inertiaTimes(body,dtheta)*(1/dt);
    body.v=body.v+dx*(1/dt);compensatedAdd(body.p,body.pLow,dx);body.q=advance(body.q,dtheta);body.omega=inverseInertia(body,L);
    bodies[g.rigid]=body;
}
// Anchors sharing a rigid body each get their own color; one block runs a run of small colors
// so each color costs a barrier instead of a kernel launch. schedule holds (begin,count) per color.
extern "C" __global__ void solveAttachmentColors(Node* nodes,Rigid* bodies,V* accumulated,const Attachment* attachments,const int2* schedule,int first,int end,float dt)
{
    for(int c=first;c<end;++c)
    {
        const int2 range=schedule[c];
        for(int i=threadIdx.x;i<range.y;i+=blockDim.x) solveAttachment(nodes,bodies,accumulated,attachments[range.x+i],dt);
        __syncthreads();
    }
}
// Soft-to-soft attachments solved all at once: each splits a node's mass among the attachments on it,
// and the node moves by the average of their corrections, as with the material copies.
extern "C" __global__ void solveSplitAttachments(const Node* nodes,const Attachment* attachments,const int* references,V* deltas,int count,float dt)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    const Attachment a=attachments[i];
    const auto pa=endpointPosition(a.a,nodes,nullptr),pb=endpointPosition(a.b,nodes,nullptr);
    const V error=(pa.high-pb.high)+(pa.low-pb.low);
    float response=a.compliance/(dt*dt);
    for(int k=0;k<2;++k)
    {
        const Endpoint& e=k?a.b:a.a;
        for(int j=0;j<4;++j) if(e.nodes[j]>=0) response+=nodes[e.nodes[j]].w*references[e.nodes[j]]*e.weights[j]*e.weights[j];
    }
    if(response<=0) return;
    const V impulse=error*(-1.f/(response*dt));
    for(int k=0;k<2;++k)
    {
        const Endpoint& e=k?a.b:a.a;const float sign=k?-1.f:1.f;
        for(int j=0;j<4;++j) if(e.nodes[j]>=0)
        {
            const int n=e.nodes[j];add(deltas+n,impulse*(sign*nodes[n].w*references[n]*e.weights[j]));
        }
    }
}
extern "C" __global__ void applySplitAttachments(Node* nodes,V* accumulated,const int* touched,const int* references,V* deltas,int count,float dt)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    const int n=touched[i];const V dv=deltas[n]*(1.f/references[n]);deltas[n]={0,0,0};
    addVelocity(nodes[n],dv);const V dx=dv*dt;addPosition(nodes[n],dx);accumulated[n]=accumulated[n]+dx;
}
__device__ Rigid jointBody(const Rigid* bodies,int id)
{
    if(id>=0) return bodies[id];Rigid r={};r.q.w=1;return r;
}
__device__ void jointImpulse(Rigid& r,V linear,V angular,float impulse,float dt)
{
    if(r.w==0) return;
    V L=angularMomentum(r)+angular*impulse;
    V dv=linear*(r.w*impulse);r.v=r.v+dv;compensatedAdd(r.p,r.pLow,dv*dt);
    r.q=advance(r.q,inverseInertia(r,angular)*(impulse*dt));r.omega=inverseInertia(r,L);
}
extern "C" __global__ void solveJoints(Rigid* bodies,const Joint* joints,int begin,int count,float dt)
{
    int index=blockIdx.x*blockDim.x+threadIdx.x;if(index>=count) return;
    Joint j=joints[begin+index];Rigid a=jointBody(bodies,j.bodies[0]),b=jointBody(bodies,j.bodies[1]);
    const V basis[3]={{1,0,0},{0,1,0},{0,0,1}};
    const int orders[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for(int row=0;row<6;++row)
    {
        JointAxis c=j.axes[row];if(c.lower>c.upper&&!(c.flags&3)) continue;
        Q qa=qmul(a.q,j.orientations[0]),qb=qmul(b.q,j.orientations[1]);
        V pa=a.p+rotate(a.q,j.points[0]),pb=b.p+rotate(b.q,j.points[1]);
        V la={0,0,0},lb={0,0,0},aa,ab;float position;
        if(row<3)
        {
            V axis=rotate(qa,basis[row]);position=dot(pb-pa,axis);la=axis*-1;lb=axis;
            // The axis rotates with frame A: both reaction forces act at B's pivot.
            aa=cross(pb-a.p,la);ab=cross(pb-b.p,lb);
        }
        else
        {
            Q relative=qmul(qconj(qa),qb);M m={{rotate(relative,basis[0]),rotate(relative,basis[1]),rotate(relative,basis[2])}};
            float angles[3];
            switch(j.rotationOrder) {
                case 0:matrixToEulerXYZ(m,angles);break;case 1:matrixToEulerXZY(m,angles);break;
                case 2:matrixToEulerYXZ(m,angles);break;case 3:matrixToEulerYZX(m,angles);break;
                case 4:matrixToEulerZXY(m,angles);break;default:matrixToEulerZYX(m,angles);break;
            }
            position=angles[row-3];int first=orders[j.rotationOrder][0],middle=orders[j.rotationOrder][1],last=orders[j.rotationOrder][2];
            V x=rotate(qb,basis[first]),z=rotate(qa,basis[last]);float cosine=dot(x,z),denominator=fmaxf(1.e-12f,1-cosine*cosine);
            if(row-3==first) aa=(x-z*cosine)*(1.f/denominator);
            else if(row-3==last) aa=(z-x*cosine)*(1.f/denominator);
            else {float parity=(first==0&&middle==1)||(first==1&&middle==2)||(first==2&&middle==0)?1.f:-1.f;aa=cross(z,x)*(parity/sqrtf(denominator));}
            ab=aa*-1;
        }
        float weight=a.w*dot(la,la)+b.w*dot(lb,lb)+dot(aa,inverseInertia(a,aa))+dot(ab,inverseInertia(b,ab));
        if(weight<=0) continue;
        float rate=dot(la,a.v)+dot(lb,b.v)+dot(aa,a.omega)+dot(ab,b.omega),impulse=0;
        if(c.flags&1)
        {
            // Bullet Spring2 optional sampling caps, evaluated at the TGS microstep.
            if(c.flags&8) c.stiffness=fminf(c.stiffness,1/(16*dt*dt*weight));
            if(c.flags&16) c.damping=fminf(c.damping,1/(dt*weight));
            float spring=-(c.stiffness*dt*(position-c.equilibrium)+c.damping*dt*rate)/(1+(c.stiffness*dt*dt+c.damping*dt)*weight);
            impulse+=spring;rate+=spring*weight;position+=spring*weight*dt;
        }
        if(c.flags&2)
        {
            float desired=c.velocity;
            if(c.flags&4) {float speed=fabsf(c.velocity);desired=fmaxf(-speed,fminf(speed,rate+(c.servoTarget-position)*c.motorERP/dt));}
            float motor=(desired-rate)/(weight+c.motorCFM/dt),limit=c.maxForce*dt;
            motor=fmaxf(-limit,fminf(limit,motor));impulse+=motor;rate+=motor*weight;position+=motor*weight*dt;
        }
        if(c.lower<=c.upper)
        {
            float error=position-fmaxf(c.lower,fminf(c.upper,position));
            if(error!=0||c.lower==c.upper)
            {
                float correction=-c.stopERP*error/dt;
                if(c.lower<c.upper&&error*rate>0) correction+=-c.bounce*rate;
                impulse+=correction/(weight+c.stopCFM/dt);
            }
        }
        jointImpulse(a,la,aa,impulse,dt);jointImpulse(b,lb,ab,impulse,dt);
    }
    if(j.bodies[0]>=0) bodies[j.bodies[0]]=a;if(j.bodies[1]>=0) bodies[j.bodies[1]]=b;
}
extern "C" __global__ void checkRigids(const Rigid* bodies,int count,int* failure)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;Rigid r=bodies[i];
    if(!isfinite(r.p.x)||!isfinite(r.p.y)||!isfinite(r.p.z)||!isfinite(r.v.x)||!isfinite(r.v.y)||!isfinite(r.v.z)||
       !isfinite(r.pLow.x)||!isfinite(r.pLow.y)||!isfinite(r.pLow.z)||!isfinite(r.omega.x)||!isfinite(r.omega.y)||!isfinite(r.omega.z)||!isfinite(r.q.x)||!isfinite(r.q.y)||!isfinite(r.q.z)||!isfinite(r.q.w)) atomicExch(failure,1);
}

extern "C" __global__ void applyRigidContacts(Rigid* bodies,int count,float dt,int velocityOnly)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;Rigid r=bodies[i];if(r.w==0) return;
    V dv=rigidImpulse[i]*r.w,L=angularMomentum(r)+rigidTorqueImpulse[i];r.v=r.v+dv;
    if(!velocityOnly) {compensatedAdd(r.p,r.pLow,dv*dt);r.q=advance(r.q,inverseInertia(r,rigidTorqueImpulse[i])*dt);}
    r.omega=inverseInertia(r,L);bodies[i]=r;
}

struct ContactReport
{
    int bodyA,bodyB,partA,indexA,partB,indexB;
    V pointA,pointB,normal;
    float distance;
};
static_assert(sizeof(Tri)==20 && sizeof(ContactReport)==64,"Contact report GPU ABI mismatch");
__device__ void appendReport(ContactReport report,ContactReport* output,int* count,int capacity,int* failure)
{
    int slot=atomicAdd(count,1);
    if(slot>=capacity) { atomicExch(failure,4);return; }
    output[slot]=report;
}
extern "C" __global__ void reportContacts(const V* positions,const Map* maps,const Tri* tris,const int* vertexTriangles,
    const Contact* contacts,const int* count,ContactReport* output,int* outputCount,int capacity,int* failure)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=min(*count,capacity)) return;
    Contact c=contacts[i];if(c.state&4) return;
    int source=c.triangleA>=0?c.triangleA:vertexTriangles[c.vertex];if(source<0) return;
    Tri a=tris[source],b=tris[c.triangle];
    V pa=c.triangleA>=0?positions[a.v[0]]*c.baryA.x+positions[a.v[1]]*c.baryA.y+positions[a.v[2]]*c.baryA.z:positions[c.vertex];
    V pb=positions[b.v[0]]*c.bary.x+positions[b.v[1]]*c.bary.y+positions[b.v[2]]*c.bary.z;
    float distance=dot(pa-pb,c.normal);
    if(distance>0||!isfinite(distance)) return;
    appendReport({maps[a.v[0]].body,maps[b.v[0]].body,a.part,a.index,b.part,b.index,pa,pb,c.normal,distance},output,outputCount,capacity,failure);
}
// Optional visualization telemetry: accumulate once per substep, never in the contact solve loop.
struct ImpulseSum { V pointA,pointB,normal;float weight; };
struct ContactImpulse { ContactReport contact;float impulse; };
static_assert(sizeof(ImpulseSum)==40 && sizeof(ContactImpulse)==68,"Contact impulse GPU ABI mismatch");
extern "C" __global__ void accumulateContactImpulses(const V* positions,const Map* maps,const Tri* tris,
    const Contact* contacts,const int* count,int contactCapacity,unsigned long long* keys,ImpulseSum* sums,int capacity,int* overflow)
{
    for(int i=blockIdx.x*blockDim.x+threadIdx.x;i<min(*count,contactCapacity);i+=blockDim.x*gridDim.x)
    {
        Contact c=contacts[i];if((c.state&4)||c.impulse<=0||!isfinite(c.impulse)) continue;
        unsigned source=c.triangleA>=0?unsigned(c.triangleA):(unsigned(c.vertex)|0x80000000u);
        unsigned long long key=(static_cast<unsigned long long>(source)<<32)|unsigned(c.triangle);
        unsigned slot=unsigned((key^(key>>33))*0xff51afd7ed558ccdULL)&(capacity-1);
        bool stored=false;
        for(int probe=0;probe<128;++probe,slot=(slot+1)&(capacity-1))
        {
            auto previous=atomicCAS(keys+slot,~0ULL,key);
            if(previous!=~0ULL && previous!=key) continue;
            Tri b=tris[c.triangle];V pa=positions[c.vertex];
            if(c.triangleA>=0) {Tri a=tris[c.triangleA];pa=positions[a.v[0]]*c.baryA.x+positions[a.v[1]]*c.baryA.y+positions[a.v[2]]*c.baryA.z;}
            V pb=positions[b.v[0]]*c.bary.x+positions[b.v[1]]*c.bary.y+positions[b.v[2]]*c.bary.z;
            add(&sums[slot].pointA,pa*c.impulse);add(&sums[slot].pointB,pb*c.impulse);
            add(&sums[slot].normal,c.normal*c.impulse);atomicAdd(&sums[slot].weight,c.impulse);
            stored=true;break;
        }
        if(!stored) atomicExch(overflow,1);
    }
}
extern "C" __global__ void finishContactImpulses(const Map* maps,const Tri* tris,const int* vertexTriangles,
    const unsigned long long* keys,const ImpulseSum* sums,int capacity,ContactImpulse* output,int* count)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=capacity||keys[i]==~0ULL) return;
    ImpulseSum sum=sums[i];float magnitude=sqrtf(dot(sum.normal,sum.normal));
    if(sum.weight<=0||magnitude<=0||!isfinite(magnitude)) return;
    unsigned source=unsigned(keys[i]>>32);Tri b=tris[unsigned(keys[i])];
    int triangleA=(source&0x80000000u)?vertexTriangles[source&0x7fffffffu]:int(source);
    int bodyA=(source&0x80000000u)?maps[source&0x7fffffffu].body:maps[tris[triangleA].v[0]].body;
    V pa=sum.pointA*(1.f/sum.weight),pb=sum.pointB*(1.f/sum.weight),normal=sum.normal*(1.f/magnitude);
    ContactReport report={bodyA,maps[b.v[0]].body,triangleA>=0?tris[triangleA].part:-1,
        triangleA>=0?tris[triangleA].index:-1,b.part,b.index,pa,pb,normal,dot(pa-pb,normal)};
    output[atomicAdd(count,1)]={report,magnitude};
}
// Notification-only pairs share the response BVH, but never enter the constraint list.
// The first triangle pair in mesh order wins, independently of CUDA scheduling.
struct NotificationPair { int x,y,touching; };
__device__ bool boxesOverlap(Box a,Box b)
{
    return !(a.high.x<b.low.x||a.low.x>b.high.x||a.high.y<b.low.y||a.low.y>b.high.y||a.high.z<b.low.z||a.low.z>b.high.z);
}
// Sign-aware integer atomics order IEEE floats when the slot starts at +inf (min) or -inf (max).
__device__ void atomicMinFloat(float* a,float v)
{
    if(v>=0) atomicMin(reinterpret_cast<int*>(a),__float_as_int(v));else atomicMax(reinterpret_cast<unsigned*>(a),__float_as_uint(v));
}
__device__ void atomicMaxFloat(float* a,float v)
{
    if(v>=0) atomicMax(reinterpret_cast<int*>(a),__float_as_int(v));else atomicMin(reinterpret_cast<unsigned*>(a),__float_as_uint(v));
}
extern "C" __global__ void resetBodyBounds(Box* bounds,int count)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    const float inf=__int_as_float(0x7f800000);bounds[i]={{inf,inf,inf},{-inf,-inf,-inf}};
}
// One block per (body, first, end) triangle chunk; bodies own contiguous triangle ranges.
extern "C" __global__ void bodyBounds(const V* positions,const Tri* tris,const int* jobs,Box* bounds)
{
    __shared__ Box partial[128];
    const int* job=jobs+size_t(blockIdx.x)*3;
    const float inf=__int_as_float(0x7f800000);Box b={{inf,inf,inf},{-inf,-inf,-inf}};
    for(int t=job[1]+threadIdx.x;t<job[2];t+=blockDim.x)
        for(int k=0;k<3;++k) {V p=positions[tris[t].v[k]];b.low=minimum(b.low,p);b.high=maximum(b.high,p);}
    partial[threadIdx.x]=b;__syncthreads();
    for(int stride=blockDim.x/2;stride>0;stride/=2)
    {
        if(threadIdx.x<stride)
        {
            partial[threadIdx.x].low=minimum(partial[threadIdx.x].low,partial[threadIdx.x+stride].low);
            partial[threadIdx.x].high=maximum(partial[threadIdx.x].high,partial[threadIdx.x+stride].high);
        }
        __syncthreads();
    }
    if(threadIdx.x) return;
    Box* out=bounds+job[0];b=partial[0];
    atomicMinFloat(&out->low.x,b.low.x);atomicMinFloat(&out->low.y,b.low.y);atomicMinFloat(&out->low.z,b.low.z);
    atomicMaxFloat(&out->high.x,b.high.x);atomicMaxFloat(&out->high.y,b.high.y);atomicMaxFloat(&out->high.z,b.high.z);
}
extern "C" __global__ void reportNotifications(const Map* maps,const V* positions,const Tri* tris,const Bvh* tree,const Box* boxes,
    const NotificationPair* pairs,const int* jobs,unsigned long long* winners,ContactReport* output,int* outputCount,int capacity,int* failure,
    const Box* bodyBoxes,int bodyBoxCount)
{
    const int* job=jobs+size_t(blockIdx.x)*3;
    int pair=job[0],source=job[1]+threadIdx.x;if(source>=job[2]) return;
    NotificationPair bodies=pairs[pair];
    // A triangle outside the other body's bounds cannot touch it, so it can never win.
    if(bodies.x>=bodyBoxCount||bodies.y>=bodyBoxCount) return;
    const Box other=bodyBoxes[bodies.y];
    if(!boxesOverlap(bodyBoxes[bodies.x],other)) return;
    if((bodies.touching&2)&&atomicAdd(winners+pair,0ULL)!=~0ULL) return;
    Tri ta=tris[source];if(maps[ta.v[0]].body!=bodies.x||(atomicAdd(winners+pair,0ULL)>>32)<static_cast<unsigned>(source)) return;
    V a[3]={positions[ta.v[0]],positions[ta.v[1]],positions[ta.v[2]]};
    V an=cross(a[1]-a[0],a[2]-a[0]);float a2=dot(an,an);if(a2<1.e-20f) return;an=an*rsqrtf(a2);
    Box bound={minimum(a[0],minimum(a[1],a[2])),maximum(a[0],maximum(a[1],a[2]))};
    if(!boxesOverlap(bound,other)) return;
    int stack[64],top=0;stack[top++]=0;
    while(top&&((bodies.touching&2)?atomicAdd(winners+pair,0ULL)==~0ULL:(atomicAdd(winners+pair,0ULL)>>32)>=static_cast<unsigned>(source)))
    {
        int index=stack[--top];Bvh node=tree[index];Box box=boxes[index];
        if((node.body>=0&&node.body!=bodies.y)||bound.high.x<box.low.x||bound.low.x>box.high.x||
            bound.high.y<box.low.y||bound.low.y>box.high.y||bound.high.z<box.low.z||bound.low.z>box.high.z) continue;
        if(node.triangle<0)
        {
            if(top>61) {atomicExch(failure,2);return;}
            stack[top++]=node.left;stack[top++]=node.right;continue;
        }
        Tri tb=tris[node.triangle];V b[3]={positions[tb.v[0]],positions[tb.v[1]],positions[tb.v[2]]};
        V bn=cross(b[1]-b[0],b[2]-b[0]);float b2=dot(bn,bn);if(b2<1.e-20f) continue;bn=bn*rsqrtf(b2);
        if(triangleSeparation(a,b,an,bn,0)>0) continue;
        V wa,wb;float best=closestTriangleWeights(a,b,wa,wb);
        float roundoff=triangleWitnessRoundoff(a,b);
        if(best>roundoff*roundoff) continue;
        int deepest=0;
        for(int k=1;k<3;++k) if(dot(a[k]-b[0],bn)<dot(a[deepest]-b[0],bn)) deepest=k;
        float depth=dot(a[deepest]-b[0],bn);
        if(depth>0||(depth==0&&!(bodies.touching&1))) continue;
        const auto key=(static_cast<unsigned long long>(source)<<32)|static_cast<unsigned>(node.triangle);
        if(bodies.touching&2) {atomicCAS(winners+pair,~0ULL,key);return;}
        atomicMin(winners+pair,key);
    }
}

extern "C" __global__ void finishNotifications(const V* positions,const Tri* tris,const NotificationPair* pairs,int pairCount,
    const unsigned long long* winners,ContactReport* output,int* outputCount,int capacity,int* failure)
{
    int pair=blockIdx.x*blockDim.x+threadIdx.x;if(pair>=pairCount||winners[pair]==~0ULL) return;
    Tri ta=tris[winners[pair]>>32],tb=tris[static_cast<unsigned>(winners[pair])];
    V a[3]={positions[ta.v[0]],positions[ta.v[1]],positions[ta.v[2]]};
    V b[3]={positions[tb.v[0]],positions[tb.v[1]],positions[tb.v[2]]};
    V bn=cross(b[1]-b[0],b[2]-b[0]);bn=bn*rsqrtf(dot(bn,bn));
    int deepest=0;for(int k=1;k<3;++k) if(dot(a[k]-b[0],bn)<dot(a[deepest]-b[0],bn)) deepest=k;
    V pa=a[deepest],pb=trianglePoint(b,closestWeights(pa,b[0],b[1],b[2]));
    if(pairs[pair].touching&2)
    {
        V wa,wb;closestTriangleWeights(a,b,wa,wb);
        pa=trianglePoint(a,wa);pb=trianglePoint(b,wb);
        bn=cross(a[1]-a[0],a[2]-a[0]);bn=bn*rsqrtf(dot(bn,bn));
    }
    appendReport({pairs[pair].x,pairs[pair].y,ta.part,ta.index,tb.part,tb.index,pa,pb,bn,dot(pa-pb,bn)},output,outputCount,capacity,failure);
}
