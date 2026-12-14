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
// Implicit viscous impulse on one strain mode, applied repeats times in a row: each application keeps 1/(1+viscosity*weight)
// of the mode's rate, so one pass keeps that fraction to the power repeats.
__device__ float dampingImpulse(float viscosity,float rate,float weight,int repeats)
{
    if(repeats==1) return -viscosity*rate/(1+viscosity*weight);
    if(weight<=0) return -repeats*viscosity*rate;
    return -rate/weight*(1-powf(1+viscosity*weight,-float(repeats)));
}
// Split Rayleigh viscosity from elasticity. Damping acts on the accepted velocity,
// before adding this increment's external impulse; it therefore vanishes at static equilibrium.
// Six orthonormal symmetric strain modes diagonalize the isotropic constitutive tensor.
extern "C" __global__ void dampTets(Node* nodes,const Tet* tets,int begin,int count,float dt,int repeats)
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
        float impulse=dampingImpulse(viscosity,rate,weight,repeats);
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
extern "C" __global__ void dampFastTets(::Node* nodes,const ::Tet* tets,int begin,int count,float stepDt,int repeats)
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
        float impulse=dampingImpulse(viscosity,rate,weight,repeats);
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
// Acceleration of a node by its applied force and the elastic part of its springs, as predict applies them.
__device__ V appliedAcceleration(const Node& p,int node,const V* force,const Spring* springs,int springCount)
{
    V a=force[node]*p.w;
    for(int j=0;j<springCount;++j) if(springs[j].node==node)
    {
        V elastic=((springs[j].target-p.p)-p.pLow)*springs[j].stiffness;const float length=sqrtf(dot(elastic,elastic));
        if(length>springs[j].maxForce) elastic=elastic*(springs[j].maxForce/length);
        a=a+elastic*p.w;
    }
    return a;
}
// Predicted motion over a substep: velocity, gravity and applied forces. Motion it misses is clipped by the motion limit.
extern "C" __global__ void speculate(const Node* nodes,const Map* maps,V* motion,const int* subset,int count,float dt,V gravity,const V* force,
    const Spring* springs,int springCount)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;if(subset) i=subset[i];
    Map m=maps[i];V v={0,0,0};bool dynamic=false;
    if(rigidIndex(m)>=0) { v=rigidVelocity(m);dynamic=activeRigids[rigidIndex(m)].w>0;if(dynamic) v=v+gravity*dt; }
    else for(int j=0;j<4;++j) if(m.nodes[j]>=0)
    {
        const Node& n=nodes[m.nodes[j]];V nv=nodeVelocity(n);
        if(n.w>0) { nv=nv+(gravity+appliedAcceleration(n,m.nodes[j],force,springs,springCount))*dt;dynamic=true; }
        v=v+nv*m.weights[j];
    }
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
// Contact sidedness: each vertex-face and triangle-face pair keeps the side of the face it was found on,
// so a contact never pulls a vertex through a thin plate or an open sheet to the side it came from.
struct SideEntry { unsigned long long key;int side,unused; };
// TEMPORARY SWITCH: the side rule of BT_GPU_XPBD_CONTACT_SIDEDNESS; with only the motion limit, its tables serve limitSide.
__device__ int legacySides;
// TEMPORARY SWITCH (BT_GPU_XPBD_CAP_VELOCITY=1): a clip by the cap alone keeps the velocity.
__device__ int capKeepsVelocity;
// TEMPORARY SWITCH (BT_GPU_XPBD_PROJECT_BLAME=0): the projection's minimum-norm split instead of the split by approach.
__device__ int projectByApproach;
// TEMPORARY SWITCH (BT_GPU_XPBD_CORNER_PLANES): 0 no planes from static corners for the moving faces' points, 1 only corners over a face, 2 all.
__device__ int cornerPlanes;
__device__ int evictLoosest;
__device__ int netExempt=1; // TEMPORARY SWITCH: BT_GPU_XPBD_NET_EXEMPT=0 clips by the approaching nodes even when the point as a whole keeps to the plane
// TEMPORARY SWITCH (BT_GPU_XPBD_CAP_TOLERANCE): the step's largest clip by the cap, which held a node off its predicted path.
__device__ float largestCapClip;
__device__ void noteCapClip(float length,bool cap) { if(cap) atomicMax(reinterpret_cast<int*>(&largestCapClip),__float_as_int(length)); }
__device__ float freezeSlack; // TEMPORARY SWITCH: what the scalar clip after the normal clip lets a plane's approach exceed
// TEMPORARY SWITCH (BT_GPU_XPBD_PAIR_PLANES=0): listed triangle planes in the query threads, not one thread per pair.
__device__ int pairPlanes;
constexpr unsigned long long emptySide=~0ull;
__device__ unsigned int sideHash(unsigned long long key)
{
    key^=key>>33;key*=0xff51afd7ed558ccdull;key^=key>>33;key*=0xc4ceb9fe1a85ec53ull;key^=key>>33;return unsigned(key);
}
__device__ int lookupSide(const SideEntry* table,int capacity,unsigned long long key,int& info)
{
    unsigned int slot=sideHash(key)&unsigned(capacity-1);
    for(int probe=0;probe<64;++probe,slot=(slot+1)&unsigned(capacity-1))
    {
        unsigned long long stored=table[slot].key;
        if(stored==key) { info=table[slot].unused;return table[slot].side; }
        if(stored==emptySide) return 0;
    }
    return 0;
}
__device__ void insertSide(SideEntry* table,int* used,int* usedCount,int capacity,unsigned long long key,int side,int info)
{
    unsigned int slot=sideHash(key)&unsigned(capacity-1);
    for(int probe=0;probe<64;++probe,slot=(slot+1)&unsigned(capacity-1))
    {
        unsigned long long previous=atomicCAS(&table[slot].key,emptySide,key);
        if(previous==emptySide) { table[slot].side=side;table[slot].unused=info;used[atomicAdd(usedCount,1)]=int(slot);return; }
        if(previous==key) return;
    }
}
__device__ V closestPoint(V p,const V* tri) { V w=closestWeights(p,tri[0],tri[1],tri[2]);return tri[0]*w.x+tri[1]*w.y+tri[2]*w.z; }
// Whether p lies within the triangle's prism, with a relative tolerance.
__device__ bool insideTriangle(V p,V a,V b,V c)
{
    V u=b-a,v=c-a,q=p-a;float uu=dot(u,u),uv=dot(u,v),vv=dot(v,v),denominator=uu*vv-uv*uv;
    if(denominator<=0) return false;
    float w1=(dot(q,u)*vv-dot(q,v)*uv)/denominator,w2=(dot(q,v)*uu-dot(q,u)*uv)/denominator;
    return w1>=-1.e-4f&&w2>=-1.e-4f&&w1+w2<=1.0001f;
}
// The side of the face a point keeps. A known pair keeps its side unless the point changed sides other than by passing to the
// back through the face or a neighbour near it: around its edge, or out of a closed body to the front. A new pair takes the current side, but the
// front before there is any history, so initial overlaps are pushed out, or when the point just passed to the back through
// the face or a neighbour near it.
// sides holds two tables: the previous discovery's (read) and this discovery's (written), swapped by sideState[0];
// sideState[3] is zero before the first discovery and after a change of the colliding pairs.
__device__ int pairSide(unsigned long long key,V p,V previous,const V* tri,const V* previousTri,
    SideEntry* sides,int* used,int* sideState,int capacity,int bodyA,int bodyB,bool& crossedFace,int& adoptedFrom,int& adoptedInfo)
{
    V n=cross(tri[1]-tri[0],tri[2]-tri[0]),m=cross(previousTri[1]-previousTri[0],previousTri[2]-previousTri[0]);
    const float before=dot(previous-previousTri[0],m),now=dot(p-tri[0],n);
    const int sideNow=now>=0?1:-1,sideBefore=before>=0?1:-1;
    bool through=false,beside=false;
    if(sideNow<sideBefore)
    {
        // Where the point met the face's plane, with the face moved linearly over the interval.
        const float t=fminf(1.f,fmaxf(0.f,before/(before-now)));
        V a=previousTri[0]+(tri[0]-previousTri[0])*t,b=previousTri[1]+(tri[1]-previousTri[1])*t,c=previousTri[2]+(tri[2]-previousTri[2])*t;
        const V x=previous+(p-previous)*t;
        through=insideTriangle(x,a,b,c);
        // Through a neighbouring face near the shared edge.
        const V w=closestWeights(x,a,b,c),offset=x-(a*w.x+b*w.y+c*w.z),current=p-closestPoint(p,tri),motion=p-previous;
        beside=through||dot(offset,offset)<=(dot(current,current)+dot(motion,motion))*4.f;
    }
    const int parity=sideState[0];
    int info=0;
    int side=lookupSide(sides+size_t(parity)*capacity,capacity,key,info);
    crossedFace=beside;adoptedFrom=0;
    if(side&&!beside&&sideNow!=sideBefore&&side!=sideNow) { adoptedFrom=side;adoptedInfo=info; }
    if(!side) side=!sideState[3]||beside?1:sideNow;
    // Passing to the back through a neighbour near the face is passing through the surface too: keep the side.
    else if(!beside&&sideNow!=sideBefore) side=sideNow;
    insertSide(sides+size_t(parity^1)*capacity,used+size_t(parity^1)*capacity,sideState+1+(parity^1),capacity,key,side,0);
    return side;
}
// With the motion limit nothing crosses a face between searches. A pair near the face keeps the side it had at the last
// search; a new one takes the side its points were on then. A shallow overlap of points that were not behind is pushed out
// to the front; anything deeper than front is the far side of a closed solid.
__device__ int limitSide(unsigned long long key,float height,float previousHeight,const SideEntry* sides,const int* sideState,int capacity,
    float band,float front)
{
    if(fabsf(height)<front)
    {
        int info;const int kept=lookupSide(sides+size_t(sideState[0])*capacity,capacity,key,info);
        if(kept) return kept;
    }
    if(height>=band) return 1;
    if(height<=-front) return -1;
    if(height<=-band) return sideState[3]&&previousHeight<=-band?-1:1;
    if(sideState[3]&&fabsf(previousHeight)>=band) return previousHeight>0?1:-1;
    return 1;
}
__device__ void keepSide(unsigned long long key,int side,SideEntry* sides,int* used,int* sideState,int capacity)
{
    const int next=sideState[0]^1;
    insertSide(sides+size_t(next)*capacity,used+size_t(next)*capacity,sideState+1+next,capacity,key,side,0);
}
// Whether a point's closest point lies inside the face: only then does the face have a side for it.
__device__ bool overFace(V w) { return w.x>1.e-4f&&w.y>1.e-4f&&w.z>1.e-4f; }
__device__ float faceHeight(V p,V a,V b,V c) { const V n=cross(b-a,c-a);return dot(p-a,n)*rsqrtf(fmaxf(dot(n,n),1.e-30f)); }
// Empties the table this discovery writes; its slots were listed when it was last written.
// A pair that would switch side around its face's edge waits until the point's other faces are tested: if the point passed
// through or near any face of that body in this search, it went through the surface, not around it, and the pair keeps its side.
struct SideScan
{
    int crossed[4],crossedCount=0,triangle[8],body[8],kept[8],info[8],deferredCount=0,forced=0;bool crossedOverflow=false;
    __device__ void markCrossed(int b)
    {
        for(int i=0;i<crossedCount;++i) if(crossed[i]==b) return;
        if(crossedCount<4) crossed[crossedCount++]=b;else crossedOverflow=true;
    }
    __device__ bool passedThrough(int b) const
    {
        for(int i=0;i<crossedCount;++i) if(crossed[i]==b) return true;
        return crossedOverflow;
    }
    __device__ bool defer(int t,int b,int k,int i)
    {
        if(deferredCount==8) return false;
        triangle[deferredCount]=t;body[deferredCount]=b;kept[deferredCount]=k;info[deferredCount++]=i;return true;
    }
    // The side of deferred pair i; restores the kept side in the table this discovery writes.
    __device__ int settle(int i,unsigned long long key,SideEntry* sides,const int* sideState,int capacity) const
    {
        if(!passedThrough(body[i])) return -kept[i];
        SideEntry* table=sides+size_t(sideState[0]^1)*capacity;
        unsigned int slot=sideHash(key)&unsigned(capacity-1);
        for(int probe=0;probe<64;++probe,slot=(slot+1)&unsigned(capacity-1))
        {
            if(table[slot].key==key) { table[slot].side=kept[i];break; }
            if(table[slot].key==emptySide) break;
        }
        return kept[i];
    }
};
extern "C" __global__ void clearSides(SideEntry* sides,const int* used,const int* sideState,int capacity)
{
    const int next=sideState[0]^1,count=sideState[1+next];
    for(int i=blockIdx.x*blockDim.x+threadIdx.x;i<count;i+=blockDim.x*gridDim.x) sides[size_t(next)*capacity+used[size_t(next)*capacity+i]].key=emptySide;
}
extern "C" __global__ void startSides(int* sideState) { if(threadIdx.x==0) sideState[1+(sideState[0]^1)]=0; }
extern "C" __global__ void swapSides(int* sideState) { if(threadIdx.x==0) {sideState[0]^=1;sideState[3]=1;} }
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
// TEMPORARY SWITCH (BT_GPU_XPBD_MOTION_LIMIT): motion limit after OGC, in the planar form of Divide-and-Truncate. Each
// contact search gives every pair a plane between the soft surface and the obstacle; until the next search a point may move
// toward it by at most a share of the gap, so it cannot reach anything it could cross.
struct Plane { V direction;float budget; };
constexpr int limitPlanes=16;
struct Limit
{
    Plane* vertexPlanes;int* vertexPlaneCounts;float* vertexIso;Plane* trianglePlanes;int* trianglePlaneCounts;float* triangleIso;
    // Planes are stored per moving point and triangle; slots map surface indices to them (-1: not moving).
    unsigned* rigidFactors;const int* vertexSlots;const int* triangleSlots;const int* flag;float radius,front,allowance,band,slack;
};
__device__ bool limiting(const Limit& limit) { return limit.flag&&*limit.flag; }
__device__ void lowerBudget(float* budget,float value) { atomicMin(reinterpret_cast<int*>(budget),__float_as_int(fmaxf(value,0.f))); }
__device__ bool softPoint(const Node* nodes,const Map& m)
{
    if(rigidIndex(m)>=0) return false;
    for(int j=0;j<4;++j) if(m.nodes[j]>=0&&nodes[m.nodes[j]].w>0) return true;
    return false;
}
// Soft points and points of dynamic rigids; driven nodes and kinematic rigids follow their input unclipped.
__device__ bool clippable(const Node* nodes,const Map& m) { return rigidIndex(m)>=0?activeRigids[rigidIndex(m)].w>0:softPoint(nodes,m); }
// Planes farther than the point can move before the next search are left out; one without a slot is kept safe by an
// isotropic bound of its budget.
// A share of the gap plus the allowance, so contacts can still close it; an overlap may get no deeper than the allowance, or
// every search would add one. The clip factors after the projection add the slack: without it a point the projection could
// not hold locks up, its contact's push out cancelled with the push in; with it a pressed overlap can creep by it per search.
// An overlap's budget goes negative past the allowance, so the projection takes the point back out to it (each side half
// when both move) instead of the next search accepting the depth reached; the clip factors floor it at zero.
__device__ float planeBudget(float share,float gap,float allowance) { return gap>=0?share*gap+allowance:(share<.5f?.5f:1.f)*gap+allowance; }
constexpr unsigned freePlane=0x7fc00000u,busyPlane=0x7fc00001u; // quiet NaNs no budget takes
__device__ void addPlane(Plane* planes,int* counts,float* iso,const int* slots,int index,V direction,float budget,float reach)
{
    if(budget>reach) return;
    index=slots[index];if(index<0) return;
    // Faces around an obstacle's vertex or edge give a point the same plane through its closest point: keep one, the tightest.
    // Slots fill in order. A free slot's budget holds freePlane; the thread that claims it marks it busyPlane until its
    // direction is written, so threads adding planes to one point at once still find each other's duplicates.
    Plane* own=planes+size_t(index)*limitPlanes;
    for(int j=0;j<limitPlanes;++j)
    {
        unsigned* bits=reinterpret_cast<unsigned*>(&own[j].budget);
        unsigned seen=atomicCAS(bits,freePlane,busyPlane);
        if(seen==freePlane)
        {
            own[j].direction=direction;
            __threadfence();atomicExch(bits,__float_as_uint(budget));atomicMax(counts+index,j+1);
            return;
        }
        while(seen==busyPlane) seen=*reinterpret_cast<volatile unsigned*>(bits);
        const volatile float* q=&own[j].direction.x;
        if(q[0]*direction.x+q[1]*direction.y+q[2]*direction.z>.9999f)
        {
            if(budget>=0) atomicMin(reinterpret_cast<int*>(bits),__float_as_int(budget));
            else atomicMax(bits,__float_as_uint(budget));
            return;
        }
    }
    // All slots taken: the loosest plane makes room for a tighter one and only its budget goes to the isotropic bound, which
    // bounds motion in every direction and freezes a point when it is tight. A lost race tries again: one thread per candidate
    // pair adds planes to the same triangle at once.
    if(evictLoosest) for(int attempt=0;attempt<64;++attempt)
    {
        int loosest=-1;float most=budget;
        for(int j=0;j<limitPlanes;++j)
        {
            const unsigned seen=*reinterpret_cast<volatile unsigned*>(&own[j].budget);
            if(seen==busyPlane||seen==freePlane) continue;
            if(__uint_as_float(seen)>most) { most=__uint_as_float(seen);loosest=j; }
        }
        if(loosest<0) break;
        unsigned* bits=reinterpret_cast<unsigned*>(&own[loosest].budget);
        if(atomicCAS(bits,__float_as_uint(most),busyPlane)!=__float_as_uint(most)) continue;
        own[loosest].direction=direction;
        __threadfence();atomicExch(bits,__float_as_uint(budget));
        budget=most;break;
    }
    lowerBudget(iso+index,fmaxf(budget,0.f));
}
// The plane between a point and a face: for the point, and for the face's points when the face moves. A point overlapping
// the face from its side may go no deeper, but can still be pushed out.
__device__ void vertexPlane(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const V* motion,const Limit& limit,
    int vertex,const Map& point,V p,bool incidentVertex,bool clipped,int body,int triangle,const V* previous,const SideEntry* sides,const int* sideState,int sideCapacity)
{
    Tri t=tris[triangle];
    if(!vertexCandidate(maps,point,incidentVertex,body,t)) return;
    V a=positions[t.v[0]],b=positions[t.v[1]],c=positions[t.v[2]];
    V n=cross(b-a,c-a);const float n2=dot(n,n);if(n2<1.e-20f) return;
    n=n*rsqrtf(n2);
    const float height=dot(p-a,n);
    V w=closestWeights(p,a,b,c);V delta=(a*w.x+b*w.y+c*w.z)-p;float gap=sqrtf(dot(delta,delta));
    // The plane through the closest point separates the point from the face on either side. Beside the face that is all;
    // over it, the point has a side and may overlap it.
    V direction=delta*(1.f/fmaxf(gap,1.e-30f));
    const float signedGap=dot(delta,n)<=0?gap:-gap;
    const bool over=overFace(w);
    // Beside a face and deeper behind its plane than past its edge, the point is under the edge, inside the solid (e.g. between
    // two coplanar faces) or past a sharp convex edge: the plane toward the edge would hold it in, and the face it is in front of
    // bounds it instead. Shallower, it can be outside a gentle convex edge, where this plane is the one that holds it out.
    if(!over&&height<0&&2.f*height*height>gap*gap) return;
    const int side=sides&&over?limitSide((static_cast<unsigned long long>(vertex)<<32)|unsigned(triangle),signedGap,
        faceHeight(previous[vertex],previous[t.v[0]],previous[t.v[1]],previous[t.v[2]]),sides,sideState,sideCapacity,limit.band,limit.front):
        over&&height<=-limit.front?-1:1; // deeper than front is the far side of a closed solid, e.g. a sheet's other face
    const float own=over?height*float(side):gap;
    // Over the face, touching it or overlapping it from its side, the direction to the closest point is roundoff or would hold
    // the overlap; the face normal on the point's side is exact there.
    if(over||gap<.01f*limit.allowance) { direction=n*-float(side);gap=own; }
    bool clippedFace=false;for(int k=0;k<3;++k) clippedFace|=clippable(nodes,maps[t.v[k]]);
    const bool movingFace=clippedFace||movingRigid(maps[t.v[0]]),movingSelf=clipped||movingRigid(point);
    if(clipped) addPlane(limit.vertexPlanes,limit.vertexPlaneCounts,limit.vertexIso,limit.vertexSlots,vertex,direction,planeBudget(movingFace?.45f:.9f,gap,limit.allowance),
        motionLength(motion[vertex])+2*limit.radius);
    if(clippedFace) for(int k=0;k<3;++k) if(clippable(nodes,maps[t.v[k]]))
        addPlane(limit.vertexPlanes,limit.vertexPlaneCounts,limit.vertexIso,limit.vertexSlots,t.v[k],direction*-1.f,planeBudget(movingSelf?.45f:.9f,gap,limit.allowance),
            motionLength(motion[t.v[k]])+2*limit.radius);
}
// Vertex-face test of one leaf, shared by the tree search and the listed candidates.
__device__ __forceinline__ void testVertexFace(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const V* motion,
    Contact* cache,int* contactCount,int capacity,int* failure,float margin,int vertex,const Map& point,V p,bool incidentVertex,int body,int triangle,
    const V* previous,SideEntry* sides,int* sideUsed,int* sideState,int sideCapacity,SideScan* scan,const Limit* sideLimit)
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
    if(sides&&sideLimit&&!overFace(bary))
    {
        // Beside the face, deep below its plane is the far side of a solid's edge; the faces there hold the point.
        if(signedDistance<-sideLimit->front) return;
    }
    else if(sides&&sideLimit)
    {
        const unsigned long long key=(static_cast<unsigned long long>(vertex)<<32)|unsigned(triangle);
        const int side=limitSide(key,signedDistance,faceHeight(previous[vertex],previous[t.v[0]],previous[t.v[1]],previous[t.v[2]]),sides,sideState,sideCapacity,
            sideLimit->band,sideLimit->front);
        keepSide(key,side,sides,sideUsed,sideState,sideCapacity);
        normal=normal*float(side);signedDistance*=float(side);
    }
    else if(sides&&legacySides)
    {
        int side=scan?scan->forced:0;
        if(!side)
        {
            const V tri[3]={a,b,c},before[3]={previous[t.v[0]],previous[t.v[1]],previous[t.v[2]]};
            bool crossedFace;int adoptedFrom,adoptedInfo=0;
            side=pairSide((static_cast<unsigned long long>(vertex)<<32)|unsigned(triangle),p,previous[vertex],tri,before,sides,sideUsed,sideState,sideCapacity,point.body,body,crossedFace,adoptedFrom,adoptedInfo);
            if(scan&&crossedFace) scan->markCrossed(body);
            if(scan&&adoptedFrom&&scan->defer(triangle,body,adoptedFrom,adoptedInfo)) return;
        }
        normal=normal*float(side);signedDistance*=float(side);
    }
    // Behind the kept side, edge distance must not introduce a tangential attraction.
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
    const int* subset,const int2* ranges,const V* previous,SideEntry* sides,int* sideUsed,int* sideState,int sideCapacity,Limit limit)
{
    int vertex=blockIdx.x*blockDim.x+threadIdx.x;if(vertex>=count||(ranges&&ranges[vertex].y>=0)) return;if(subset) vertex=subset[vertex];
    const bool limited=limiting(limit);const Limit* sideLimit=limited?&limit:nullptr;
    // The limit needs every face within its radius, beyond the contact margin.
    const float reach=limited?fmaxf(margin,limit.radius):margin;
    Map point=maps[vertex];V p=positions[vertex];const bool incidentVertex=incident[vertex]!=0;
    // Boxes are already swept by the triangles' motion; the query sweeps the vertex along its own.
    const Box query=sweptPoint(p,motion[vertex]);
    bool movingPoint=movingRigid(point);for(int j=0;j<4;++j) movingPoint|=point.nodes[j]>=0;
    if(incidentVertex&&!movingPoint) return;
    // Static vertices are queried too: narrow pegs must also collide against dynamic faces.
    int stack[64],top=0;stack[top++]=0;SideScan scan;
    while(top)
    {
        int index=stack[--top];Bvh node=tree[index];Box box=boxes[index];
        if(pairDisabled(node.body,point.body,disabledPairs,disabledPairCount,selfBodies,selfBodyCount,filters,filterCount) ||
           query.high.x<box.low.x-reach||query.high.y<box.low.y-reach||query.high.z<box.low.z-reach||
           query.low.x>box.high.x+reach||query.low.y>box.high.y+reach||query.low.z>box.high.z+reach) continue;
        if(node.triangle<0)
        {
            if(top>61) { atomicExch(failure,2);return; }
            stack[top++]=node.left;stack[top++]=node.right;continue;
        }
        if(limited) vertexPlane(nodes,maps,positions,tris,motion,limit,vertex,point,p,incidentVertex,clippable(nodes,point),node.body,node.triangle,previous,sides,sideState,sideCapacity);
        testVertexFace(nodes,maps,positions,tris,motion,cache,contactCount,capacity,failure,margin,vertex,point,p,incidentVertex,node.body,node.triangle,previous,sides,sideUsed,sideState,sideCapacity,sides&&!sideLimit?&scan:nullptr,sideLimit);
    }
    for(int i=0;i<scan.deferredCount;++i)
    {
        scan.forced=scan.settle(i,(static_cast<unsigned long long>(vertex)<<32)|unsigned(scan.triangle[i]),sides,sideState,sideCapacity);
        testVertexFace(nodes,maps,positions,tris,motion,cache,contactCount,capacity,failure,margin,vertex,point,p,incidentVertex,scan.body[i],scan.triangle[i],previous,sides,sideUsed,sideState,sideCapacity,&scan,sideLimit);
    }
}
// Candidate lists: every few substeps a search with the margin grown by a skin lists each query's leaves; the substeps
// in between test only those, until a surface point's swept segment has moved half the skin since (decideSearch).
// searchState: rebuild now, listed candidates, lists valid, overflowed queries (the buffer full), largest shift (float bits).
__device__ __forceinline__ bool boxesApart(const Box& a,const Box& b,float margin)
{
    return a.high.x<b.low.x-margin||a.high.y<b.low.y-margin||a.high.z<b.low.z-margin||
        a.low.x>b.high.x+margin||a.low.y>b.high.y+margin||a.low.z>b.high.z+margin;
}
// Stores one query's candidates; a query with too many keeps searching the tree.
// The candidates buffer holds capacity leaves, then their owners: the listing triangle query, or -1 (vertex queries, unused slots).
// Lists the leaves within the margin grown by the skin of a box query, apart from those adjacency always excludes. Lists have
// any length: one walk counts the leaves, a second writes them, so a query beside many small faces needs no lone tree search.
template<class Adjacent,class Visit>
__device__ __forceinline__ bool walkLeaves(const Bvh* tree,const Box* boxes,const Box& query,int body,float margin,int* failure,
    const unsigned long long* disabledPairs,int disabledPairCount,const int* selfBodies,int selfBodyCount,const int2* filters,int filterCount,
    const Adjacent& adjacent,Visit visit)
{
    int stack[64],top=0;stack[top++]=0;
    while(top)
    {
        int index=stack[--top];Bvh node=tree[index];
        if(pairDisabled(node.body,body,disabledPairs,disabledPairCount,selfBodies,selfBodyCount,filters,filterCount)||
           boxesApart(query,boxes[index],margin)) continue;
        if(node.triangle<0)
        {
            if(top>61) { atomicExch(failure,2);return false; }
            stack[top++]=node.left;stack[top++]=node.right;continue;
        }
        if(body==node.body&&adjacent(node.triangle)) continue;
        visit(index);
    }
    return true;
}
template<class Adjacent>
__device__ __forceinline__ void listLeaves(const Bvh* tree,const Box* boxes,const Box& query,int body,float margin,int* failure,
    const unsigned long long* disabledPairs,int disabledPairCount,const int* selfBodies,int selfBodyCount,const int2* filters,int filterCount,
    int2* ranges,int queryIndex,int* candidates,int capacity,int* searchState,const Adjacent& adjacent,int owner)
{
    int count=0;
    if(!walkLeaves(tree,boxes,query,body,margin,failure,disabledPairs,disabledPairCount,selfBodies,selfBodyCount,filters,filterCount,adjacent,
        [&](int) { ++count; })) return;
    const int start=count?atomicAdd(searchState+1,count):0;
    if(start+count>capacity)
    {
        for(int i=start;i<capacity;++i) candidates[capacity+i]=-1;
        atomicAdd(searchState+3,1);ranges[queryIndex]=make_int2(0,-1);return;
    }
    int written=0;
    walkLeaves(tree,boxes,query,body,margin,failure,disabledPairs,disabledPairCount,selfBodies,selfBodyCount,filters,filterCount,adjacent,
        [&](int index) { if(written<count) { candidates[start+written]=index;candidates[capacity+start+written]=owner;++written; } });
    ranges[queryIndex]=make_int2(start,written);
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
        selfBodies,selfBodyCount,filters,filterCount,ranges,query,candidates,candidateCapacity,searchState,VertexAdjacent{maps,tris,point},-1);
}
// A listed leaf is tested where the tree search would reach it: its swept box, as refit computes it, is in reach.
extern "C" __global__ void testVertexCandidates(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const Bvh* tree,
    Contact* cache,int* contactCount,int capacity,int count,float margin,int* failure,const int* incident,const V* motion,const int* subset,
    const int2* ranges,const int* candidates,const V* previous,SideEntry* sides,int* sideUsed,int* sideState,int sideCapacity,Limit limit)
{
    const int query=blockIdx.x*blockDim.x+threadIdx.x;if(query>=count) return;
    const int2 range=ranges[query];if(range.y<=0) return;
    const int vertex=subset?subset[query]:query;
    const bool limited=limiting(limit);const Limit* sideLimit=limited?&limit:nullptr;
    const Map point=maps[vertex];const V p=positions[vertex];const bool incidentVertex=incident[vertex]!=0;
    bool movingPoint=movingRigid(point);for(int j=0;j<4;++j) movingPoint|=point.nodes[j]>=0;
    if(incidentVertex&&!movingPoint) return;
    const Box queryBox=sweptPoint(p,motion[vertex]);SideScan scan;
    for(int i=0;i<range.y;++i)
    {
        const Bvh node=tree[candidates[range.x+i]];
        if(limited) vertexPlane(nodes,maps,positions,tris,motion,limit,vertex,point,p,incidentVertex,clippable(nodes,point),node.body,node.triangle,previous,sides,sideState,sideCapacity);
        if(boxesApart(queryBox,sweptTriangle(positions,motion,tris[node.triangle]),margin)) continue;
        testVertexFace(nodes,maps,positions,tris,motion,cache,contactCount,capacity,failure,margin,vertex,point,p,incidentVertex,node.body,node.triangle,previous,sides,sideUsed,sideState,sideCapacity,sides&&!sideLimit?&scan:nullptr,sideLimit);
    }
    for(int i=0;i<scan.deferredCount;++i)
    {
        scan.forced=scan.settle(i,(static_cast<unsigned long long>(vertex)<<32)|unsigned(scan.triangle[i]),sides,sideState,sideCapacity);
        testVertexFace(nodes,maps,positions,tris,motion,cache,contactCount,capacity,failure,margin,vertex,point,p,incidentVertex,scan.body[i],scan.triangle[i],previous,sides,sideUsed,sideState,sideCapacity,&scan,sideLimit);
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
// Largest separation of two triangles over the SAT axes, and the axis along which A approaches B.
__device__ bool apartInPlane(const V* a,const V* b,V an,V bn)
{
    const auto apart=[&](V u)
    {
        const float n2=dot(u,u);if(n2<1.e-20f) return false;
        float alo=dot(u,a[0]),ahi=alo,blo=dot(u,b[0]),bhi=blo;
        for(int k=1;k<3;++k) { const float ap=dot(u,a[k]),bp=dot(u,b[k]);alo=fminf(alo,ap);ahi=fmaxf(ahi,ap);blo=fminf(blo,bp);bhi=fmaxf(bhi,bp); }
        return blo>ahi||alo>bhi;
    };
    for(int i=0;i<3;++i)
        if(apart(cross(a[(i+1)%3]-a[i],an))||apart(cross(b[(i+1)%3]-b[i],bn))) return true;
    return false;
}
__device__ float separatingAxis(const V* a,const V* b,V an,V bn,V& axis)
{
    float best=-3.402823466e38f;axis=an;
    const auto consider=[&](V u)
    {
        float alo=dot(u,a[0]),ahi=alo,blo=dot(u,b[0]),bhi=blo;
        for(int k=1;k<3;++k) { const float ap=dot(u,a[k]),bp=dot(u,b[k]);alo=fminf(alo,ap);ahi=fmaxf(ahi,ap);blo=fminf(blo,bp);bhi=fmaxf(bhi,bp); }
        if(blo-ahi>best) { best=blo-ahi;axis=u; }
        if(alo-bhi>best) { best=alo-bhi;axis=u*-1.f; }
    };
    consider(an);consider(bn);
    const V ae[3]={a[1]-a[0],a[2]-a[0],a[2]-a[1]},be[3]={b[1]-b[0],b[2]-b[0],b[2]-b[1]};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j)
    {
        const V u=cross(ae[i],be[j]);const float n2=dot(u,u);
        if(n2<=1.e-8f*dot(ae[i],ae[i])*dot(be[j],be[j])) continue;
        consider(u*rsqrtf(n2));
    }
    return best;
}
// The plane between a moving triangle and a face, for the triangle and, when the face is soft, for the face. Edges crossing
// between the vertices are covered here. The separating axis holds on either side.
// A static corner against a moving face, for the face's points. Static corners are not queried as points, and a triangle pair
// bounds only its least overlap, which stays small sideways while a corner pokes deep into a large face.
__device__ void cornerPlane(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const V* motion,const Limit& limit,
    int corner,int triangle,const V* previous,const SideEntry* sides,const int* sideState,int sideCapacity)
{
    const Tri t=tris[triangle];const V p=positions[corner];
    const V a=positions[t.v[0]],b=positions[t.v[1]],c=positions[t.v[2]];
    V n=cross(b-a,c-a);const float n2=dot(n,n);if(n2<1.e-20f) return;
    n=n*rsqrtf(n2);
    const float height=dot(p-a,n);
    const V w=closestWeights(p,a,b,c);const V delta=(a*w.x+b*w.y+c*w.z)-p;float gap=sqrtf(dot(delta,delta));
    if(gap>2*limit.radius+triangleMotion(motion,t)) return;
    V direction=delta*(1.f/fmaxf(gap,1.e-30f));
    const bool over=overFace(w);
    // Beside the face the corner meets an edge, which the triangle pairs bound; their directions would differ corner by corner
    // and fill the points' slots near finely meshed parts.
    if(!over&&gap>=.01f*limit.allowance&&cornerPlanes<2) return;
    const int side=sides&&over?limitSide((static_cast<unsigned long long>(corner)<<32)|unsigned(triangle),dot(delta,n)<=0?gap:-gap,
        faceHeight(previous[corner],previous[t.v[0]],previous[t.v[1]],previous[t.v[2]]),sides,sideState,sideCapacity,limit.band,limit.front):
        over&&height<=-limit.front?-1:1;
    const float own=over?height*float(side):gap;
    // An overlapping corner gets no deeper; left free, it would sink past front and then be held on the far side.
    if(over||gap<.01f*limit.allowance) { direction=n*-float(side);gap=own; }
    for(int k=0;k<3;++k) if(clippable(nodes,maps[t.v[k]]))
        addPlane(limit.vertexPlanes,limit.vertexPlaneCounts,limit.vertexIso,limit.vertexSlots,t.v[k],direction*-1.f,planeBudget(.9f,gap,limit.allowance),
            motionLength(motion[t.v[k]])+2*limit.radius);
}
__device__ void trianglePlane(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const V* motion,const Limit& limit,
    int indexA,const Tri& ta,int body,const V* a,V an,bool softA,int bodyB,int triangle,const V* previous,const SideEntry* sides,const int* sideState,int sideCapacity)
{
    Tri tb=tris[triangle];
    if(body==bodyB&&adjacentTriangles(maps,ta,tb)) return;
    const bool movingB=movingTriangle(tb,maps,nodes);
    if(movingB&&triangle<indexA) return;
    const V b[3]={positions[tb.v[0]],positions[tb.v[1]],positions[tb.v[2]]};
    V bn=cross(b[1]-b[0],b[2]-b[0]);const float n2=dot(bn,bn);if(n2<1.e-20f) return;
    bn=bn*rsqrtf(n2);
    if(cornerPlanes&&softA&&!movingB) for(int k=0;k<3;++k) cornerPlane(nodes,maps,positions,tris,motion,limit,tb.v[k],indexA,previous,sides,sideState,sideCapacity);
    // Nearly coplanar, every edge cross lies along the normal, so triangles side by side would look overlapping and give a
    // plane against the face beside the one the triangle lies on. Apart within the plane, the faces it is over bound it.
    if(!movingB&&fabsf(dot(an,bn))>.999f&&apartInPlane(a,b,an,bn)) return;
    V axis;float gap=separatingAxis(a,b,an,bn,axis);
    // Against a static solid, an axis into it holds a triangle lying on the face inside: the least overlap of nearly coplanar
    // triangles, or the separation of one sunk just below the face. Its depth below the face's plane pushes it out instead.
    // A triangle across the face, e.g. cut by a sheet's edge, keeps its least overlap: both faces' normals would wedge it.
    if(!movingB&&dot(axis,bn)>0&&dot(an,bn)<-.9f)
    {
        float depth=dot(a[0]-b[0],bn);for(int k=1;k<3;++k) depth=fminf(depth,dot(a[k]-b[0],bn));
        const V centre=(a[0]+a[1]+a[2])*(1.f/3.f);
        if(gap<0||(depth<0&&depth>-limit.front&&overFace(closestWeights(centre,b[0],b[1],b[2])))) { gap=depth;axis=bn*-1.f; }
    }
    // A shallow overlap keeps its least-overlap axis so it gets no deeper; a deep one has no reliable direction.
    if(gap<-limit.front) return;
    bool softB=false;for(int k=0;k<3;++k) softB|=clippable(nodes,maps[tb.v[k]]);
    if(softA) addPlane(limit.trianglePlanes,limit.trianglePlaneCounts,limit.triangleIso,limit.triangleSlots,indexA,axis,planeBudget(movingB?.45f:.9f,gap,limit.allowance),
        triangleMotion(motion,ta)+2*limit.radius);
    if(softB) addPlane(limit.trianglePlanes,limit.trianglePlaneCounts,limit.triangleIso,limit.triangleSlots,triangle,axis*-1.f,planeBudget(.45f,gap,limit.allowance),
        triangleMotion(motion,tb)+2*limit.radius);
}
// Triangle-pair test of one leaf, shared by the tree search and the listed candidates; keeps the four closest pairs.
__device__ __forceinline__ void testTrianglePair(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const V* motion,float margin,
    int indexA,const Tri& ta,int body,const V* a,V an,float motionA,int bodyB,int triangle,Contact* best,float* distances,int& found,
    const V* previous,SideEntry* sides,int* sideUsed,int* sideState,int sideCapacity,SideScan* scan,const Limit* sideLimit)
{
    Tri tb=tris[triangle];bool dynamicB=movingTriangle(tb,maps,nodes);
    if(body==bodyB&&adjacentTriangles(maps,ta,tb)) return;
    // Volume vertex contacts cannot cover crossings between triangle edges.
    if(dynamicB&&triangle<indexA) return;
    V b[3]={positions[tb.v[0]],positions[tb.v[1]],positions[tb.v[2]]};
    V bn=cross(b[1]-b[0],b[2]-b[0]);float n2=dot(bn,bn);if(n2<1.e-20f) return;
    int side=1;
    if(!dynamicB&&sides&&sideLimit)
    {
        const unsigned long long key=(1ull<<63)|(static_cast<unsigned long long>(indexA)<<32)|unsigned(triangle);
        const V centroid=(a[0]+a[1]+a[2])*(1.f/3.f),before=(previous[ta.v[0]]+previous[ta.v[1]]+previous[ta.v[2]])*(1.f/3.f);
        side=limitSide(key,faceHeight(centroid,b[0],b[1],b[2]),faceHeight(before,previous[tb.v[0]],previous[tb.v[1]],previous[tb.v[2]]),sides,sideState,sideCapacity,
            sideLimit->band,sideLimit->front);
        // Behind the face but beyond its edge is around the corner of a solid, not on the face's back.
        if(side<0&&!insideTriangle(centroid,b[0],b[1],b[2])) return;
    }
    else if(!dynamicB&&sides&&legacySides&&!(scan&&scan->forced))
    {
        const V centroid=(a[0]+a[1]+a[2])*(1.f/3.f),before=(previous[ta.v[0]]+previous[ta.v[1]]+previous[ta.v[2]])*(1.f/3.f);
        const V previousB[3]={previous[tb.v[0]],previous[tb.v[1]],previous[tb.v[2]]};
        bool crossedFace;int adoptedFrom,adoptedInfo=0;
        side=pairSide((1ull<<63)|(static_cast<unsigned long long>(indexA)<<32)|unsigned(triangle),centroid,before,b,previousB,sides,sideUsed,sideState,sideCapacity,body,bodyB,crossedFace,adoptedFrom,adoptedInfo);
        if(scan&&crossedFace) scan->markCrossed(bodyB);
        if(scan&&adoptedFrom&&scan->defer(triangle,bodyB,adoptedFrom,adoptedInfo)) return;
    }
    else if(!dynamicB&&legacySides&&scan&&scan->forced) side=scan->forced;
    if(!dynamicB&&dot((a[0]+a[1]+a[2])*(1.f/3.f)-b[0],bn)*float(side)<0) return;
    bn=bn*(rsqrtf(n2)*float(side));
    const float reach=margin+motionA+triangleMotion(motion,tb);
    float separation=triangleSeparation(a,b,an,bn,reach);
    if(separation>=reach) return;
    // Only pairs in contact range keep their side, or the table would fill with every listed face.
    if(!dynamicB&&sides&&sideLimit) keepSide((1ull<<63)|(static_cast<unsigned long long>(indexA)<<32)|unsigned(triangle),side,sides,sideUsed,sideState,sideCapacity);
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
    const int* subset,const int2* ranges,const V* previous,SideEntry* sides,int* sideUsed,int* sideState,int sideCapacity,Limit limit)
{
    int indexA=blockIdx.x*blockDim.x+threadIdx.x;if(indexA>=count||(ranges&&ranges[indexA].y>=0)) return;if(subset) indexA=subset[indexA];
    Tri ta=tris[indexA];if(!movingTriangle(ta,maps,nodes)) return;
    const float motionA=triangleMotion(motion,ta);
    V a[3]={positions[ta.v[0]],positions[ta.v[1]],positions[ta.v[2]]};
    V an=cross(a[1]-a[0],a[2]-a[0]);if(dot(an,an)<1.e-20f) return;
    an=an*rsqrtf(dot(an,an));
    Box bound=sweptTriangle(positions,motion,ta);
    int body=maps[ta.v[0]].body,stack[64],top=0;stack[top++]=0;
    const bool limited=limiting(limit),softA=limited&&(clippable(nodes,maps[ta.v[0]])||clippable(nodes,maps[ta.v[1]])||clippable(nodes,maps[ta.v[2]]));
    const Limit* sideLimit=limited?&limit:nullptr;
    const float reach=limited?fmaxf(margin,limit.radius):margin;
    Contact best[4];float distances[4]={0,0,0,0};int found=0;SideScan scan;
    while(top)
    {
        int index=stack[--top];Bvh node=tree[index];Box box=boxes[index];
        if(pairDisabled(node.body,body,disabledPairs,disabledPairCount,selfBodies,selfBodyCount,filters,filterCount)||bound.high.x<box.low.x-reach||bound.low.x>box.high.x+reach||
            bound.high.y<box.low.y-reach||bound.low.y>box.high.y+reach||bound.high.z<box.low.z-reach||bound.low.z>box.high.z+reach) continue;
        if(node.triangle<0)
        {
            if(top>61) { atomicExch(failure,2);return; }
            stack[top++]=node.left;stack[top++]=node.right;continue;
        }
        if(limited) trianglePlane(nodes,maps,positions,tris,motion,limit,indexA,ta,body,a,an,softA,node.body,node.triangle,previous,sides,sideState,sideCapacity);
        testTrianglePair(nodes,maps,positions,tris,motion,margin,indexA,ta,body,a,an,motionA,node.body,node.triangle,best,distances,found,previous,sides,sideUsed,sideState,sideCapacity,sides&&!sideLimit?&scan:nullptr,sideLimit);
    }
    for(int i=0;i<scan.deferredCount;++i)
    {
        scan.forced=scan.settle(i,(1ull<<63)|(static_cast<unsigned long long>(indexA)<<32)|unsigned(scan.triangle[i]),sides,sideState,sideCapacity);
        testTrianglePair(nodes,maps,positions,tris,motion,margin,indexA,ta,body,a,an,motionA,scan.body[i],scan.triangle[i],best,distances,found,previous,sides,sideUsed,sideState,sideCapacity,&scan,sideLimit);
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
        selfBodies,selfBodyCount,filters,filterCount,ranges,query,candidates,candidateCapacity,searchState,TriangleAdjacent{maps,tris,ta},query);
}
// The listed triangle pairs' limit planes, one thread per pair: a query near many small faces would hold up its whole warp.
extern "C" __global__ void triangleCandidatePlanes(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const Bvh* tree,const V* motion,
    const int* subset,const int* candidates,int capacity,const int* searchState,const V* previous,const SideEntry* sides,const int* sideState,int sideCapacity,Limit limit)
{
    if(!limiting(limit)||!pairPlanes) return;
    const int total=min(searchState[1],capacity);
    for(int entry=blockIdx.x*blockDim.x+threadIdx.x;entry<total;entry+=gridDim.x*blockDim.x)
    {
        const int query=candidates[capacity+entry];if(query<0) continue;
        const int indexA=subset?subset[query]:query;const Tri ta=tris[indexA];if(!movingTriangle(ta,maps,nodes)) continue;
        const V a[3]={positions[ta.v[0]],positions[ta.v[1]],positions[ta.v[2]]};
        V an=cross(a[1]-a[0],a[2]-a[0]);if(dot(an,an)<1.e-20f) continue;
        an=an*rsqrtf(dot(an,an));
        const bool softA=clippable(nodes,maps[ta.v[0]])||clippable(nodes,maps[ta.v[1]])||clippable(nodes,maps[ta.v[2]]);
        const Bvh node=tree[candidates[entry]];
        trianglePlane(nodes,maps,positions,tris,motion,limit,indexA,ta,maps[ta.v[0]].body,a,an,softA,node.body,node.triangle,previous,sides,sideState,sideCapacity);
    }
}
extern "C" __global__ void testTriangleCandidates(const Node* nodes,const Map* maps,const V* positions,const Tri* tris,const Bvh* tree,
    Contact* cache,int* contactCount,int capacity,int count,float margin,int* failure,const V* motion,const int* subset,
    const int2* ranges,const int* candidates,const V* previous,SideEntry* sides,int* sideUsed,int* sideState,int sideCapacity,Limit limit)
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
    const Limit* sideLimit=limiting(limit)?&limit:nullptr;
    Contact best[4];float distances[4]={0,0,0,0};int found=0;SideScan scan;
    for(int i=0;i<range.y;++i)
    {
        const Bvh node=tree[candidates[range.x+i]];
        if(sideLimit&&!pairPlanes)
        {
            const bool softA=clippable(nodes,maps[ta.v[0]])||clippable(nodes,maps[ta.v[1]])||clippable(nodes,maps[ta.v[2]]);
            trianglePlane(nodes,maps,positions,tris,motion,limit,indexA,ta,body,a,an,softA,node.body,node.triangle,previous,sides,sideState,sideCapacity);
        }
        if(boxesApart(bound,sweptTriangle(positions,motion,tris[node.triangle]),margin)) continue;
        testTrianglePair(nodes,maps,positions,tris,motion,margin,indexA,ta,body,a,an,motionA,node.body,node.triangle,best,distances,found,previous,sides,sideUsed,sideState,sideCapacity,sides&&!sideLimit?&scan:nullptr,sideLimit);
    }
    for(int i=0;i<scan.deferredCount;++i)
    {
        scan.forced=scan.settle(i,(1ull<<63)|(static_cast<unsigned long long>(indexA)<<32)|unsigned(scan.triangle[i]),sides,sideState,sideCapacity);
        testTrianglePair(nodes,maps,positions,tris,motion,margin,indexA,ta,body,a,an,motionA,scan.body[i],scan.triangle[i],best,distances,found,previous,sides,sideUsed,sideState,sideCapacity,&scan,sideLimit);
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
                else if(!movingTriangle(tb,maps,nodes)&&dot(normal,c.normal)<0) c.state=4;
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
// TEMPORARY SWITCH: BT_GPU_XPBD_VELOCITY_ADHESION=1, the velocity pass may pull a contact back by its gap.
__device__ int velocityAdhesion;
// The velocity pass's error for a contact with this gap and normal velocity: approach beyond closing the gap within dt. A separating
// contact only loses its separating velocity: pulling it back by the gap would turn the impulse the position iterations built up,
// e.g. against a stiff push the motion limit then held off, into speed toward the face.
__device__ float velocityError(float gap,float normalVelocity,float dt)
{
    const float C=fmaxf(0.f,gap)/dt+normalVelocity;
    return velocityAdhesion||C<=0?C:fmaxf(normalVelocity,0.f);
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
            C=velocityError(C,dot(velocity,c.normal),dt);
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
            C=velocityError(C,dot(velocity,c.normal),dt);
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
// Penetration at the end of a step: the deepest contact's depth in [2] (float bits).
__device__ int penetrationStats[8];
extern "C" __global__ void measurePenetration(const Node* nodes,const V* accumulated,const Map* maps,const Tri* tris,const Contact* cache,const int* contactCount,int capacity)
{
    int count=min(*contactCount,capacity);
    for(int i=blockIdx.x*blockDim.x+threadIdx.x;i<count;i+=blockDim.x*gridDim.x)
    {
        Contact c=cache[i];if(c.state&4) continue;
        float C=separation(c,nodes,accumulated,maps,tris);
        if(C<0) atomicMax(penetrationStats+2,__float_as_int(-C));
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
extern "C" __global__ void clearPlanes(Limit limit,int vertexCount,int triangleCount)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<vertexCount)
    {
        // Only the slots the last search filled were claimed; the rest stayed free since allocation.
        const int used=min(limit.vertexPlaneCounts[i],limitPlanes);limit.vertexPlaneCounts[i]=0;limit.vertexIso[i]=3.402823466e38f;
        for(int j=0;j<used;++j) limit.vertexPlanes[size_t(i)*limitPlanes+j].budget=__uint_as_float(freePlane);
    }
    if(i<triangleCount)
    {
        const int used=min(limit.trianglePlaneCounts[i],limitPlanes);limit.trianglePlaneCounts[i]=0;limit.triangleIso[i]=3.402823466e38f;
        for(int j=0;j<used;++j) limit.trianglePlanes[size_t(i)*limitPlanes+j].budget=__uint_as_float(freePlane);
    }
}
extern "C" __global__ void fillSlots(const int* moving,int count,int* slots)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i<count) slots[moving[i]]=i;
}
__device__ V nodeShift(const Node& n,const Node& s) { return (n.p-s.p)+(n.pLow-s.pLow); }
// A surface point's nodes and their motion since the search. A bound is kept by scaling the motion of the nodes that move
// the point toward it; nodes moving it away only help, so a smallest factor per node keeps every bound at once.
// A rigid point moves with one body, scaled back as a whole (applyRigidLimit).
struct PointMotion
{
    int ids[4];float w[4];V d[4];int count=0,rigid=-1;V shift;unsigned* rigidFactors;
    __device__ PointMotion(const Node* nodes,const Node* start,const Map& m,unsigned* rigidFactors):rigidFactors(rigidFactors)
    {
        if(rigidIndex(m)>=0) { if(activeRigids[rigidIndex(m)].w>0) { rigid=rigidIndex(m);shift=rigidDelta(m); } return; }
        for(int j=0;j<4;++j) if(m.nodes[j]>=0&&nodes[m.nodes[j]].w>0)
            { ids[count]=m.nodes[j];w[count]=m.weights[j];d[count]=nodeShift(nodes[m.nodes[j]],start[m.nodes[j]]);++count; }
    }
    __device__ bool moves() const { return count||rigid>=0; }
    // The factor's lowest bit marks a clip by the cap alone, which keeps the velocity: only an obstacle takes it back.
    // An obstacle plane the point as a whole keeps to is left alone: the positive terms alone overstate the approach when
    // nodes cancel, and scaling them would freeze a point the projection already took back.
    __device__ float plane(V direction,float budget,unsigned* factors,bool cap=false,unsigned long long* normals=nullptr,unsigned ref=0) const
    {
        if(normals&&rigid>=0) return 2.f;
        float approach=rigid>=0?fmaxf(0.f,dot(direction,shift)):0.f,net=rigid>=0?dot(direction,shift):0.f;
        for(int k=0;k<count;++k) { approach+=fmaxf(0.f,w[k]*dot(direction,d[k]));net+=w[k]*dot(direction,d[k]); }
        if(approach<=budget||(netExempt&&!cap&&net<=fmaxf(budget,0.f))) return 2.f;
        const unsigned t=cap?__float_as_uint(fmaxf(budget,0.f)/approach)|1u:__float_as_uint(fmaxf(budget,0.f)/approach)&~1u;
        if(normals)
        {
            const unsigned long long key=(static_cast<unsigned long long>(t)<<32)|ref;
            for(int k=0;k<count;++k) if(w[k]*dot(direction,d[k])>0) atomicMin(normals+ids[k],key);
            return __uint_as_float(t);
        }
        if(rigid>=0) atomicMin(rigidFactors+rigid,t);
        for(int k=0;k<count;++k) if(w[k]*dot(direction,d[k])>0) atomicMin(factors+ids[k],t);
        return __uint_as_float(t);
    }
    // Takes the approach beyond the budget back along the plane normal, shared by the nodes like a contact correction, so
    // motion along the plane is kept. Nodes average the requests of all their points; the cap's requests keep the velocity.
    __device__ float project(V direction,float budget,V* sums,int* counts,V* rigidSums,int* rigidCounts,bool cap=false) const
    {
        float approach=rigid>=0?dot(direction,shift):0.f,weight=rigid>=0?1.f:0.f,inward=rigid>=0?fmaxf(dot(direction,shift),0.f):0.f;
        for(int k=0;k<count;++k) { approach+=w[k]*dot(direction,d[k]);weight+=w[k]*w[k];inward+=fmaxf(w[k]*dot(direction,d[k]),0.f); }
        if(approach<=budget||weight<=0) return 0.f;
        const int request=cap?0x10000:1;
        // Split by approach: the nodes moving in take back a share of their own motion along the normal, so a light node
        // pulled into an obstacle is taken back itself instead of its neighbours. What is already inside is pushed by weight.
        const float excess=approach-budget,share=projectByApproach&&inward>0?fminf(excess/inward,1.f):0.f,rest=excess-share*inward;
        const V c=direction*(-rest/weight);
        if(rigid>=0) { const float in=fmaxf(dot(direction,shift),0.f);add(rigidSums+rigid,c-direction*(share*in));atomicAdd(rigidCounts+rigid,request); }
        for(int k=0;k<count;++k)
        {
            const float along=dot(direction,d[k]);
            add(sums+ids[k],c*w[k]-(w[k]*along>0?direction*(share*along):V{0,0,0}));atomicAdd(counts+ids[k],request);
        }
        return excess;
    }
    __device__ float isotropic(float budget,unsigned* factors) const
    {
        float motion=rigid>=0?sqrtf(dot(shift,shift)):0.f;
        for(int k=0;k<count;++k) motion+=fabsf(w[k])*sqrtf(dot(d[k],d[k]));
        if(motion<=budget) return 2.f;
        const unsigned t=__float_as_uint(fmaxf(budget,0.f)/motion)&~1u;
        if(rigid>=0) atomicMin(rigidFactors+rigid,t);
        for(int k=0;k<count;++k) if(dot(d[k],d[k])>0) atomicMin(factors+ids[k],t);
        return __uint_as_float(t);
    }
};
// Overlap planes in opposite directions, e.g. from both faces of a sheet whose edge cuts a soft triangle, ask for motion both
// ways at once and would hold it where it is. They are left out, and the contacts push it out of the overlap.
__device__ bool contradicted(const Plane* own,int count,int j)
{
    if(!(own[j].budget<0)) return false;
    for(int k=0;k<count;++k) if(k!=j&&own[k].budget<0&&dot(own[j].direction,own[k].direction)<-.5f) return true;
    return false;
}
// Parts: 1 the obstacle planes, 2 the cap, 3 both. The cap's requests would dilute the obstacles' in the node averages.
extern "C" __global__ void projectVertexMotion(const Node* nodes,const Node* start,const Map* maps,const V* motion,const int* moving,int count,
    Limit limit,V* sums,int* counts,V* rigidSums,int* rigidCounts,int parts)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count||!limiting(limit)) return;
    const int planes=parts&1?min(limit.vertexPlaneCounts[i],limitPlanes):0;if(!planes&&!(parts&2)) return;
    const int v=moving[i];const PointMotion point(nodes,start,maps[v],limit.rigidFactors);if(!point.moves()) return;
    for(int j=0;j<planes;++j)
    {
        const Plane* own=limit.vertexPlanes+size_t(i)*limitPlanes;const Plane plane=own[j];
        if(contradicted(own,planes,j)) continue;
        point.project(plane.direction,plane.budget,sums,counts,rigidSums,rigidCounts);
    }
    if(!(parts&2)) return;
    const V m=motion[v];const float cap=.9f*limit.radius;
    point.project({1,0,0},fmaxf(m.x,0.f)+cap,sums,counts,rigidSums,rigidCounts,true);point.project({-1,0,0},fmaxf(-m.x,0.f)+cap,sums,counts,rigidSums,rigidCounts,true);
    point.project({0,1,0},fmaxf(m.y,0.f)+cap,sums,counts,rigidSums,rigidCounts,true);point.project({0,-1,0},fmaxf(-m.y,0.f)+cap,sums,counts,rigidSums,rigidCounts,true);
    point.project({0,0,1},fmaxf(m.z,0.f)+cap,sums,counts,rigidSums,rigidCounts,true);point.project({0,0,-1},fmaxf(-m.z,0.f)+cap,sums,counts,rigidSums,rigidCounts,true);
}
extern "C" __global__ void projectTriangleMotion(const Node* nodes,const Node* start,const Map* maps,const Tri* tris,const int* moving,int count,
    Limit limit,V* sums,int* counts,V* rigidSums,int* rigidCounts)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count||!limiting(limit)) return;
    const int planes=min(limit.trianglePlaneCounts[i],limitPlanes);if(!planes) return;
    const Tri t=tris[moving[i]];
    for(int k=0;k<3;++k)
    {
        const PointMotion point(nodes,start,maps[t.v[k]],limit.rigidFactors);
        for(int j=0;j<planes;++j)
        {
            const Plane* own=limit.trianglePlanes+size_t(i)*limitPlanes;const Plane plane=own[j];
            if(contradicted(own,planes,j)) continue;
            point.project(plane.direction,plane.budget,sums,counts,rigidSums,rigidCounts);
        }
    }
}
// Applies the averaged projection requests like a contact correction; an obstacle's also takes back the velocity toward it.
extern "C" __global__ void applyProjection(Node* nodes,V* sums,int* counts,V* accumulated,int count,float dt,int* stats)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    const int requests=counts[i];if(!requests) return;
    const V c=sums[i]*(1.f/float((requests&0xffff)+(requests>>16)));sums[i]={0,0,0};counts[i]=0;
    Node n=nodes[i];const float length=sqrtf(dot(c,c));if(n.w<=0||length<=0) return;
    addPosition(n,c);
    const V u=c*(1.f/length);const float along=dot(nodeVelocity(n),u);
    if(along<0&&((requests&0xffff)||!capKeepsVelocity)) addVelocity(n,u*fminf(-along,length/dt));
    nodes[i]=n;accumulated[i]=accumulated[i]+c;
    noteCapClip(length,!(requests&0xffff));
}
extern "C" __global__ void applyRigidProjection(Rigid* bodies,V* sums,int* counts,int count,float dt)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    const int requests=counts[i];if(!requests) return;
    const V c=sums[i]*(1.f/float((requests&0xffff)+(requests>>16)));sums[i]={0,0,0};counts[i]=0;
    Rigid r=bodies[i];const float length=sqrtf(dot(c,c));if(r.w<=0||length<=0) return;
    compensatedAdd(r.p,r.pLow,c);
    const V u=c*(1.f/length);const float along=dot(r.v,u);
    if(along<0&&(requests&0xffff)) r.v=r.v+u*fminf(-along,length/dt);
    bodies[i]=r;
}
// With normals, each node keeps its tightest plane and the clip takes back motion along it only (applyNormalLimit), so a point
// the projection could not hold still slides; the scalar pass after it catches what that leaves, e.g. a point in a wedge.
constexpr unsigned trianglePlaneRef=0x40000000u,capRef=0x80000000u;
extern "C" __global__ void limitVertexMotion(const Node* nodes,const Node* start,const Map* maps,const V* motion,const int* moving,int count,
    Limit limit,unsigned* factors,unsigned long long* normals)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count||!limiting(limit)) return;
    const int v=moving[i];const PointMotion point(nodes,start,maps[v],limit.rigidFactors);if(!point.moves()) return;
    const int planes=min(limit.vertexPlaneCounts[i],limitPlanes);
    const Plane* own=limit.vertexPlanes+size_t(i)*limitPlanes;
    for(int j=0;j<planes;++j)
    {
        const Plane plane=own[j];
        if(contradicted(own,planes,j)) continue;
        point.plane(plane.direction,fmaxf(plane.budget,0.f)+limit.slack+(normals?0.f:freezeSlack),factors,false,normals,unsigned(size_t(i)*limitPlanes+j));
    }
    if(!normals) point.isotropic(limit.vertexIso[i]+limit.slack,factors);
    // Faces the search did not list lie beyond the radius around the point's swept box.
    const V m=motion[v];const float cap=.9f*limit.radius;
    point.plane({1,0,0},fmaxf(m.x,0.f)+cap,factors,true,normals,capRef|0);point.plane({-1,0,0},fmaxf(-m.x,0.f)+cap,factors,true,normals,capRef|1);
    point.plane({0,1,0},fmaxf(m.y,0.f)+cap,factors,true,normals,capRef|2);point.plane({0,-1,0},fmaxf(-m.y,0.f)+cap,factors,true,normals,capRef|3);
    point.plane({0,0,1},fmaxf(m.z,0.f)+cap,factors,true,normals,capRef|4);point.plane({0,0,-1},fmaxf(-m.z,0.f)+cap,factors,true,normals,capRef|5);
}
extern "C" __global__ void limitTriangleMotion(const Node* nodes,const Node* start,const Map* maps,const Tri* tris,const int* moving,int count,
    Limit limit,unsigned* factors,unsigned long long* normals)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count||!limiting(limit)) return;
    const int index=moving[i];const int planes=min(limit.trianglePlaneCounts[i],limitPlanes);const float iso=limit.triangleIso[i];
    if(!planes&&iso>=3.e38f) return;
    const Tri t=tris[index];
    for(int k=0;k<3;++k)
    {
        const PointMotion point(nodes,start,maps[t.v[k]],limit.rigidFactors);
        const Plane* own=limit.trianglePlanes+size_t(i)*limitPlanes;
        for(int j=0;j<planes;++j)
        {
            const Plane plane=own[j];
            if(contradicted(own,planes,j)) continue;
            point.plane(plane.direction,fmaxf(plane.budget,0.f)+limit.slack+(normals?0.f:freezeSlack),factors,false,normals,trianglePlaneRef|unsigned(size_t(i)*limitPlanes+j));
        }
        if(!normals) point.isotropic(iso+limit.slack,factors);
    }
}
// Scales a node's motion along its tightest plane by that plane's factor, like a contact correction.
extern "C" __global__ void applyNormalLimit(Node* nodes,const Node* start,unsigned long long* normals,Limit limit,V* accumulated,int count,float dt,int* stats)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    const unsigned long long key=normals[i];if(key==~0ull) return;
    normals[i]=~0ull;
    const unsigned bits=unsigned(key>>32),ref=unsigned(key);const float t=__uint_as_float(bits);if(t>=1.f) return;
    V direction;
    if(ref&capRef) { const int axis=int(ref&7u);direction={axis/2==0?1.f:0.f,axis/2==1?1.f:0.f,axis/2==2?1.f:0.f};if(axis&1) direction=direction*-1.f; }
    else if(ref&trianglePlaneRef) direction=limit.trianglePlanes[ref&~trianglePlaneRef].direction;
    else direction=limit.vertexPlanes[ref].direction;
    Node n=nodes[i];if(n.w<=0) return;
    const V c=direction*((t-1.f)*dot(nodeShift(n,start[i]),direction));const float length=sqrtf(dot(c,c));
    if(length<=0) return;
    addPosition(n,c);
    const V u=c*(1.f/length);const float along=dot(nodeVelocity(n),u);
    if(along<0&&(!(bits&1u)||!capKeepsVelocity)) addVelocity(n,u*fminf(-along,length/dt));
    nodes[i]=n;accumulated[i]=accumulated[i]+c;
    atomicMax(stats+3,__float_as_int(length));noteCapClip(length,(ref&capRef)!=0);
}
// Takes back the clipped motion like a contact correction, and the velocity toward it without reversing it.
extern "C" __global__ void applyMotionLimit(Node* nodes,const Node* start,unsigned* factors,V* accumulated,int count,float dt,int* stats)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    const unsigned bits=factors[i];const float t=__uint_as_float(bits);if(t>=1.f) return;
    factors[i]=__float_as_uint(1.f);
    Node n=nodes[i];if(n.w<=0) return;
    const V c=nodeShift(n,start[i])*(t-1.f);const float length=sqrtf(dot(c,c));
    if(length<=0) return;
    addPosition(n,c);
    const V u=c*(1.f/length);const float along=dot(nodeVelocity(n),u);
    if(along<0&&(!(bits&1u)||!capKeepsVelocity)) addVelocity(n,u*fminf(-along,length/dt));
    nodes[i]=n;accumulated[i]=accumulated[i]+c;
    atomicMax(stats+3,__float_as_int(length));noteCapClip(length,bits&1u);
}
// Scales a rigid's translation and rotation since the search back by its factor, and takes back the approaching velocity.
extern "C" __global__ void applyRigidLimit(Rigid* bodies,unsigned* factors,int count,float dt,int* stats)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=count) return;
    const unsigned bits=factors[i];const float t=__uint_as_float(bits);if(t>=1.f) return;
    factors[i]=__float_as_uint(1.f);
    Rigid r=bodies[i];const Rigid s=startRigids[i];if(r.w<=0) return;
    const V c=((r.p-s.p)+(r.pLow-s.pLow))*(t-1.f);compensatedAdd(r.p,r.pLow,c);
    Q turn=qmul(r.q,qconj(s.q));if(turn.w<0) turn={-turn.x,-turn.y,-turn.z,-turn.w};
    const V axis={turn.x,turn.y,turn.z};const float sine=sqrtf(dot(axis,axis));
    const V angle=sine>1.e-12f?axis*(2.f*atan2f(sine,turn.w)/sine):axis*2.f;
    r.q=advance(s.q,angle*t);
    const auto slow=[dt](V& velocity,V back)
    {
        const float length=sqrtf(dot(back,back));if(length<=0) return;
        const V u=back*(1.f/length);const float along=dot(velocity,u);
        if(along<0) velocity=velocity+u*fminf(-along,length/dt);
    };
    if(!(bits&1u)||!capKeepsVelocity) { slow(r.v,c);slow(r.omega,angle*(t-1.f)); }
    bodies[i]=r;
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
